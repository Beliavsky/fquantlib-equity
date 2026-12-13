program american_qdfp_benchmark
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_baw, only: baw_price,baw_result
    use qf_bjerksund, only: bjerksund_price,bjerksund_result
    use qf_fd, only: finite_difference_price,fd_result
    implicit none
    integer, parameter :: n=272, repeats=2000, n_review=8
    real(dp), parameter :: premium_tol=1.e-8_dp, high_floor_tol=1.e-6_dp, accurate_floor_tol=4.e-5_dp
    type :: contract
        integer :: side, probe
        real(dp) :: s,k,t,r,q,v,ql_baw,ql_bs,accurate,high
    end type
    type(contract) :: row(n)
    type(baw_result) :: a
    type(bjerksund_result) :: b
    type(fd_result) :: f
    integer :: unit,rc,i,m,pick
    real(dp) :: prices(n,3),err(n,3),intrinsic_value(n),fd(n),rank_key(n),ref(n),accurate(n)
    real(dp) :: f2,f3,checksum
    logical :: near(n),exercise(n),review(n),included(n)

    open(newunit=unit,file='fixtures/american_qdfp_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    do i=1,n
        associate(c=>row(i))
            read(unit,*,iostat=rc) c%side,c%s,c%k,c%t,c%r,c%q,c%v,c%ql_baw,c%probe,c%ql_bs,c%accurate,c%high
        end associate
        if (rc /= 0) error stop 'invalid QdFp fixture row'
        associate(c=>row(i))
            if (abs(c%side)/=1 .or. c%probe<0 .or. c%probe>1) error stop 'invalid fixture labels'
            if (.not. all(ieee_is_finite([c%ql_baw,c%ql_bs,c%accurate,c%high]))) error stop 'invalid reference'
            a = baw_price(c%side,c%s,c%k,c%t,c%r,c%q,c%v)
            b = bjerksund_price(c%side,c%s,c%k,c%t,c%r,c%q,c%v)
            if (a%status/=qf_ok .or. b%status/=qf_ok) error stop 'approximation unavailable'
            if (max(abs(a%price-c%ql_baw),abs(b%price-c%ql_bs))>1.e-9_dp) error stop 'port differs from QuantLib'
            prices(i,:) = [a%price,b%price,mean_price(a%price,b%price)]
            intrinsic_value(i) = max(0._dp,c%side*(c%s-c%k))
            ref(i) = c%high
            accurate(i) = c%accurate
        end associate
    end do
    read(unit,*,iostat=rc)
    if (rc /= iostat_end) error stop 'extra QdFp fixture rows'
    close(unit)
    near = row%probe==1
    if (count(near)/=32) error stop 'incorrect boundary cohort'
    print '(a,2(1x,es13.5))', 'Maximum raw QdFp shortfall below intrinsic, accurate/high:', &
        maxval(intrinsic_value-accurate),maxval(intrinsic_value-ref)
    do m=1,3
        err(:,m) = prices(:,m)-ref
        if (any(prices(:,m)<intrinsic_value-premium_tol)) error stop 'approximation below exercise value'
    end do

    print '(a)', 'QdFp high-precision reference; price errors in option-price units'
    print '(a)', 'cohort,n,BAW_RMSE,BS_RMSE,blend_RMSE,BAW_max,BS_max,blend_max,accurate_vs_high_max'
    call metrics('all',[(.true.,i=1,n)])
    call metrics('calls',row%side==qf_call)
    call metrics('puts',row%side==qf_put)
    call metrics('near BAW boundary',near)
    print '(a,3(1x,i0))', 'Largest absolute error row, BAW/BS/blend:', &
        (maxloc(abs(err(:,m)),dim=1),m=1,3)
    print '(a,i0)', 'Strict opposite-sign BAW/BS errors: ',count(err(:,1)*err(:,2)<0)

    do i=1,n
        f = fd_price(row(i),1024,1536)
        if (f%status/=qf_ok) error stop 'baseline finite difference failed'
        fd(i) = f%price
    end do
    exercise = intrinsic_value>0 .and. abs(ref-intrinsic_value)<=high_floor_tol .and. &
        abs(accurate-intrinsic_value)<=accurate_floor_tol .and. abs(fd-intrinsic_value)<=premium_tol
    print '(a,i0,a,3(1x,i0))', 'Exercise-floor consensus (ITM; QdFp and baseline FD), n=', &
        count(exercise), '; positive premium counts BAW/BS/blend:', &
        (count(exercise .and. prices(:,m)>intrinsic_value+premium_tol),m=1,3)
    print '(a,3(1x,es13.5))', 'Maximum excess above intrinsic there:', &
        (maxval(prices(:,m)-intrinsic_value,mask=exercise),m=1,3)
    print '(a,es14.6)', 'Max baseline FD difference from QdFp high: ',maxval(abs(fd-ref))
    review = exercise .and. prices(:,3)>intrinsic_value+premium_tol
    rank_key = abs(fd-ref)
    do i=1,n_review
        pick=maxloc(rank_key,dim=1)
        review(pick)=.true.
        rank_key(pick)=-1._dp
    end do
    rank_key = abs(accurate-ref)
    do i=1,n_review
        pick=maxloc(rank_key,dim=1)
        review(pick)=.true.
        rank_key(pick)=-1._dp
    end do
    print '(a)', 'row,precise,accurate,fd1024,fd2048,fd4096,BAW,BS,blend'
    do i=1,n
        if (.not. review(i)) cycle
        f=fd_price(row(i),2048,3072)
        if (f%status/=qf_ok) error stop 'intermediate finite difference failed'
        f2=f%price
        f=fd_price(row(i),4096,6144)
        if (f%status/=qf_ok) error stop 'fine finite difference failed'
        f3=f%price
        print '(i0,8(",",es23.15))',i,ref(i),accurate(i),fd(i),f2,f3,prices(i,:)
    end do

    checksum=0
    print '(a)', 'Native mean CPU microseconds per price: cohort,BAW,BS,blend'
    do pick=1,4
        select case(pick)
        case(1)
            included=.true.
        case(2)
            included=row%side==qf_call
        case(3)
            included=row%side==qf_put
        case(4)
            included=near
        end select
        call timing(pick,included)
    end do
    print '(a,es18.9)', 'Timing checksum: ',checksum
contains
    pure elemental real(dp) function mean_price(x,y)
        real(dp), intent(in) :: x,y
        mean_price = 0.5_dp*x+0.5_dp*y
    end function

    pure elemental function fd_price(c,nx,nt) result(value)
        type(contract), intent(in) :: c
        integer, intent(in) :: nx,nt
        type(fd_result) :: value
        value=finite_difference_price(c%side,c%s,c%k,c%t,c%r,c%q,c%v,nx,nt,concentrated=.true.)
    end function

    subroutine metrics(label,mask)
        character(*), intent(in) :: label
        logical, intent(in) :: mask(:)
        integer :: h,n_group
        n_group=count(mask)
        print '(a,",",i0,7(",",es13.5))',label,n_group, &
            (sqrt(sum(err(:,h)**2,mask=mask)/n_group),h=1,3), &
            (maxval(abs(err(:,h)),mask=mask),h=1,3),maxval(abs(ref-accurate),mask=mask)
    end subroutine

    subroutine timing(group,mask)
        integer, intent(in) :: group
        logical, intent(in) :: mask(:)
        character(17), parameter :: labels(4)=[character(17):: 'all','calls','puts','near BAW boundary']
        real(dp) :: elapsed(3),price,beg,done
        integer :: i,j,m
        type(baw_result) :: a
        type(bjerksund_result) :: b
        do m=1,3
            call cpu_time(beg)
            do j=1,repeats
                do i=1,n
                    if (.not. mask(i)) cycle
                    associate(c=>row(i))
                        if (m/=2) a=baw_price(c%side,c%s,c%k,c%t,c%r,c%q,c%v)
                        if (m/=1) b=bjerksund_price(c%side,c%s,c%k,c%t,c%r,c%q,c%v)
                        select case(m)
                        case(1)
                            price=a%price
                        case(2)
                            price=b%price
                        case(3)
                            price=mean_price(a%price,b%price)
                        end select
                    end associate
                    checksum=checksum+price
                end do
            end do
            call cpu_time(done)
            elapsed(m)=(done-beg)*1.e6_dp/(repeats*count(mask))
        end do
        print '(a,3(",",f10.4))',trim(labels(group)),elapsed
    end subroutine
end program american_qdfp_benchmark

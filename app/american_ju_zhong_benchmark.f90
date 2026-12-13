program american_ju_zhong_benchmark
    use qf_equity, only: dp,iv_result,qf_ok,qf_call,qf_put,qf_at_lower,qf_outside_bounds,qf_ill_conditioned
    use qf_baw, only: baw_price,baw_result,baw_strip
    use qf_bjerksund, only: bjerksund_price,bjerksund_result
    use qf_ju_zhong, only: ju_zhong_price,ju_zhong_result,ju_zhong_strip
    use qf_american_approx_iv, only: approx_implied_vol,approx_ju,approx_baw,approx_bjerksund
    implicit none
    integer, parameter :: n=297,methods(3)=[approx_ju,approx_baw,approx_bjerksund]
    character(13), parameter :: label(3)=[character(13)::'Ju-Zhong','BAW','Bjerksund']
    type :: contract
        integer :: side,days,group
        real(dp) :: s,k,r,q,v,ql_price,ql_delta,ql_gamma,raw_ref,ref_slope,t,reference,lower
    end type
    type(contract) :: row(n)
    type(iv_result) :: iv(n,3)
    real(dp) :: err(n,3),dv(n,3),t0,t1,iv_us(3),acc,port_gap(3),floor_gap
    logical :: common(n),informative(n),near(n),usable(n),wing(n)
    integer :: file,i,j,st,attempt,ok,flat,range,ill,other
    type(ju_zhong_result) :: ju,j0
    type(baw_result) :: baw
    type(bjerksund_result) :: bs

    open(newunit=file,file='fixtures/american_ju_zhong_quantlib_144.csv',status='old',action='read')
    read(file,*)
    do i=1,n
        associate(x=>row(i))
            read(file,*,iostat=st) x%side,x%s,x%k,x%days,x%r,x%q,x%v,x%group, &
                x%ql_price,x%ql_delta,x%ql_gamma,x%raw_ref,x%ref_slope
            if (st/=0) error stop 'QdFp benchmark fixture'
            x%t=x%days/365._dp
            j0=ju_zhong_price(x%side,x%s,x%k,x%t,x%r,x%q,0._dp)
            if (j0%status/=qf_ok) error stop 'deterministic price'
            x%lower=j0%price
            x%reference=max(x%raw_ref,x%lower)
        end associate
    end do
    close(file)
    port_gap=0
    floor_gap=maxval(row%reference-row%raw_ref)
    if (floor_gap>1.e-4_dp) error stop 'large QdFp reference floor correction'
    do i=1,n
        associate(x=>row(i))
            ju=ju_zhong_price(x%side,x%s,x%k,x%t,x%r,x%q,x%v)
            baw=baw_price(x%side,x%s,x%k,x%t,x%r,x%q,x%v)
            bs=bjerksund_price(x%side,x%s,x%k,x%t,x%r,x%q,x%v)
            if (any([ju%status,baw%status,bs%status]/=qf_ok)) error stop 'price failed on benchmark'
            port_gap=max(port_gap,abs([ju%price-x%ql_price,ju%delta-x%ql_delta,ju%gamma-x%ql_gamma]))
            err(i,:)=[ju%price,baw%price,bs%price]-x%reference
        end associate
    end do
    acc=0
    do j=1,3
        call cpu_time(t0)
        do attempt=1,100
            do i=1,n
                associate(x=>row(i))
                    iv(i,j)=approx_implied_vol(x%side,x%s,x%k,x%t,x%r,x%q,x%reference,methods(j),quote_tol=.01_dp)
                    ! Use all results so the timed work cannot disappear.
                    if (iv(i,j)%status==qf_ok) acc=acc+iv(i,j)%vol
                end associate
            end do
        end do
        call cpu_time(t1)
        iv_us(j)=(t1-t0)*1.e6_dp/(100*n)
    end do
    informative=row%ref_slope>=1._dp.and.row%reference-row%lower>=.0001_dp
    common=informative.and.all(iv%status==qf_ok,dim=2)
    near=row%group==1
    wing=row%group==2
    dv=0
    do j=1,3
        do i=1,n
            if (iv(i,j)%status==qf_ok) dv(i,j)=100*(iv(i,j)%vol-row(i)%v)
        end do
    end do
    print '(a,3es15.6)', 'QuantLib Ju port max abs difference: price, delta, gamma ',port_gap
    print '(a,es15.6)', 'Max upward QdFp correction to deterministic lower bound ',floor_gap
    print '(a)', 'Price RMSE in price units, all methods on same cases'
    print '(a)', 'cohort,n,Ju,BAW,Bjerksund'
    call price_row('all',[(.true.,i=1,n)])
    call price_row('calls',row%side==qf_call)
    call price_row('puts',row%side==qf_put)
    call price_row('near BAW boundary',near)
    call price_row('seven days',wing)
    print '(a)', 'IV error in vol points, using common informative cases'
    print '(a,i0,a,i0,a,i0)', 'Panel=',n,', informative=',count(informative),', common=',count(common)
    print '(a)', 'method,success,at_lower,outside,ill_conditioned,other,informative_success,IV_RMSE,IV_MAE,IV_max,CPU_us'
    if (.not.any(common)) error stop 'empty common IV cohort'
    do j=1,3
        usable=iv(:,j)%status==qf_ok
        ok=count(usable)
        flat=count(iv(:,j)%status==qf_at_lower)
        range=count(iv(:,j)%status==qf_outside_bounds)
        ill=count(iv(:,j)%status==qf_ill_conditioned)
        other=n-ok-flat-range-ill
        print '(a,6(",",i0),4(",",f12.6))',trim(label(j)),ok,flat,range,ill,other,count(informative.and.usable), &
            sqrt(sum(dv(:,j)**2,mask=common)/count(common)),sum(abs(dv(:,j)),mask=common)/count(common), &
            maxval(abs(dv(:,j)),mask=common),iv_us(j)
    end do
    print '(a)', 'Failure breakdown: method,status,count (excluding OK and lower bound)'
    do j=1,3
        do st=1,maxval(iv(:,j)%status)
            if (st==qf_at_lower.or.count(iv(:,j)%status==st)==0) cycle
            print '(a,2(",",i0))',trim(label(j)),st,count(iv(:,j)%status==st)
        end do
    end do
    call speed(acc)
    print '(a,f18.5)', 'Timing checksum: ',acc
contains
    subroutine price_row(name,mask)
        character(*), intent(in) :: name
        logical, intent(in) :: mask(:)
        integer :: j
        print '(a,",",i0,3(",",f12.7))',name,count(mask),(sqrt(sum(err(:,j)**2,mask=mask)/count(mask)),j=1,3)
    end subroutine

    subroutine speed(sumcheck)
        real(dp), intent(inout) :: sumcheck
        integer, parameter :: m=100,repeats=10000
        character(13), parameter :: paths(5)=[character(13)::'Ju scalar','Ju strip','BAW scalar','BAW strip','Bjerksund']
        integer :: i,j,mode,h,ss(m),calls
        real(dp) :: k(m),s,p,begin,finish,seconds(5),tmp
        type(ju_zhong_result) :: jj(m),x
        type(baw_result) :: aa(m),y
        type(bjerksund_result) :: zz
        do j=1,m
            ss(j)=merge(qf_put,qf_call,j<=m/2)
            k(j)=78._dp+mod(j-1,m/2)*.9_dp
        end do
        call ju_zhong_strip(ss,100._dp,k,1._dp,.05_dp,.03_dp,.25_dp,jj,calls)
        if (calls/=2) error stop 'expected two mixed-strip boundary setups'
        print '(a)', '100-contract strip, median CPU microseconds per full strip; 5 trials'
        do mode=1,5
            do h=1,5
                call cpu_time(begin)
                do i=1,repeats
                    s=100+mod(i,7)*.0001_dp
                    p=0
                    select case(mode)
                    case(1)
                        do j=1,m
                            x=ju_zhong_price(ss(j),s,k(j),1._dp,.05_dp,.03_dp,.25_dp)
                            p=p+x%price
                        end do
                    case(2)
                        call ju_zhong_strip(ss,s,k,1._dp,.05_dp,.03_dp,.25_dp,jj)
                        p=sum(jj%price)
                    case(3)
                        do j=1,m
                            y=baw_price(ss(j),s,k(j),1._dp,.05_dp,.03_dp,.25_dp)
                            p=p+y%price
                        end do
                    case(4)
                        aa=baw_strip(ss,s,k,1._dp,.05_dp,.03_dp,.25_dp)
                        p=sum(aa%price)
                    case(5)
                        do j=1,m
                            zz=bjerksund_price(ss(j),s,k(j),1._dp,.05_dp,.03_dp,.25_dp)
                            p=p+zz%price
                        end do
                    end select
                    sumcheck=sumcheck+p
                end do
                call cpu_time(finish)
                seconds(h)=(finish-begin)*1.e6_dp/repeats
            end do
            do i=1,3
                j=minloc(seconds(i:),dim=1)+i-1
                tmp=seconds(i)
                seconds(i)=seconds(j)
                seconds(j)=tmp
            end do
            print '(a,",",f12.5)',trim(paths(mode)),seconds(3)
        end do
    end subroutine
end program

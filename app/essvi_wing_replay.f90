module essvi_wing_replay_context
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp
    implicit none
    private
    public :: coefficient
contains
    pure real(dp) function coefficient(t,spot,grid) result(vol)
        ! Column zero holds the shared log-domain and the expiry knots.
        real(dp), intent(in) :: t,spot,grid(0:,0:)
        real(dp) :: k,u,v,s,t0,fx,fy
        integer :: i,j,b,ne,nt,nk
        vol=ieee_value(0._dp,ieee_quiet_nan)
        nk=ubound(grid,1)
        ne=nint(grid(1,0))
        nt=ubound(grid,2)/ne-1
        k=log(spot)
        s=grid(0,0)
        if (abs(k)>s .or. t<0 .or. t>grid(ne+1,0)) return
        b=1
        do while(b<ne)
            if (t<grid(b+1,0)) exit
            b=b+1
        end do
        t0=0
        if (b>1) t0=grid(b,0)
        u=nk*(1+k/s)/2
        v=nt*(t-t0)/(grid(b+1,0)-t0)
        i=min(nk-1,int(u))
        j=min(nt-1,int(v))
        fx=u-i
        fy=v-j
        j=j+1+(b-1)*(nt+1)
        vol=sqrt((1-fy)*((1-fx)*grid(i,j)+fx*grid(i+1,j))+fy*((1-fx)*grid(i,j+1)+fx*grid(i+1,j+1)))
    end function coefficient
end module essvi_wing_replay_context

! Benchmark harness. Input carries repaired training prices and held-out strikes only.
program essvi_wing_replay
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_put,qf_call
    use qf_discount, only: forward_path
    use qf_ssvi, only: essvi_fit_result,ssvi_price,fit_essvi_prices,evaluate_essvi
    use qf_dupire, only: essvi_wing_local_vol,dupire_result,dupire_status_name
    use qf_fd, only: fd_result,local_vol_fd_price_with_context
    use essvi_wing_replay_context, only: coefficient
    implicit none
    integer, parameter :: space(4)=[400,600,900,1800], time(4)=[900,900,900,1800]
    real(dp), parameter :: domain(4)=[4._dp,6._dp,9._dp,9._dp]
    integer :: nk,nt,ne,i,j,n(16),nq(16),p,ios,bucket,it,ik,side,l,wing_count,knot_side
    real(dp) :: spot,k,c,put,m,t0,t1,t,gmin,wtmin,extent,limit,mesh,payoff_strike,price(4),analytic
    real(dp) :: times(16),discount(16),forward(16),pv(16),klo(16),khi(16),xs(1024),target(1024),queries(64,16)
    real(dp), allocatable :: table(:,:)
    character(32) :: option
    logical :: wing
    type(essvi_fit_result) :: fit
    type(dupire_result) :: node
    type(ssvi_price) :: ref
    type(forward_path) :: zero
    type(fd_result) :: value

    nk=1000
    nt=60
    if (command_argument_count()==1) then
        call get_command_argument(1,option)
        if (option/='--dense-table') error stop 'expected --dense-table'
        nk=2000
        nt=180
    else if (command_argument_count()/=0) then
        error stop 'expected at most one argument'
    end if
    read(*,*,iostat=ios) ne,spot
    if (ios/=0) error stop 'bad panel header'
    if (ne<2 .or. ne>16 .or. .not. ieee_is_finite(spot)) error stop 'bad panel size or spot'
    if (spot<=0) error stop 'bad spot'
    p=0
    do i=1,ne
        read(*,*,iostat=ios) n(i),nq(i),times(i),discount(i),forward(i)
        if (ios/=0) error stop 'bad slice header'
        if (n(i)<3 .or. n(i)>64 .or. nq(i)<1 .or. nq(i)>64) error stop 'bad slice size'
        if (.not. all(ieee_is_finite([times(i),discount(i),forward(i)]))) error stop 'nonfinite slice header'
        if (min(times(i),discount(i),forward(i))<=0) error stop 'bad slice header values'
        pv(i)=discount(i)*forward(i)
        do j=1,n(i)
            read(*,*,iostat=ios) k,c,put
            if (ios/=0) error stop 'bad training row'
            if (.not. all(ieee_is_finite([k,c,put]))) error stop 'nonfinite training row'
            if (k<=0 .or. min(c,put)<0) error stop 'bad training prices or strike'
            xs(p+j)=log(k/forward(i))
            target(p+j)=c/pv(i)
        end do
        klo(i)=minval(xs(p+1:p+n(i)))
        khi(i)=maxval(xs(p+1:p+n(i)))
        p=p+n(i)
        do j=1,nq(i)
            read(*,*,iostat=ios) k
            if (ios/=0 .or. .not. ieee_is_finite(k)) error stop 'bad query strike'
            if (k<=0) error stop 'nonpositive query strike'
            queries(j,i)=k/forward(i)
        end do
    end do
    if (any(times(2:ne)-times(:ne-1)<1.e-10_dp)) error stop 'nonincreasing expiries'
    fit=fit_essvi_prices(n(:ne),xs(:p),target(:p),pv(:ne))
    if (fit%status/=qf_ok .or. .not. fit%converged) error stop 'eSSVI fit did not converge'
    ! In forward units the model starts at 1, has zero drift and no discount.
    ! A zero-rate path inserts each maturity knot into the PDE time mesh.
    ! Each solve uses its own mesh width but the same common coefficient table.
    limit=0
    do i=1,ne
        mesh=sqrt(fit%theta(i)/times(i))
        extent=maxval(abs(log(queries(:nq(i),i))))+.5_dp*fit%theta(i)+maxval(domain)*mesh*sqrt(times(i))
        limit=max(limit,extent)
    end do
    limit=1.01_dp*limit
    allocate(table(0:nk,0:ne*(nt+1)))
    table(:,0)=0
    table(0,0)=limit
    table(1,0)=ne
    table(2:ne+1,0)=times(:ne)
    wing_count=0
    gmin=huge(1._dp)
    wtmin=huge(1._dp)
    do bucket=1,ne
        t0=0
        if (bucket>1) t0=times(bucket-1)
        t1=times(bucket)
        do it=0,nt
            t=t0+(t1-t0)*real(it,dp)/nt
            knot_side=0
            if (it==0) then
                t=t0
                knot_side=1
            else if (it==nt) then
                t=t1
                knot_side=-1
            end if
            do ik=0,nk
                m=limit*(2*real(ik,dp)/nk-1)
                call essvi_wing_local_vol(fit,times(:ne),klo(:ne),khi(:ne),t,m,limit,node,wing,knot_side,0._dp)
                if (node%status/=qf_ok) then
                    print *,t,m,dupire_status_name(node%status)
                    error stop 'coefficient domain failed calendar or butterfly check'
                end if
                table(ik,1+(bucket-1)*(nt+1)+it)=node%local_variance
                if (wing) wing_count=wing_count+1
                gmin=min(gmin,node%density_factor)
                wtmin=min(wtmin,node%calendar_derivative)
            end do
        end do
    end do
    print '(a,es24.16)','fit,',fit%rms
    print '(a,i0,a,i0,3(a,es24.16))','audit,',ne*(nt+1)*(nk+1),',',wing_count,',',gmin,',',wtmin,',',limit
    print '(a)','slice,query,side,analytic,narrow,middle,wide,wide_refined,wide_log_extent'
    do i=1,ne
        zero%ends=times(:i)
        zero%rates=spread(0._dp,1,i)
        mesh=sqrt(fit%theta(i)/times(i))
        do j=1,nq(i)
            payoff_strike=queries(j,i)
            k=log(payoff_strike)
            side=merge(qf_put,qf_call,k<0)
            ref=evaluate_essvi(fit,i,k)
            if (ref%status/=qf_ok) error stop 'analytic European reference failed'
            analytic=pv(i)*merge(ref%normalized_put,ref%normalized_call,side==qf_put)
            do l=1,4
                value=local_vol_fd_price_with_context(side,1._dp,payoff_strike,times(i),0._dp,0._dp,coefficient,table, &
                    mesh,space(l),time(l),american=.false.,domain_sd=domain(l),rate_path=zero)
                if (value%status/=qf_ok) error stop 'local-vol European repricing failed'
                price(l)=pv(i)*value%price
            end do
            extent=abs(k)+.5_dp*fit%theta(i)+domain(4)*sqrt(fit%theta(i))
            write(*,'(i0,2(a,i0),6(a,es24.16))') i,',',j,',',side,',',analytic, &
                ',',price(1),',',price(2),',',price(3),',',price(4),',',extent
        end do
    end do
end program essvi_wing_replay

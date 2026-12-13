program test_sv_mc_calendar
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_sv_mc_calendar
    use qf_discount, only: forward_path
    implicit none
    real(dp), parameter :: s=100._dp,r=.03_dp,q=.012_dp,vol=.22_dp,t(2)=[.25_dp,.75_dp],k(2)=[100._dp,100._dp]
    real(dp), parameter :: w(2)=[-1._dp,1._dp]
    integer, parameter :: rights(2)=[qf_call,qf_call],np=262144
    type(calendar_mc_result) :: out,check,ordinary
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(forward_path) :: rate,yield
    real(dp) :: exact(2),sd,naive,mean,expected(2)
    integer :: i

    model=heston_parameters(vol**2,1._dp,vol**2,0._dp,-.6_dp)
    call black_oracle(exact,sd)
    out=heston_european_mc_calendar(rights,s,k,t,r,q,model,w,np,32,54)
    call check_moments(out,sum(w*exact),sd,np)
    if (out%expiry_count/=2 .or. out%simulation_steps/=2) error stop 'exact variance integration has one step per interval'
    do i=1,2
        if (abs(out%legs(i)%price-exact(i))>4*out%legs(i)%standard_error) error stop 'European marginal price'
    end do
    naive=norm2(out%legs%standard_error)
    if (naive<=1.2_dp*out%position%standard_error) error stop 'calendar covariance not captured'
    print '(a,5f14.8)', 'Black calendar: exact and MC price, exact and MC SE, naive SE ', &
        sum(w*exact),out%position%price,sd/sqrt(real(np,dp)),out%position%standard_error,naive

    check=heston_european_mc_calendar(rights,s,k,t(2:1:-1),r,q,model,w(2:1:-1),np,32,54)
    if (check%position%status/=qf_ok .or. check%position%price/=out%position%price .or. &
        check%position%standard_error/=out%position%standard_error .or. &
        any(check%legs%price/=out%legs(2:1:-1)%price)) error stop 'input order should not affect simulation'
    check=heston_european_mc_calendar(rights,s,k,[t(1),t(1)],r,q,model,w,8192,32,54)
    if (check%position%status/=qf_ok .or. check%expiry_count/=1 .or. &
        check%position%price/=0 .or. check%position%standard_error/=0) error stop 'same expiry should deduplicate and cancel'

    ! Pure jump model with two exact Poisson increments, a separate oracle
    ! for Bates dependence rather than only checking the leg prices.
    model=heston_parameters(0._dp,1._dp,0._dp,.5_dp,-.6_dp)
    jump=bates_jumps(.9_dp,log(.75_dp),0._dp)
    call poisson_oracle(mean,sd)
    out=bates_european_mc_calendar(rights,s,k,t,r,q,model,jump,w,np,32,82)
    call check_moments(out,mean,sd,np)
    print '(a,4f14.8)', 'Pure jump calendar: exact and MC price, exact and MC SE ', &
        mean,out%position%price,sd/sqrt(real(np,dp)),out%position%standard_error

    model=heston_parameters(.034_dp,1.4_dp,.05_dp,.5_dp,-.65_dp)
    ordinary=heston_european_mc_calendar(rights,s,k,t,r,q,model,w,8192,32,31)
    jump=bates_jumps(0._dp,-.12_dp,.2_dp)
    check=bates_european_mc_calendar(rights,s,k,t,r,q,model,jump,w,8192,32,31)
    if (check%position%status/=qf_ok .or. check%position%price/=ordinary%position%price .or. &
        check%position%standard_error/=ordinary%position%standard_error) error stop 'zero-jump seeded equality'

    ! Deterministic no-diffusion term-curve limit: early discount and
    ! equity carry both differ from their late averages.
    model=heston_parameters(0._dp,1._dp,0._dp,0._dp,0._dp)
    rate=forward_path(t,[.16_dp,.015_dp])
    yield=forward_path(t,[.01_dp,.025_dp])
    check=heston_european_mc_calendar(rights,110._dp,k,t,0._dp,0._dp,model,w,4096,32,31,rate,yield)
    expected=110*exp(-[.0025_dp,.015_dp])-100*exp(-[.04_dp,.0475_dp])
    if (check%position%status/=qf_ok .or. any(abs(check%legs%price-expected)>1.e-12_dp) .or. &
        maxval(check%legs%standard_error)>1.e-13_dp) error stop 'dated term carry'
    check=heston_european_mc_calendar([qf_call,qf_put],110._dp,k,[0._dp,0._dp],0._dp,0._dp,model,[1._dp,1._dp])
    if (check%position%status/=qf_ok .or. check%position%price/=10 .or. check%pricing_paths/=0) error stop 'expiry today'
    check=heston_european_mc_calendar(rights,s,k,t,r,q,model,w,rate_path=forward_path([.5_dp],[.04_dp]))
    if (check%position%status/=qf_invalid) error stop 'curve must cover latest expiry'
contains
    subroutine check_moments(x,mean,sd,n)
        type(calendar_mc_result), intent(in) :: x
        real(dp), intent(in) :: mean,sd
        integer, intent(in) :: n
        real(dp) :: se
        se=sd/sqrt(real(n,dp))
        if (x%position%status/=qf_ok .or. x%pricing_paths/=n) error stop 'calendar status'
        if (abs(x%position%price-mean)>4*se) error stop 'calendar mean'
        if (abs(x%position%standard_error/se-1)>.025_dp) error stop 'calendar sampling error/covariance'
        if (abs(x%position%price-sum(w*x%legs%price))>1.e-11_dp) error stop 'calendar aggregation'
    end subroutine check_moments

    pure elemental function cdf(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: v
        v=.5_dp*erfc(-x/sqrt(2._dp))
    end function cdf

    pure elemental function undiscounted_call(s0,k0,dt) result(v)
        real(dp), intent(in) :: s0,k0,dt
        real(dp) :: v,mu,sigma,z
        mu=(r-q-.5_dp*vol**2)*dt
        sigma=vol*sqrt(dt)
        z=(log(s0/k0)+mu)/sigma
        v=s0*exp((r-q)*dt)*cdf(z+sigma)-k0*cdf(z)
    end function undiscounted_call

    pure subroutine black_oracle(mean,sd)
        real(dp), intent(out) :: mean(2),sd
        integer, parameter :: intervals=8192
        integer :: i
        real(dp) :: sigma(2),mu(2),z(2),second(2),a,b,dz,normal,st,term,cross
        sigma=vol*sqrt(t)
        mu=(r-q-.5_dp*vol**2)*t
        z=(log(s/k)+mu)/sigma
        mean=exp(-r*t)*undiscounted_call(s,k,t)
        second=exp(-2*r*t)*(s*s*exp(2*mu+2*sigma**2)*cdf(z+2*sigma) &
            -2*k*s*exp(mu+.5_dp*sigma**2)*cdf(z+sigma)+k*k*cdf(z))
        ! Cross moment: condition on the early lognormal spot and
        ! integrate the late conditional call across the early ITM region.
        a=-z(1)
        b=12
        dz=(b-a)/intervals
        cross=0
        do i=0,intervals
            normal=a+dz*i
            st=s*exp(mu(1)+sigma(1)*normal)
            term=max(0._dp,st-k(1))*undiscounted_call(st,k(2),t(2)-t(1))
            term=term*exp(-normal**2/2)/sqrt(2*acos(-1._dp))
            if (i>0 .and. i<intervals) term=term*merge(2,4,mod(i,2)==0)
            cross=cross+term
        end do
        cross=cross*dz/3*exp(-r*sum(t))
        sd=sqrt(sum(second)-2*cross-(mean(2)-mean(1))**2)
    end subroutine black_oracle

    pure subroutine poisson_oracle(mean,sd)
        real(dp), intent(out) :: mean,sd
        real(dp) :: a,b,x,y,z,m2
        integer :: i,j
        a=exp(-.225_dp)
        mean=0
        m2=0
        do i=0,16
            x=s*exp(.243_dp*t(1))*.75_dp**i
            b=exp(-.45_dp)
            do j=0,16
                y=x*exp(.243_dp*(t(2)-t(1)))*.75_dp**j
                z=exp(-r*t(2))*max(0._dp,y-k(2))-exp(-r*t(1))*max(0._dp,x-k(1))
                mean=mean+a*b*z
                m2=m2+a*b*z*z
                b=b*.45_dp/(j+1)
            end do
            a=a*.225_dp/(i+1)
        end do
        sd=sqrt(m2-mean*mean)
    end subroutine poisson_oracle
end program test_sv_mc_calendar

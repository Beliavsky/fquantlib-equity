! Lognormal Hagan SABR approximation and fixed-beta fit.
! QuantLib 1.41 sabr.cpp and SABRInterpolation: see licenses/quantlib-sabr-smile.txt.
module qf_sabr_smile
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_ill_conditioned,qf_no_convergence
    use qf_sabr, only: sabr_parameters
    use qf_fit_linalg, only: solve,jacobian_rank
    implicit none
    private
    real(dp), parameter :: lb(3)=[1.e-5_dp,0._dp,-.995_dp],ub(3)=[5._dp,5._dp,.995_dp]
    integer, parameter, public :: sabr_smile_max_quotes=256
    type, public :: sabr_fit_result
        type(sabr_parameters) :: model
        real(dp) :: rms,weighted_rms,max_error
        integer :: status=qf_invalid,rank=0,iterations=0
        logical :: at_bound=.false.
    end type
    public :: sabr_lognormal_vol,fit_sabr_smile
contains
    pure elemental function sabr_lognormal_vol(forward,strike,t,model) result(vol)
        real(dp), intent(in) :: forward,strike,t
        type(sabr_parameters), intent(in) :: model
        real(dp) :: vol,m,a
        vol=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([forward,strike,t,model%alpha,model%beta,model%nu,model%rho]))) return
        if (min(forward,strike)<1.e-60_dp.or.max(forward,strike)>1.e60_dp) return
        if (t<0.or.t>100.or.model%alpha<=0.or.model%alpha>1.e60_dp) return
        if (model%beta<0.or.model%beta>1.or.model%nu<0.or.model%nu>100.or.abs(model%rho)>=1) return
        m=log(forward/strike)
        if (abs(m)>20) return
        a=model%alpha*exp((model%beta-1)*log(forward))
        if (a<1.e-15_dp.or.a>100) return
        vol=hagan(m,t,model%beta,a,model%nu,model%rho)
    end function

    pure elemental function hagan(m,t,beta,a,nu,rho) result(vol)
        real(dp), intent(in) :: m,t,beta,a,nu,rho
        real(dp) :: vol,g,z,x,c,b,fac,res,r
        b=1-beta
        g=a*exp(b*m/2) ! alpha / (F*K)**[(1-beta)/2]
        z=nu*m/g
        c=(b*m)**2
        if (abs(z)<1.e-4_dp) then
            fac=1+z*(-rho/2+z*((2-3*rho*rho)/12+z*rho*(5-6*rho*rho)/24))
        else
            r=sqrt((1-rho)*(1+rho))
            ! Equivalent to the log ratio, without subtracting two
            ! nearly equal, large terms in the negative wing.
            x=asinh((z-rho)/r)+atanh(rho)
            fac=z/x
        end if
        res=g*fac*(1+t*((b*g)**2/24+rho*beta*nu*g/4+(2-3*rho*rho)*nu*nu/24))/(1+c/24+c*c/1920)
        vol=ieee_value(0._dp,ieee_quiet_nan)
        if (res>0.and.ieee_is_finite(res)) vol=res
    end function

    pure function fit_sabr_smile(forward,t,beta,strikes,market_vols,vega_weighted) result(out)
        real(dp), intent(in) :: forward,t,beta,strikes(:),market_vols(:)
        logical, intent(in), optional :: vega_weighted
        type(sabr_fit_result) :: out
        real(dp) :: m(size(strikes)),w(size(strikes)),p(3),bestp(3),sol(3),z(size(strikes)), &
            a0,best,cost,nan,sd(size(strikes)),d1(size(strikes)),resid(size(strikes)),j(size(strikes),3)
        integer :: i,n,it,nearest
        logical :: use_vega,converged,best_converged,ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out%model=sabr_parameters(nan,beta,nan,nan)
        out%rms=nan
        out%weighted_rms=nan
        out%max_error=nan
        n=size(strikes)
        if (n<3.or.n>sabr_smile_max_quotes.or.size(market_vols)/=n) return
        if (.not.all(ieee_is_finite([forward,t,beta,strikes,market_vols]))) return
        if (forward<1.e-60_dp.or.forward>1.e60_dp.or.t<1.e-8_dp.or.t>50.or.beta<0.or.beta>1) return
        if (minval(strikes)<1.e-60_dp.or.maxval(strikes)>1.e60_dp.or.any(strikes(2:)<=strikes(:n-1))) return
        if (minval(market_vols)<1.e-5_dp.or.maxval(market_vols)>5) return
        m=log(forward/strikes)
        if (maxval(abs(m))>5) return
        use_vega=.false.
        if (present(vega_weighted)) use_vega=vega_weighted
        w=1._dp/sqrt(real(n,dp))
        if (use_vega) then
            sd=market_vols*sqrt(t)
            d1=m/sd+sd/2
            z=-.5_dp*d1*d1
            w=exp(.5_dp*(z-maxval(z)))
            w=w/sqrt(sum(w*w))
        end if
        nearest=minloc(abs(m),dim=1)
        a0=max(lb(1),min(ub(1),market_vols(nearest)))
        best=huge(1._dp)
        bestp=0
        best_converged=.false.
        do i=1,8
            select case(i)
            case(1)
                p=[a0,.4_dp,0._dp]
            case(2)
                p=[a0,.8_dp,-.6_dp]
            case(3)
                p=[a0,.8_dp,.6_dp]
            case(4)
                p=[.9_dp*a0,1.3_dp,0._dp]
            case(5)
                p=[a0,.08_dp,-.35_dp]
            case(6)
                p=[a0,.08_dp,.35_dp]
            case(7)
                p=[a0,2.0_dp,-.3_dp]
            case default
                p=[a0,2.0_dp,.3_dp]
            end select
            p=max(lb,min(ub,p))
            call optimize(m,t,beta,market_vols,w,p,sol,cost,it,converged)
            if (cost<best) then
                best=cost
                bestp=sol
                out%iterations=it
                best_converged=converged
            end if
            if (best<=1.e-25_dp) exit
        end do
        out%status=qf_no_convergence
        if (best==huge(1._dp)) return
        p=bestp
        z=hagan(m,t,beta,p(1),p(2),p(3))-market_vols
        out%model=sabr_parameters(p(1)*exp((1-beta)*log(forward)),beta,p(2),p(3))
        out%rms=sqrt(sum(z*z)/n)
        out%weighted_rms=sqrt(best)
        out%max_error=maxval(abs(z))
        resid=w*z
        call derivative(m,t,beta,market_vols,w,p,resid,j,ok)
        if (.not.ok) return
        out%rank=jacobian_rank(j)
        out%at_bound=any(p-lb<1.e-8_dp.or.ub-p<1.e-8_dp)
        if (out%rank<3.or.p(2)<1.e-7_dp) then
            out%status=qf_ill_conditioned
        else if (best_converged) then
            out%status=qf_ok
        end if
    end function

    pure subroutine residual(m,t,beta,target,w,p,r,cost,ok)
        real(dp), intent(in) :: m(:),t,beta,target(:),w(:),p(3)
        real(dp), intent(out) :: r(:),cost
        logical, intent(out) :: ok
        r=hagan(m,t,beta,p(1),p(2),p(3))
        ok=all(ieee_is_finite(r))
        cost=huge(1._dp)
        if (.not.ok) return
        r=w*(r-target)
        cost=sum(r*r)
    end subroutine

    pure subroutine derivative(m,t,beta,target,w,p,base,j,ok)
        real(dp), intent(in) :: m(:),t,beta,target(:),w(:),p(3),base(:)
        real(dp), intent(out) :: j(:,:)
        logical, intent(out) :: ok
        real(dp) :: a(3),b(3),u(size(base)),v(size(base)),h,c
        logical :: upper_ok,lower_ok
        integer :: i
        ok=.false.
        do i=1,3
            a=p
            b=p
            h=3.e-6_dp*max(0.01_dp,abs(p(i)))
            a(i)=min(ub(i),p(i)+h)
            b(i)=max(lb(i),p(i)-h)
            call residual(m,t,beta,target,w,a,u,c,upper_ok)
            call residual(m,t,beta,target,w,b,v,c,lower_ok)
            if (upper_ok.and.lower_ok) then
                j(:,i)=(u-v)/(a(i)-b(i))
            else if (upper_ok.and.a(i)>p(i)) then
                j(:,i)=(u-base)/(a(i)-p(i))
            else if (lower_ok.and.b(i)<p(i)) then
                j(:,i)=(base-v)/(p(i)-b(i))
            else
                return
            end if
        end do
        ok=.true.
    end subroutine

    pure subroutine optimize(m,t,beta,target,w,start,p,cost,it,converged)
        real(dp), intent(in) :: m(:),t,beta,target(:),w(:),start(3)
        real(dp), intent(out) :: p(3),cost
        integer, intent(out) :: it
        logical, intent(out) :: converged
        real(dp) :: base(size(m)),new(size(m)),j(size(m),3),g(3),normal(3,3),mat(3,3),step(3),trial(3)
        real(dp) :: lambda,ct,dmax
        logical :: ok,accepted,active(3)
        integer :: i,k
        converged=.false.
        it=0
        p=start
        call residual(m,t,beta,target,w,p,base,cost,ok)
        if (.not.ok) return
        lambda=1.e-4_dp
        do it=1,100
            if (cost<1.e-25_dp) then
                converged=.true.
                exit
            end if
            call derivative(m,t,beta,target,w,p,base,j,ok)
            if (.not.ok) exit
            normal=matmul(transpose(j),j)
            g=matmul(transpose(j),base)
            active=(p<=lb.and.g>0).or.(p>=ub.and.g<0)
            where(active) g=0
            dmax=max(1.e-12_dp,maxval(abs(normal)))
            if (maxval(abs(g))<2.e-11_dp*sqrt(dmax)) then
                converged=.true.
                exit
            end if
            accepted=.false.
            do k=1,16
                mat=normal
                do i=1,3
                    if (active(i)) then
                        mat(i,:)=0
                        mat(:,i)=0
                        mat(i,i)=dmax
                    else
                        mat(i,i)=mat(i,i)+lambda*max(mat(i,i),dmax*1.e-8_dp)
                    end if
                end do
                step=-g
                call solve(mat,step,ok)
                if (ok) then
                    trial=max(lb,min(ub,p+step))
                    call residual(m,t,beta,target,w,trial,new,ct,ok)
                    if (ok.and.ct<cost) then
                        p=trial
                        base=new
                        cost=ct
                        lambda=max(1.e-11_dp,lambda/3)
                        accepted=.true.
                        exit
                    end if
                end if
                lambda=lambda*10
            end do
            if (.not.accepted) exit
        end do
        it=min(100,it)
    end subroutine
end module

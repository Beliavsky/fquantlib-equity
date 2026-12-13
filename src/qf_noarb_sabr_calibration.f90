! Fixed-beta adaptation of QuantLib 1.44 NoArbSabrInterpolation / XABR objective.
! See licenses/quantlib-noarb-sabr.txt. The bounded LM search is native.
module qf_noarb_sabr_calibration
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_ill_conditioned,qf_call,qf_put
    use qf_sabr, only: sabr_parameters
    use qf_sabr_smile, only: sabr_fit_result,sabr_smile_max_quotes,fit_sabr_smile
    use qf_noarb_sabr
    use qf_fit_linalg, only: solve,jacobian_rank
    implicit none
    private
    real(dp), parameter :: lb(3)=[.05_dp,.01_dp,-.99_dp],ub(3)=[1._dp,.8_dp,.99_dp]
    public :: fit_noarb_sabr_smile,noarb_sabr_iv_rms
contains
    ! Report normalized quote-vega RMS with QuantLib's sample-size adjustment.
    pure function noarb_sabr_iv_rms(forward,t,strikes,target,predicted,vega_weighted) result(rms)
        real(dp), intent(in) :: forward,t,strikes(:),target(:),predicted(:)
        logical, intent(in), optional :: vega_weighted
        real(dp) :: rms,w(size(strikes))
        logical :: use_vega
        integer :: n
        rms=ieee_value(0._dp,ieee_quiet_nan)
        n=size(strikes)
        if (n<1.or.size(target)/=n.or.size(predicted)/=n) return
        if (.not.all(ieee_is_finite([forward,t,strikes,target,predicted]))) return
        if (min(forward,minval(strikes))<1.e-60_dp.or.max(forward,maxval(strikes))>1.e60_dp) return
        if (t<1.e-5_dp.or.t>30.or.minval(target)<1.e-5_dp.or.maxval(target)>5) return
        if (minval(predicted)<0.or.maxval(predicted)>10) return
        use_vega=.true.
        if (present(vega_weighted)) use_vega=vega_weighted
        w=quote_weights(log(forward/strikes),t,target,use_vega)
        rms=sqrt(sum((w*(predicted-target))**2)*real(n,dp)/real(max(1,n-1),dp))
    end function

    pure function quote_weights(m,t,target,use_vega) result(w)
        real(dp), intent(in) :: m(:),t,target(:)
        logical, intent(in) :: use_vega
        real(dp) :: w(size(m)),sd(size(m)),d1(size(m)),z(size(m))
        w=1._dp/sqrt(real(size(m),dp))
        if (.not.use_vega) return
        sd=target*sqrt(t)
        d1=m/sd+sd/2
        z=-.5_dp*d1*d1
        w=exp(.5_dp*(z-maxval(z)))
        w=w/sqrt(sum(w*w))
    end function

    pure elemental function model_of(p1,p2,p3,f,beta) result(model)
        real(dp), intent(in) :: p1,p2,p3,f,beta
        type(sabr_parameters) :: model
        model=sabr_parameters(p1*exp((1-beta)*log(f)),beta,p2,p3)
    end function
    pure function fit_noarb_sabr_smile(table,forward,t,beta,strikes,market_vols,vega_weighted) result(out)
        type(noarb_sabr_table), intent(in) :: table
        real(dp), intent(in) :: forward,t,beta,strikes(:),market_vols(:)
        logical, intent(in), optional :: vega_weighted
        type(sabr_fit_result) :: out
        real(dp) :: m(size(strikes)),w(size(strikes)),p(3),bestp(3),sol(3),z(size(strikes)), &
            a0,best,cost,nan,resid(size(strikes)),j(size(strikes),3)
        type(sabr_fit_result) :: seed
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
        if (forward<1.e-30_dp.or.forward>1.e30_dp.or.t<1.e-5_dp.or.t>30.or.beta<.01_dp.or.beta>.99_dp) return
        if (minval(strikes)<1.e-60_dp.or.maxval(strikes)>1.e60_dp.or.any(strikes(2:)<=strikes(:n-1))) return
        if (minval(market_vols)<1.e-5_dp.or.maxval(market_vols)>5) return
        m=log(forward/strikes)
        if (maxval(abs(m))>5) return
        use_vega=.true.
        if (present(vega_weighted)) use_vega=vega_weighted
        w=quote_weights(m,t,market_vols,use_vega)
        seed=fit_sabr_smile(forward,t,beta,strikes,market_vols,use_vega)
        nearest=minloc(abs(m),dim=1)
        a0=max(lb(1),min(ub(1),market_vols(nearest)))
        best=huge(1._dp)
        bestp=0
        best_converged=.false.
        do i=1,8
            select case(i)
            case(1)
                p=[a0,.4_dp,0._dp]
                if (seed%status==qf_ok) p=[seed%model%alpha*exp((beta-1)*log(forward)),seed%model%nu,seed%model%rho]
            case(2)
                p=[a0,.4_dp,0._dp]
            case(3)
                p=[a0,.6_dp,-.55_dp]
            case(4)
                p=[a0,.6_dp,.55_dp]
            case(5)
                p=[a0,.15_dp,-.3_dp]
            case(6)
                p=[a0,.15_dp,.3_dp]
            case(7)
                p=[a0,.8_dp,-.8_dp]
            case default
                p=[a0,.8_dp,.8_dp]
            end select
            p=max(lb,min(ub,p))
            call optimize(table,forward,strikes,t,beta,market_vols,w,p,sol,cost,it,converged)
            if (cost<best) then
                best=cost
                bestp=sol
                out%iterations=it
                best_converged=converged
            end if
            if (best<=1.e-19_dp) exit
        end do
        out%status=qf_no_convergence
        if (best==huge(1._dp)) return
        p=bestp
        call model_vols(table,forward,strikes,t,beta,p,z,ok)
        if (.not.ok) return
        z=z-market_vols
        out%model=model_of(p(1),p(2),p(3),forward,beta)
        out%rms=sqrt(sum(z*z)/n)
        out%weighted_rms=sqrt(best*real(n,dp)/real(n-1,dp))
        out%max_error=maxval(abs(z))
        resid=w*z
        call derivative(table,forward,strikes,t,beta,market_vols,w,p,resid,j,ok)
        if (.not.ok) return
        out%rank=jacobian_rank(j)
        out%at_bound=any(p-lb<1.e-8_dp.or.ub-p<1.e-8_dp)
        if (out%rank<3) then
            out%status=qf_ill_conditioned
        else if (best_converged) then
            out%status=qf_ok
        end if
    end function

    pure subroutine model_vols(table,f,strikes,t,beta,p,vol,ok)
        type(noarb_sabr_table), intent(in) :: table
        real(dp), intent(in) :: f,strikes(:),t,beta,p(3)
        real(dp), intent(out) :: vol(:)
        logical, intent(out) :: ok
        type(noarb_sabr_smile) :: smile
        type(noarb_sabr_quote) :: quote(size(strikes))
        type(noarb_sabr_info) :: info
        ok=.false.
        vol=0
        smile=make_noarb_sabr_smile(table,f,t,model_of(p(1),p(2),p(3),f,beta))
        info=noarb_sabr_diagnostics(smile)
        if (info%status/=qf_ok) return
        quote=noarb_sabr_price(smile,merge(qf_put,qf_call,strikes<f),strikes,1._dp)
        if (any(quote%status/=qf_ok).or.any(quote%iv_status/=qf_ok)) return
        if (.not.all(ieee_is_finite(quote%implied_vol))) return
        if (any(quote%implied_vol<=0)) return
        vol=quote%implied_vol
        ok=.true.
    end subroutine

    pure subroutine residual(table,f,strikes,t,beta,target,w,p,r,cost,ok)
        type(noarb_sabr_table), intent(in) :: table
        real(dp), intent(in) :: f,strikes(:),t,beta,target(:),w(:),p(3)
        real(dp), intent(out) :: r(:),cost
        logical, intent(out) :: ok
        call model_vols(table,f,strikes,t,beta,p,r,ok)
        cost=huge(1._dp)
        if (.not.ok) return
        r=w*(r-target)
        cost=sum(r*r)
    end subroutine

    pure subroutine derivative(table,f,strikes,t,beta,target,w,p,base,j,ok)
        type(noarb_sabr_table), intent(in) :: table
        real(dp), intent(in) :: f,strikes(:),t,beta,target(:),w(:),p(3),base(:)
        real(dp), intent(out) :: j(:,:)
        logical, intent(out) :: ok
        real(dp) :: a(3),b(3),u(size(base)),v(size(base)),h,c
        logical :: upper_ok,lower_ok
        integer :: i
        ok=.false.
        do i=1,3
            a=p
            b=p
            h=2.e-5_dp*max(0.05_dp,abs(p(i)))
            a(i)=min(ub(i),p(i)+h)
            b(i)=max(lb(i),p(i)-h)
            call residual(table,f,strikes,t,beta,target,w,a,u,c,upper_ok)
            call residual(table,f,strikes,t,beta,target,w,b,v,c,lower_ok)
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

    pure subroutine optimize(table,f,strikes,t,beta,target,w,start,p,cost,it,converged)
        type(noarb_sabr_table), intent(in) :: table
        real(dp), intent(in) :: f,strikes(:),t,beta,target(:),w(:),start(3)
        real(dp), intent(out) :: p(3),cost
        integer, intent(out) :: it
        logical, intent(out) :: converged
        real(dp) :: base(size(strikes)),new(size(strikes)),j(size(strikes),3),g(3),normal(3,3),mat(3,3),step(3),trial(3)
        real(dp) :: lambda,ct,dmax
        logical :: ok,accepted,active(3)
        integer :: i,k
        converged=.false.
        it=0
        p=start
        call residual(table,f,strikes,t,beta,target,w,p,base,cost,ok)
        if (.not.ok) return
        lambda=1.e-4_dp
        do it=1,100
            if (cost<1.e-19_dp) then
                converged=.true.
                exit
            end if
            call derivative(table,f,strikes,t,beta,target,w,p,base,j,ok)
            if (.not.ok) exit
            normal=matmul(transpose(j),j)
            g=matmul(transpose(j),base)
            active=(p<=lb.and.g>0).or.(p>=ub.and.g<0)
            where(active) g=0
            dmax=max(1.e-12_dp,maxval(abs(normal)))
            if (maxval(abs(g))<2.e-9_dp*sqrt(dmax)) then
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
                    call residual(table,f,strikes,t,beta,target,w,trial,new,ct,ok)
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

! Shared-skew SSVI with a tempered power-law and nondecreasing ATM variance.
! Shape constraints follow Gatheral-Jacquier (arXiv:1204.0646), Corollary 4.1.
module qf_ssvi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,iv_result, &
        bsm_implied_vol,black_price,status_name
    implicit none
    private
    integer, parameter, public :: ssvi_insufficient=43,ssvi_limit=44,ssvi_panel_blocked=45
    integer, parameter, public :: max_ssvi_expiries=16,max_ssvi_knots=512
    real(dp), parameter :: eta_max=1.4142_dp,theta_min=1.e-8_dp,iphi=1/sqrt(2*acos(-1._dp))
    type, public :: ssvi_parameters
        real(dp) :: rho=0,eta=0,gamma=0
    end type ssvi_parameters
    type, public :: ssvi_fit_result
        type(ssvi_parameters) :: params
        real(dp), allocatable :: theta(:)
        real(dp) :: rms=0
        integer :: status=qf_invalid
        logical :: converged=.false.
    end type ssvi_fit_result
    type, public :: essvi_fit_result
        type(ssvi_fit_result) :: baseline
        real(dp), allocatable :: theta(:),rho(:)
        real(dp) :: eta=0,gamma=0,rms=0
        integer :: status=qf_invalid
        logical :: converged=.false.,used_shared_skew=.true.
    end type essvi_fit_result
    type, public :: essvi_node
        real(dp) :: theta,rho
        integer :: status
    end type essvi_node
    type, public :: ssvi_price
        real(dp) :: variance,normalized_call,normalized_put
        integer :: status
    end type ssvi_price
    public :: fit_essvi_prices,evaluate_essvi,interpolate_essvi_node,essvi_variance_derivatives
    public :: fit_ssvi_prices,evaluate_ssvi,ssvi_status_name
contains
    pure function fit_ssvi_prices(counts,k,calls,prepaid) result(out)
        ! Grouped by increasing expiry; k=log(K/F), calls=C/(D*F).
        ! Prepaid=D*F by expiry. Each knot has equal currency-error weight.
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: k(:),calls(:),prepaid(:)
        type(ssvi_fit_result) :: out
        real(dp), allocatable :: strikes(:),atm(:),x(:),lb(:),ub(:),weights(:)
        real(dp), parameter :: rhos(3)=[-.65_dp,0._dp,.65_dp], etas(2)=[.25_dp,.8_dp], gammas(3)=[.04_dp,.25_dp,.46_dp]
        type(iv_result) :: iv
        integer :: ne,n,j,l,h,lo,hi,ix,side
        real(dp) :: v,quote,scale,best,cost
        logical :: improved,converged

        n = size(k)
        ne = size(counts)
        if (size(calls) /= n .or. size(prepaid) /= ne) return
        if (ne > max_ssvi_expiries .or. n > max_ssvi_knots) then
            out%status = ssvi_limit
            return
        end if
        if (ne < 2 .or. any(counts < 3) .or. n < ne+3) then
            out%status = ssvi_insufficient
            return
        end if
        if (any(counts > n)) return
        if (sum(counts) /= n) return
        if (.not. all(ieee_is_finite(k)) .or. .not. all(ieee_is_finite(calls))) return
        if (.not. all(ieee_is_finite(prepaid))) return
        if (any(abs(k) > 5) .or. any(prepaid < 1.e-100_dp) .or. any(prepaid > 1.e100_dp)) return
        scale = maxval(prepaid)
        weights = prepaid/scale
        if (minval(weights) < 1.e-8_dp) return
        strikes = exp(k)
        if (any(calls < max(0._dp,1-strikes)-1.e-10_dp) .or. any(calls > 1+1.e-10_dp)) return
        allocate(atm(ne),x(ne+3),lb(ne+3),ub(ne+3))
        lo = 1
        do j = 1,ne
            hi = lo+counts(j)-1
            if (any(k(lo+1:hi)-k(lo:hi-1) < 1.e-8_dp)) return
            if (k(hi)-k(lo) < .02_dp) then
                out%status = ssvi_insufficient
                return
            end if
            ix = lo+minloc(abs(k(lo:hi)),dim=1)-1
            side = merge(qf_call,qf_put,k(ix) >= 0)
            quote = max(0._dp,calls(ix)-max(0._dp,1-strikes(ix)))
            iv = bsm_implied_vol(side,1._dp,strikes(ix),1._dp,0._dp,0._dp,quote)
            if (iv%status /= qf_ok) then
                out%status = ssvi_insufficient
                return
            end if
            v = max(theta_min,min(16._dp,iv%vol**2))
            if (j > 1) v = max(v,atm(j-1))
            atm(j) = v
            lo = hi+1
        end do
        lb = [-.99_dp,0._dp,0._dp,theta_min,spread(0._dp,1,ne-1)]
        ub = [.99_dp,eta_max,.5_dp,spread(16._dp,1,ne)]
        best = huge(0._dp)
        out%status = qf_no_convergence

        ! Try the constant-in-moneyness submodel too, so a genuinely flat
        ! set of smiles needn't identify rho or gamma.
        x = [0._dp,0._dp,0._dp,atm(1),atm(2:)-atm(:ne-1)]
        call optimize(counts,k,strikes,calls,weights,lb,ub,x,cost,improved,converged)
        if (improved) call keep_fit(out,x,scale,cost,n,converged,best)
        if (best <= n*4.e-26_dp) return
        starts: do j = 1,size(rhos)
            do l = 1,size(etas)
                do h = 1,size(gammas)
                    x = [rhos(j),etas(l),gammas(h),atm(1),atm(2:)-atm(:ne-1)]
                    call optimize(counts,k,strikes,calls,weights,lb,ub,x,cost,improved,converged)
                    if (improved .and. cost < best) call keep_fit(out,x,scale,cost,n,converged,best)
                    if (best <= n*4.e-26_dp) exit starts
                end do
            end do
        end do starts
    end function fit_ssvi_prices

    pure function fit_essvi_prices(counts,k,calls,prepaid) result(out)
        ! Same tempered shape and currency weights as the nested SSVI fit.
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: k(:),calls(:),prepaid(:)
        type(essvi_fit_result) :: out
        real(dp), allocatable :: x(:),seed(:),lb(:),ub(:),strike(:),weights(:)
        real(dp) :: best,cost,scale
        integer :: n,ne,i,j
        logical :: improved,converged

        out%baseline = fit_ssvi_prices(counts,k,calls,prepaid)
        out%status = out%baseline%status
        if (out%status /= qf_ok) return
        ne = size(counts)
        n = size(k)
        ! Parameter layout: u(1), eta, gamma, ATM increments, u(2:).
        allocate(x(2*ne+2),seed(2*ne+2),lb(2*ne+2),ub(2*ne+2))
        associate(base => out%baseline)
            seed = [base%params%rho,base%params%eta,base%params%gamma,base%theta(1), &
                base%theta(2:)-base%theta(:ne-1),spread(base%params%rho,1,ne-1)]
            out%theta = base%theta
            out%rho = spread(base%params%rho,1,ne)
            out%eta = base%params%eta
            out%gamma = base%params%gamma
            out%rms = base%rms
            out%converged = base%converged
        end associate
        scale = maxval(prepaid)
        weights = prepaid/scale
        strike = exp(k)
        best = (out%rms/scale)**2*n
        if (best <= n*4.e-26_dp) return
        lb = [-.99_dp,0._dp,0._dp,theta_min,spread(0._dp,1,ne-1),spread(-.99_dp,1,ne-1)]
        ub = [.99_dp,eta_max,.5_dp,spread(16._dp,1,ne),spread(.99_dp,1,ne-1)]
        do i = 0,6
            x = seed
            select case(i)
            case(1,2)
                do j = 1,ne-1
                    x(ne+3+j) = max(-.99_dp,min(.99_dp,seed(1)+(-1._dp)**(i+j)*.4_dp))
                end do
            case(3,4)
                x(ne+4:) = (-1._dp)**i*.45_dp
            case(5,6)
                x(1) = (-1._dp)**i*.6_dp
                x(ne+4:) = -x(1)
                x(2) = max(.25_dp,seed(2))
            end select
            call optimize(counts,k,strike,calls,weights,lb,ub,x,cost,improved,converged)
            if (improved .and. cost < best-max(1.e-28_dp,best*1.e-12_dp)) then
                call keep_essvi(out,x,scale,cost,n,converged)
                best = cost
            end if
            if (best <= n*4.e-26_dp) exit
        end do
    end function fit_essvi_prices

    pure subroutine keep_essvi(out,x,scale,cost,n,converged)
        type(essvi_fit_result), intent(inout) :: out
        real(dp), intent(in) :: x(:),scale,cost
        integer, intent(in) :: n
        logical, intent(in) :: converged
        integer :: ne,j
        real(dp) :: t,shape,previous,skew,u
        ne = size(out%theta)
        t = 0; previous = 0; skew = 0
        do j = 1,ne
            t = t+x(j+3)
            out%theta(j) = t
            shape = (t/(1+t))**(1-x(3))
            u = x(1)
            if (j > 1) u = x(ne+2+j)
            skew = skew+u*(shape-previous)
            out%rho(j) = min(.99_dp,max(-.99_dp,skew/shape))
            previous = shape
        end do
        out%eta = x(2)
        out%gamma = x(3)
        out%rms = scale*sqrt(cost/n)
        out%converged = converged
        out%used_shared_skew = .false.
    end subroutine keep_essvi

    pure subroutine model_extended(counts,k,strikes,calls,weight,x,res,jac)
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: k(:),strikes(:),calls(:),weight(:),x(:)
        real(dp), intent(out) :: res(:),jac(:,:)
        real(dp) :: u(size(counts)),shape(0:size(counts)),dg(0:size(counts)),dt(size(counts)),ds(size(counts))
        real(dp) :: t,eta,gamma,f,skew,skew_g,psi,s,z,h,w,wd,ws,wp,sd,d1,dprice
        integer :: ne,j,i,l,lo,hi

        ne = size(counts)
        eta = x(2)
        gamma = x(3)
        u = [x(1),x(ne+4:)]
        jac = 0
        lo = 1
        shape(0) = 0; dg(0) = 0
        t = 0; skew = 0; skew_g = 0
        do j = 1,ne
            hi = lo+counts(j)-1
            t = t+x(j+3)
            f = t/(1+t)
            shape(j) = f**(1-gamma)
            dg(j) = -shape(j)*log(f)
            dt(j) = (1-gamma)*shape(j)/(t*(1+t))
            skew = skew+u(j)*(shape(j)-shape(j-1))
            skew_g = skew_g+u(j)*(dg(j)-dg(j-1))
            psi = eta*shape(j)
            s = eta*skew
            ! ds/d(ATM increment_l) accumulates from node l through j.
            ds(j) = u(j)*dt(j)
            do l = j-1,1,-1
                ds(l) = ds(l+1)+(u(l)-u(l+1))*dt(l)
            end do

            do i = lo,hi
                z = k(i)
                h = hypot(t+s*z,sqrt(max(0._dp,(psi-s)*(psi+s)))*z)
                w = (t+s*z+h)/2
                sd = sqrt(w)
                d1 = -z/sd+sd/2
                dprice = weight(j)*iphi*exp(-d1*d1/2)/(2*sd)
                wd = .5_dp*(1+(t+s*z)/h)
                ws = .5_dp*z*(1+t/h)
                wp = .5_dp*psi*z*z/h
                res(i) = weight(j)*(black_price(qf_call,1._dp,strikes(i),1._dp,sd)-calls(i))
                jac(i,1) = dprice*ws*eta*shape(1)
                jac(i,2) = dprice*(ws*skew+wp*shape(j))
                jac(i,3) = dprice*eta*(ws*skew_g+wp*dg(j))
                jac(i,4:j+3) = dprice*(wd+ws*eta*ds(:j)+wp*eta*dt(j))
                do l = 2,j
                    jac(i,ne+2+l) = dprice*ws*eta*(shape(l)-shape(l-1))
                end do
            end do
            lo = hi+1
        end do
    end subroutine model_extended

    pure subroutine keep_fit(out,x,scale,cost,n,converged,best)
        type(ssvi_fit_result), intent(inout) :: out
        real(dp), intent(in) :: x(:),scale,cost
        integer, intent(in) :: n
        logical, intent(in) :: converged
        real(dp), intent(out) :: best
        integer :: j
        out%params = ssvi_parameters(x(1),x(2),x(3))
        if (.not. allocated(out%theta)) allocate(out%theta(size(x)-3))
        out%theta(1) = x(4)
        do j = 2,size(out%theta)
            out%theta(j) = out%theta(j-1)+x(j+3)
        end do
        out%rms = scale*sqrt(cost/n)
        out%converged = converged
        out%status = qf_ok
        best = cost
    end subroutine keep_fit

    pure elemental subroutine variance_terms(p,theta,k,w,dtheta,drho,deta,dgamma)
        type(ssvi_parameters), intent(in) :: p
        real(dp), intent(in) :: theta,k
        real(dp), intent(out) :: w,dtheta,drho,deta,dgamma
        real(dp) :: log_ratio,shape,z,h,g,dz

        log_ratio = log((1+theta)/theta)
        shape = exp(p%gamma*log_ratio)/(1+theta)
        z = p%eta*shape*k
        h = hypot(z+p%rho,sqrt(1-p%rho**2))
        g = (1+p%rho*z+h)/2
        w = theta*g
        dz = theta/2*(p%rho+(z+p%rho)/h)
        dtheta = g-dz*z*(p%gamma/theta+(1-p%gamma)/(1+theta))
        drho = theta/2*z*(1+1/h)
        deta = dz*shape*k
        dgamma = dz*z*log_ratio
    end subroutine variance_terms

    pure subroutine model(counts,k,strikes,calls,weight,x,res,jac)
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: k(:),strikes(:),calls(:),weight(:),x(:)
        real(dp), intent(out) :: res(:),jac(:,:)
        type(ssvi_parameters) :: p
        real(dp) :: theta,w,t,r,e,g,d1,sd,dprice
        integer :: j,i,lo,hi
        if (size(x) > size(counts)+3) then
            call model_extended(counts,k,strikes,calls,weight,x,res,jac)
            return
        end if
        p = ssvi_parameters(x(1),x(2),x(3))
        jac = 0
        lo = 1
        theta = 0
        do j = 1,size(counts)
            hi = lo+counts(j)-1
            theta = theta+x(j+3)
            do i = lo,hi
                call variance_terms(p,theta,k(i),w,t,r,e,g)
                sd = sqrt(w)
                d1 = -k(i)/sd+sd/2
                dprice = weight(j)*iphi*exp(-d1*d1/2)/(2*sd)
                res(i) = weight(j)*(black_price(qf_call,1._dp,strikes(i),1._dp,sd)-calls(i))
                jac(i,:3) = dprice*[r,e,g]
                jac(i,4:j+3) = dprice*t
            end do
            lo = hi+1
        end do
    end subroutine model

    pure subroutine optimize(counts,k,strikes,calls,weights,lb,ub,x,cost,improved,converged)
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: k(:),strikes(:),calls(:),weights(:),lb(:),ub(:)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(out) :: cost
        logical, intent(out) :: improved,converged
        real(dp) :: r(size(k)),jac(size(k),size(x)),rr(size(k)),jj(size(k),size(x)),scale(size(x))
        real(dp) :: a(size(x),size(x)),step(size(x)),y(size(x)),grad(size(x)),damping,tried
        logical :: active(size(x))
        integer :: i,it
        improved = .false.
        converged = .false.
        call model(counts,k,strikes,calls,weights,x,r,jac)
        cost = sum(r*r)
        damping = 1.e-3_dp
        do it = 1,180
            scale = max(1.e-10_dp,sqrt(sum(jac*jac,dim=1)))
            grad = matmul(r,jac)/scale
            active = (x <= lb .and. grad > 0) .or. (x >= ub .and. grad < 0)
            where (active) grad = 0
            if (maxval(abs(grad)) <= 2.e-12_dp .or. cost <= 1.e-27_dp) then
                improved = .true.
                converged = .true.
                return
            end if
            do i = 1,size(x)
                jj(:,i) = jac(:,i)/scale(i)
            end do
            a = matmul(transpose(jj),jj)
            do i = 1,size(x)
                if (active(i)) then
                    a(i,:) = 0
                    a(:,i) = 0
                    a(i,i) = 1
                end if
                a(i,i) = a(i,i)+damping
            end do
            call solve_pd(a,-grad,step)
            y = min(ub,max(lb,x+step/scale))
            call model(counts,k,strikes,calls,weights,y,rr,jj)
            tried = sum(rr*rr)
            if (tried < cost) then
                improved = .true.
                x = y
                if (cost-tried <= 2.e-13_dp*cost) then
                    cost = tried
                    converged = .true.
                    return
                end if
                cost = tried
                r = rr
                jac = jj
                damping = max(1.e-12_dp,damping/3)
            else
                damping = damping*8
                if (damping > 1.e12_dp) then
                    converged = maxval(abs(grad)) <= 1.e-9_dp
                    return
                end if
            end if
        end do
    end subroutine optimize

    pure subroutine solve_pd(a,b,x)
        real(dp), intent(in) :: a(:,:),b(:)
        real(dp), intent(out) :: x(:)
        real(dp) :: l(size(b),size(b)),y(size(b)),d
        integer :: i,j,n
        n = size(b)
        l = 0
        x = 0
        do i = 1,n
            do j = 1,i-1
                l(i,j) = (a(i,j)-dot_product(l(i,:j-1),l(j,:j-1)))/l(j,j)
            end do
            d = a(i,i)-sum(l(i,:i-1)**2)
            if (d <= 0) return
            l(i,i) = sqrt(d)
            y(i) = (b(i)-dot_product(l(i,:i-1),y(:i-1)))/l(i,i)
        end do
        do i = n,1,-1
            x(i) = (y(i)-dot_product(l(i+1:,i),x(i+1:)))/l(i,i)
        end do
    end subroutine solve_pd

    pure elemental function evaluate_ssvi(p,theta,k) result(out)
        type(ssvi_parameters), intent(in) :: p
        real(dp), intent(in) :: theta,k
        type(ssvi_price) :: out
        real(dp) :: nan,w,t,r,e,g,u,sd
        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = ssvi_price(nan,nan,nan,qf_invalid)
        if (.not. all(ieee_is_finite([theta,k,p%rho,p%eta,p%gamma]))) return
        if (theta < theta_min .or. theta > 16*max_ssvi_expiries .or. abs(k) > 5) return
        if (abs(p%rho) > .99_dp .or. p%eta < 0 .or. p%eta > eta_max .or. p%gamma < 0 .or. p%gamma > .5_dp) return
        call variance_terms(p,theta,k,w,t,r,e,g)
        u = exp(k)
        sd = sqrt(w)
        out = ssvi_price(w,black_price(qf_call,1._dp,u,1._dp,sd),black_price(qf_put,1._dp,u,1._dp,sd),qf_ok)
    end function evaluate_ssvi

    pure elemental function interpolate_essvi_node(fit,left,weight) result(node)
        ! Linear ATM variance in time; interpolate s=rho*psi in psi.
        ! A linear time interpolation of rho itself needn't preserve order.
        type(essvi_fit_result), intent(in) :: fit
        integer, intent(in) :: left
        real(dp), intent(in) :: weight
        type(essvi_node) :: node
        real(dp) :: nan,t0,t1,r0,r1,t,h,h1,delta_s,alpha

        nan = ieee_value(0._dp,ieee_quiet_nan)
        node = essvi_node(nan,nan,fit%status)
        if (fit%status /= qf_ok) return
        node%status = qf_invalid
        if (.not. allocated(fit%theta) .or. .not. allocated(fit%rho)) return
        if (left < 1 .or. left >= min(size(fit%theta),size(fit%rho))) return
        if (.not. all(ieee_is_finite([weight,fit%eta,fit%gamma]))) return
        if (weight < 0 .or. weight > 1) return
        if (fit%eta < 0 .or. fit%eta > eta_max .or. fit%gamma < 0 .or. fit%gamma > .5_dp) return
        t0 = fit%theta(left)
        t1 = fit%theta(left+1)
        r0 = fit%rho(left)
        r1 = fit%rho(left+1)
        if (.not. all(ieee_is_finite([t0,t1,r0,r1]))) return
        if (t0 < theta_min .or. t1 < t0 .or. t1 > 16*max_ssvi_expiries .or. max(abs(r0),abs(r1)) > .99_dp) return

        ! For positive eta, h1=psi1/psi0-1. Compute without cancellation
        ! when the two fitted ATM variances almost coincide.
        h1 = psi_ratio_minus_one(t0,t1,fit%gamma)
        if (t0 == t1 .and. fit%eta > 0 .and. r0 /= r1) return
        delta_s = (r1-r0)+r1*h1
        if (fit%eta > 0 .and. abs(delta_s) > h1+64*epsilon(h1)*(1+h1)) return
        if (weight == 0) then
            node = essvi_node(t0,r0,qf_ok)
        else if (weight == 1) then
            node = essvi_node(t1,r1,qf_ok)
        else
            t = t0+weight*(t1-t0)
            if (h1 == 0 .or. fit%eta == 0) then
                ! Equal ATM variance implies equal skew when eta>0.
                ! For eta=0 the model is flat regardless of rho.
                node = essvi_node(t,r0,qf_ok)
            else
                h = psi_ratio_minus_one(t0,t,fit%gamma)
                alpha = min(1._dp,max(0._dp,h/h1))
                node = essvi_node(t,min(.99_dp,max(-.99_dp,(r0+alpha*delta_s)/(1+h))),qf_ok)
            end if
        end if
    end function interpolate_essvi_node

    pure elemental subroutine essvi_variance_derivatives(fit,left,weight,k,dt,w,wt,wk,wkk,status)
        ! w and its partial derivatives, with time advancing at fixed log(K/F).
        ! Use the same interval interpolation as interpolate_essvi_node.
        type(essvi_fit_result), intent(in) :: fit
        integer, intent(in) :: left
        real(dp), intent(in) :: weight,k,dt
        real(dp), intent(out) :: w,wt,wk,wkk
        integer, intent(out) :: status
        type(essvi_node) :: node
        real(dp) :: nan,t,t0,t1,a,b,psi,skew,td,pd,sd,h,h1

        nan=ieee_value(0._dp,ieee_quiet_nan)
        w=nan; wt=nan; wk=nan; wkk=nan
        status=qf_invalid
        if (.not. all(ieee_is_finite([k,dt]))) return
        if (abs(k)>5 .or. dt<1.e-10_dp .or. dt>1.e6_dp) return
        node=interpolate_essvi_node(fit,left,weight)
        status=node%status
        if (status/=qf_ok) return
        t=node%theta
        t0=fit%theta(left)
        t1=fit%theta(left+1)
        td=(t1-t0)/dt
        psi=fit%eta*(t/(1+t))**(1-fit%gamma)
        skew=node%rho*psi
        pd=(1-fit%gamma)*psi*td/(t*(1+t))
        sd=0
        if (pd/=0) then
            h1=psi_ratio_minus_one(t0,t1,fit%gamma)
            ! d(skew)/d(psi) is constant over the interval.
            if (h1>0) sd=(fit%rho(left+1)+(fit%rho(left+1)-fit%rho(left))/h1)*pd
        end if
        a=t+skew*k
        b=(psi-skew)*(psi+skew)
        h=hypot(a,sqrt(b)*k)
        w=(a+h)/2
        wk=(skew+(t*skew+psi**2*k)/h)/2
        wkk=(t/h)**2*b/(2*h)
        wt=(td+sd*k+(a*td+t*k*sd+psi*k*k*pd)/h)/2
    end subroutine essvi_variance_derivatives

    pure elemental real(dp) function psi_ratio_minus_one(t0,t,gamma) result(h)
        real(dp), intent(in) :: t0,t,gamma
        real(dp) :: x,y
        x = (t-t0)/(t0*(1+t))
        if (x < 1.e-4_dp) then
            y = x*(1+x*(-.5_dp+x*(1._dp/3+x*(-.25_dp+x/5))))
        else
            y = log(1+x)
        end if
        y = (1-gamma)*y
        if (y < 1.e-4_dp) then
            h = y*(1+y*(.5_dp+y*(1._dp/6+y*(1._dp/24+y/120))))
        else
            h = exp(y)-1
        end if
    end function psi_ratio_minus_one

    pure elemental function evaluate_essvi(fit,expiry_index,k) result(out)
        type(essvi_fit_result), intent(in) :: fit
        integer, intent(in) :: expiry_index
        real(dp), intent(in) :: k
        type(ssvi_price) :: out
        real(dp) :: nan
        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = ssvi_price(nan,nan,nan,fit%status)
        if (fit%status /= qf_ok) return
        out%status = qf_invalid
        if (.not. allocated(fit%theta) .or. .not. allocated(fit%rho)) return
        if (expiry_index < 1 .or. expiry_index > min(size(fit%theta),size(fit%rho))) return
        out = evaluate_ssvi(ssvi_parameters(fit%rho(expiry_index),fit%eta,fit%gamma),fit%theta(expiry_index),k)
    end function evaluate_essvi

    pure function ssvi_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(ssvi_insufficient)
            name = 'insufficient_ssvi_data'
        case(ssvi_limit)
            name = 'ssvi_fit_limit'
        case(ssvi_panel_blocked)
            name = 'ssvi_panel_blocked'
        case default
            name = status_name(status)
        end select
    end function ssvi_status_name
end module qf_ssvi

! Single-expiry raw SVI: price least squares and a bounded strike-shape check.
! The density factor is from Gatheral and Jacquier (arXiv:1204.0646).
module qf_svi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,iv_result,bsm_implied_vol, &
        black_price,status_name
    implicit none
    private
    integer, parameter, public :: svi_insufficient = 36, svi_shape_unverified = 37, svi_outside_grid = 38
    integer, parameter, public :: svi_calendar_crossed = 39, svi_calendar_disjoint = 40
    integer, parameter, public :: svi_calendar_unverified = 41, svi_calendar_unavailable = 42
    real(dp), parameter, public :: svi_calendar_tol = 1.e-10_dp
    integer, parameter, public :: max_svi_knots = 192
    real(dp), parameter :: iphi = 1/sqrt(2*acos(-1._dp))
    real(dp), parameter :: low(5) = [log(1.e-10_dp),log(1.e-9_dp),-2.65_dp,-6._dp,log(1.e-4_dp)]
    real(dp), parameter :: high(5) = [log(16._dp),log(3._dp),2.65_dp,6._dp,log(6._dp)]
    type, public :: svi_parameters
        ! Equivalent to raw a+b*(rho*(k-m)+hypot(k-m,sigma)).
        ! Here theta=a+b*sigma*sqrt(1-rho**2) is the minimum variance.
        real(dp) :: theta=0,b=0,rho=0,m=0,sigma=0
    end type svi_parameters
    type, public :: svi_fit_result
        type(svi_parameters) :: params
        real(dp) :: k_lower=0,k_upper=0,rms=0,density_floor=0
        integer :: status=qf_invalid
        logical :: converged=.false.
    end type svi_fit_result
    type, public :: svi_point
        real(dp) :: variance,normalized_call,normalized_put
        integer :: status
    end type svi_point
    type, public :: svi_calendar_report
        real(dp) :: k_lower,k_upper,witness_k,worst_sampled_gap
        integer :: samples,status
    end type svi_calendar_report
    public :: check_svi_calendar
    public :: fit_svi_prices,evaluate_svi,check_svi_shape,svi_status_name
contains
    pure function fit_svi_prices(k,call_prices) result(out)
        ! k is log(K/F); calls are in units of D*F. Price and normalized
        ! price least squares differ only by a constant within this expiry.
        real(dp), intent(in) :: k(:),call_prices(:)
        type(svi_fit_result) :: out
        type(svi_parameters) :: p
        type(iv_result) :: iv
        real(dp) :: quote,atm,span,theta,x(5),cost,best,floor,w,dw,ddw,strikes(size(k)),r(size(k))
        real(dp), parameter :: rhos(3) = [-.65_dp,0._dp,.65_dp]
        real(dp), parameter :: centers(3) = [.25_dp,.5_dp,.75_dp], widths(3) = [.15_dp,.5_dp,1.2_dp]
        integer :: i,j,h,n,ix,side
        logical :: ok,optimized,converged

        n = size(k)
        if (n /= size(call_prices)) return
        if (n < 5 .or. n > max_svi_knots) then
            out%status = svi_insufficient
            return
        end if
        if (.not. all(ieee_is_finite(k)) .or. .not. all(ieee_is_finite(call_prices))) return
        if (any(abs(k) > 5) .or. any(k(2:)-k(:n-1) < 1.e-8_dp)) return
        span = k(n)-k(1)
        if (span < .02_dp) then
            out%status = svi_insufficient
            return
        end if
        strikes = exp(k)
        if (any(call_prices < max(0._dp,1-strikes)-1.e-10_dp) .or. any(call_prices > 1+1.e-10_dp)) return
        ix = minloc(abs(k),dim=1)
        side = merge(qf_call,qf_put,k(ix) >= 0)
        quote = max(0._dp,call_prices(ix)-max(0._dp,1-strikes(ix)))
        iv = bsm_implied_vol(side,1._dp,strikes(ix),1._dp,0._dp,0._dp,quote)
        out%status = svi_insufficient
        if (iv%status /= qf_ok) return
        atm = iv%vol**2
        if (atm > 16) return
        out%k_lower = k(1)
        out%k_upper = k(n)
        out%status = qf_no_convergence
        best = huge(0._dp)
        ! Exact constant variance is the b=0 limit, not an identifiable
        ! five-parameter fit. Report a canonical representative.
        r = black_price(qf_call,1._dp,strikes,1._dp,sqrt(atm))-call_prices
        if (maxval(abs(r)) < 2.e-13_dp .and. atm >= exp(low(1))) then
            p = svi_parameters(atm,0._dp,0._dp,0._dp,1._dp)
            call check_svi_shape(p,k(1),k(n),floor,ok)
            if (ok) then
                out%params = p
                out%status = qf_ok
                out%converged = .true.
                out%density_floor = floor
                out%rms = sqrt(sum(r*r)/n)
                return
            end if
        end if

        starts: do i = 1,size(centers)
            do j = 1,size(widths)
                do h = 1,size(rhos)
                    p = svi_parameters(0._dp,max(.001_dp,min(.8_dp,atm/span)),rhos(h), &
                        k(1)+centers(i)*span,max(.001_dp,widths(j)*span))
                    call variance_terms(p,k(ix),w,dw,ddw)
                    theta = max(.15_dp*atm,atm-w,exp(low(1)))
                    x = [log(theta),log(p%b),atanh(p%rho),p%m,log(p%sigma)]
                    call optimize(k,strikes,call_prices,x,cost,optimized,converged)
                    if (.not. optimized) cycle
                    if (cost >= best) cycle
                    p = decode(x(1),x(2),x(3),x(4),x(5))
                    call check_svi_shape(p,k(1),k(n),floor,ok)
                    if (.not. ok) then
                        if (out%status /= qf_ok) out%status = svi_shape_unverified
                        cycle
                    end if
                    best = cost
                    out%params = p
                    out%density_floor = floor
                    out%rms = sqrt(best/n)
                    out%status = qf_ok
                    out%converged = converged
                    if (out%rms <= 2.e-13_dp) exit starts
                end do
            end do
        end do starts
    end function fit_svi_prices

    pure elemental function decode(x1,x2,x3,x4,x5) result(p)
        real(dp), intent(in) :: x1,x2,x3,x4,x5
        type(svi_parameters) :: p
        p = svi_parameters(exp(x1),exp(x2),tanh(x3),x4,exp(x5))
    end function decode

    pure elemental subroutine variance_terms(p,k,w,wp,wpp)
        type(svi_parameters), intent(in) :: p
        real(dp), intent(in) :: k
        real(dp), intent(out) :: w,wp,wpp
        real(dp) :: x,h
        x = k-p%m
        h = hypot(x,p%sigma)
        w = p%theta+p%b*(h+p%rho*x-p%sigma*sqrt(1-p%rho**2))
        wp = p%b*(p%rho+x/h)
        wpp = p%b*(p%sigma/h)**2/h
    end subroutine variance_terms

    pure subroutine model(k,strike,target,x,r,jac)
        real(dp), intent(in) :: k(:),strike(:),target(:),x(5)
        real(dp), intent(out) :: r(:),jac(:,:)
        type(svi_parameters) :: p
        real(dp) :: dx,h,q,w,wp,wpp,sd,d1,vega
        integer :: i
        p = decode(x(1),x(2),x(3),x(4),x(5))
        q = sqrt(1-p%rho**2)
        do i = 1,size(k)
            dx = k(i)-p%m
            h = hypot(dx,p%sigma)
            call variance_terms(p,k(i),w,wp,wpp)
            sd = sqrt(w)
            d1 = -k(i)/sd+sd/2
            vega = iphi*exp(-d1*d1/2)/(2*sd)
            r(i) = black_price(qf_call,1._dp,strike(i),1._dp,sd)-target(i)
            jac(i,:) = vega*[p%theta,w-p%theta,p%b*(dx+p%sigma*p%rho/q)*(1-p%rho**2), &
                -wp,p%b*p%sigma*(p%sigma/h-q)]
        end do
    end subroutine model

    pure subroutine optimize(k,strike,target,x,cost,optimized,converged)
        real(dp), intent(in) :: k(:),strike(:),target(:)
        real(dp), intent(inout) :: x(5)
        real(dp), intent(out) :: cost
        logical, intent(out) :: optimized,converged
        real(dp) :: r(size(k)),j(size(k),5),rr(size(k)),jj(size(k),5),scale(5)
        real(dp) :: grad(5),scaled_grad(5),a(5,5),step(5),y(5),try_cost,damping
        integer :: i,t

        x = min(high,max(low,x))
        call model(k,strike,target,x,r,j)
        cost = sum(r*r)
        optimized = .false.
        converged = .false.
        damping = 1.e-3_dp
        do t = 1,220
            scale = max(1.e-10_dp,sqrt(sum(j*j,dim=1)))
            grad = matmul(r,j)/scale
            scaled_grad = grad
            where ((x <= low .and. grad > 0) .or. (x >= high .and. grad < 0)) scaled_grad = 0
            if (maxval(abs(scaled_grad)) <= 2.e-12_dp .or. cost <= 1.e-27_dp) then
                optimized = .true.
                converged = .true.
                return
            end if
            do i = 1,5
                jj(:,i) = j(:,i)/scale(i)
            end do
            a = matmul(transpose(jj),jj)
            do i = 1,5
                if ((x(i) <= low(i) .and. grad(i) > 0) .or. (x(i) >= high(i) .and. grad(i) < 0)) then
                    a(i,:) = 0
                    a(:,i) = 0
                    a(i,i) = 1
                end if
                a(i,i) = a(i,i)+damping
            end do
            call solve_pd(a,-scaled_grad,step)
            y = min(high,max(low,x+step/scale))
            call model(k,strike,target,y,rr,jj)
            try_cost = sum(rr*rr)
            if (try_cost < cost) then
                optimized = .true.
                if (cost-try_cost <= 2.e-13_dp*cost) then
                    x = y
                    cost = try_cost
                    converged = .true.
                    return
                end if
                x = y
                cost = try_cost
                r = rr
                j = jj
                damping = max(1.e-12_dp,damping/3)
            else
                damping = damping*8
                if (damping > 1.e12_dp) then
                    converged = maxval(abs(scaled_grad)) <= 1.e-9_dp
                    return
                end if
            end if
        end do
    end subroutine optimize

    pure subroutine solve_pd(a,b,x)
        real(dp), intent(in) :: a(5,5),b(5)
        real(dp), intent(out) :: x(5)
        real(dp) :: l(5,5),y(5),d
        integer :: i,j
        l = 0
        x = 0
        do i = 1,5
            do j = 1,i-1
                l(i,j) = (a(i,j)-dot_product(l(i,:j-1),l(j,:j-1)))/l(j,j)
            end do
            d = a(i,i)-sum(l(i,:i-1)**2)
            if (d <= 0) return
            l(i,i) = sqrt(d)
            y(i) = (b(i)-dot_product(l(i,:i-1),y(:i-1)))/l(i,i)
        end do
        do i = 5,1,-1
            x(i) = (y(i)-dot_product(l(i+1:,i),x(i+1:)))/l(i,i)
        end do
    end subroutine solve_pd

    pure elemental logical function valid_parameters(p)
        type(svi_parameters), intent(in) :: p
        valid_parameters = .false.
        if (.not. all(ieee_is_finite([p%theta,p%b,p%rho,p%m,p%sigma]))) return
        valid_parameters = p%theta >= .999_dp*exp(low(1)) .and. p%theta <= 16 .and. p%b >= 0 .and. p%b <= 3.000000000000001_dp &
            .and. abs(p%rho) <= .991_dp .and. abs(p%m) <= 6 .and. p%sigma >= .999_dp*exp(low(5)) .and. p%sigma <= 6
    end function valid_parameters

    pure elemental subroutine check_svi_shape(p,k_min,k_max,floor,ok)
        type(svi_parameters), intent(in) :: p
        real(dp), intent(in) :: k_min,k_max
        real(dp), intent(out) :: floor
        logical, intent(out) :: ok
        real(dp) :: k(2),w,wp,wpp,sd,d1,d2,slope(2),k0,secant
        integer :: i,budget
        ok = .false.
        floor = ieee_value(0._dp,ieee_quiet_nan)
        if (.not. valid_parameters(p)) return
        if (.not. all(ieee_is_finite([k_min,k_max]))) return
        if (k_min >= k_max .or. max(abs(k_min),abs(k_max)) > 5) return
        k = [k_min,k_max]
        do i = 1,2
            call variance_terms(p,k(i),w,wp,wpp)
            sd = sqrt(w)
            d1 = -k(i)/sd+sd/2
            d2 = d1-sd
            slope(i) = -.5_dp*erfc(-d2/sqrt(2._dp))+iphi*exp(-d1*d1/2)*wp/(2*sd*exp(k(i)))
        end do
        k0 = exp(k_min)
        secant = (black_price(qf_call,1._dp,k0,1._dp,sd_at(p,k_min))-1)/k0
        if (slope(1) < max(-1._dp,secant)-2.e-12_dp .or. slope(2) > 2.e-12_dp) return
        floor = huge(0._dp)
        budget = 8192
        call certify_interval(p,k_min,k_max,0,budget,floor,ok)
    end subroutine check_svi_shape

    pure elemental function sd_at(p,k) result(sd)
        type(svi_parameters), intent(in) :: p
        real(dp), intent(in) :: k
        real(dp) :: sd,w,wp,wpp
        call variance_terms(p,k,w,wp,wpp)
        sd = sqrt(w)
    end function sd_at

    recursive pure subroutine certify_interval(p,left,right,depth,budget,floor,ok)
        type(svi_parameters), intent(in) :: p
        real(dp), intent(in) :: left,right
        integer, intent(in) :: depth
        integer, intent(inout) :: budget
        real(dp), intent(inout) :: floor
        logical, intent(out) :: ok
        real(dp) :: k,rad,w,wp,wpp,g,u,wmin,maxk,near,far,h,dv,d2,d3,ua,du,dg,lower
        real(dp) :: we(2),ve(2),de(2)
        ok = .false.
        if (budget <= 0) return
        budget = budget-1
        rad = (right-left)/2
        k = left+rad
        call variance_terms(p,k,w,wp,wpp)
        u = 1-k*wp/(2*w)
        g = u*u-(wp/2)**2*(1/w+.25_dp)+wpp/2
        if (g <= 1.e-12_dp) return
        ! Bound |g'| over the whole subinterval. w' is monotone and
        ! |w''| and |w'''| are bounded using the distance from m.
        call variance_terms(p,[left,right],we,ve,de)
        dv = maxval(abs(ve))
        wmin = max(p%theta,w-rad*dv)
        maxk = max(abs(left),abs(right))
        near = max(0._dp,left-p%m,p%m-right)
        far = max(abs(left-p%m),abs(right-p%m))
        h = hypot(near,p%sigma)
        d2 = p%b*(p%sigma/h)**2/h
        d3 = 3*d2*far/h**2
        ua = 1+maxk*dv/(2*wmin)
        du = (dv+maxk*d2)/(2*wmin)+maxk*(dv/wmin)**2/2
        dg = 2*ua*du+dv*d2/2*(1/wmin+.25_dp)+dv*(dv/wmin)**2/4+d3/2
        lower = g-rad*dg
        if (lower > 1.e-12_dp) then
            floor = min(floor,lower)
            ok = .true.
            return
        end if
        if (depth >= 18) return
        call certify_interval(p,left,k,depth+1,budget,floor,ok)
        if (.not. ok) return
        call certify_interval(p,k,right,depth+1,budget,floor,ok)
    end subroutine certify_interval

    pure elemental function evaluate_svi(fit,k) result(point)
        type(svi_fit_result), intent(in) :: fit
        real(dp), intent(in) :: k
        type(svi_point) :: point
        real(dp) :: nan,sd,u,x,tol
        nan = ieee_value(0._dp,ieee_quiet_nan)
        point = svi_point(nan,nan,nan,fit%status)
        if (fit%status /= qf_ok) return
        point%status = qf_invalid
        if (.not. ieee_is_finite(k)) return
        point%status = svi_outside_grid
        tol = 32*epsilon(k)*max(1._dp,abs(fit%k_lower),abs(fit%k_upper))
        if (k < fit%k_lower-tol .or. k > fit%k_upper+tol) return
        x = max(fit%k_lower,min(fit%k_upper,k))
        sd = sd_at(fit%params,x)
        u = exp(x)
        point = svi_point(sd**2,black_price(qf_call,1._dp,u,1._dp,sd), &
            black_price(qf_put,1._dp,u,1._dp,sd),qf_ok)
    end function evaluate_svi

    pure elemental function check_svi_calendar(earlier,later,max_intervals) result(report)
        type(svi_fit_result), intent(in) :: earlier,later
        integer, intent(in), optional :: max_intervals
        type(svi_calendar_report) :: report
        real(dp) :: nan,left,right,wa(2),wb(2),d1(2),d2(2)
        integer :: budget
        logical :: verified

        nan = ieee_value(0._dp,ieee_quiet_nan)
        report = svi_calendar_report(nan,nan,nan,nan,0,svi_calendar_unavailable)
        if (earlier%status /= qf_ok .or. later%status /= qf_ok) return
        if (.not. valid_parameters(earlier%params) .or. .not. valid_parameters(later%params)) return
        if (.not. all(ieee_is_finite([earlier%k_lower,earlier%k_upper,later%k_lower,later%k_upper]))) return
        if (earlier%k_lower > earlier%k_upper .or. later%k_lower > later%k_upper) return
        if (max(abs(earlier%k_lower),abs(earlier%k_upper),abs(later%k_lower),abs(later%k_upper)) > 5) return
        left = max(earlier%k_lower,later%k_lower)
        right = min(earlier%k_upper,later%k_upper)
        if (left > right) then
            report%status = svi_calendar_disjoint
            return
        end if

        report%k_lower = left
        report%k_upper = right
        report%status = svi_calendar_unverified
        call variance_terms(earlier%params,[left,right],wa,d1,d2)
        call variance_terms(later%params,[left,right],wb,d1,d2)
        report%worst_sampled_gap = wb(1)-wa(1)
        report%witness_k = left
        report%samples = 1
        if (right > left) call note_gap(right,wb(2)-wa(2),report)
        if (report%status == svi_calendar_crossed) return
        if (report%worst_sampled_gap < -svi_calendar_tol) then
            report%status = svi_calendar_crossed
            return
        end if
        if (left == right) then
            report%status = qf_ok
            return
        end if
        ! If both curvature profiles match, the difference is affine.
        ! This also covers identical and all constant-variance slices.
        if ((earlier%params%b == 0 .and. later%params%b == 0) .or. &
            (earlier%params%b == later%params%b .and. earlier%params%m == later%params%m .and. &
             earlier%params%sigma == later%params%sigma)) then
            report%status = qf_ok
            return
        end if
        budget = 16384
        if (present(max_intervals)) budget = max(0,min(budget,max_intervals))
        call calendar_interval(earlier%params,later%params,left,right,0,budget,report,verified)
        if (verified) report%status = qf_ok
    end function check_svi_calendar

    pure subroutine note_gap(k,gap,report)
        real(dp), intent(in) :: k,gap
        type(svi_calendar_report), intent(inout) :: report
        report%samples = report%samples+1
        if (gap < report%worst_sampled_gap) then
            report%worst_sampled_gap = gap
            report%witness_k = k
        end if
        if (gap < -svi_calendar_tol) report%status = svi_calendar_crossed
    end subroutine note_gap

    recursive pure subroutine calendar_interval(a,b,left,right,depth,budget,report,verified)
        type(svi_parameters), intent(in) :: a,b
        real(dp), intent(in) :: left,right
        integer, intent(in) :: depth
        integer, intent(inout) :: budget
        type(svi_calendar_report), intent(inout) :: report
        logical, intent(out) :: verified
        real(dp) :: k,r,wa,wb,da,db,dummy,lower,curvature,margin
        logical :: first,second

        verified = .false.
        if (budget <= 0) return
        budget = budget-1
        r = (right-left)/2
        k = left+r
        call variance_terms(a,k,wa,da,dummy)
        call variance_terms(b,k,wb,db,dummy)
        call note_gap(k,wb-wa,report)
        if (report%status == svi_calendar_crossed) return

        ! w''=b*sigma^2/hypot(k-m,sigma)^3 decreases with distance
        ! from m. Bound the negative curvature of later minus earlier.
        curvature = max(0._dp,svi_curvature(a,max(0._dp,left-a%m,a%m-right))- &
            svi_curvature(b,max(abs(left-b%m),abs(right-b%m))))
        margin = 64*epsilon(k)*(1+abs(wb)+abs(wa)+r*(abs(da)+abs(db))+r*r*curvature)
        lower = wb-wa-abs(db-da)*r-.5_dp*curvature*r*r-margin
        if (lower >= -svi_calendar_tol) then
            verified = .true.
            return
        end if
        if (depth >= 24) return
        call calendar_interval(a,b,left,k,depth+1,budget,report,first)
        if (report%status == svi_calendar_crossed) return
        call calendar_interval(a,b,k,right,depth+1,budget,report,second)
        verified = first .and. second
    end subroutine calendar_interval

    pure elemental real(dp) function svi_curvature(p,distance) result(wpp)
        type(svi_parameters), intent(in) :: p
        real(dp), intent(in) :: distance
        real(dp) :: h
        h = hypot(distance,p%sigma)
        wpp = p%b*(p%sigma/h)**2/h
    end function svi_curvature

    pure function svi_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(svi_calendar_crossed)
            name = 'calendar_crossed'
        case(svi_calendar_disjoint)
            name = 'no_overlap'
        case(svi_calendar_unverified)
            name = 'calendar_unverified'
        case(svi_calendar_unavailable)
            name = 'slice_unavailable'
        case(svi_insufficient)
            name = 'insufficient_svi_data'
        case(svi_shape_unverified)
            name = 'svi_shape_unverified'
        case(svi_outside_grid)
            name = 'outside_grid'
        case default
            name = status_name(status)
        end select
    end function svi_status_name
end module qf_svi

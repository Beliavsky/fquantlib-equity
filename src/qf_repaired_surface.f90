! Interpolate a jointly fitted panel in normalized call prices, not IVs.
module qf_repaired_surface
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_dates, only: valid_day
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,iv_result,bsm_implied_vol
    use qf_discount, only: discount_curve,discount_point,curve_valuation_day,discount_at,make_discount_curve,curve_status_name
    use qf_calendar_fit, only: calendar_fit_result,max_joint_knots,max_joint_expiries
    use qf_surface, only: vol_outside_grid
    implicit none
    private
    public :: make_repaired_surface,evaluate_repaired_surface,vol_outside_grid,repaired_interpolation_name
    public :: evaluate_repaired_bounds,evaluate_calendar_repaired_bounds,repaired_bounds_status_name
    integer, parameter, public :: bounds_calendar_inconsistent=48
    integer, parameter, public :: bounds_not_exact_expiry=46,bounds_inconsistent=47
    integer, parameter :: interp_linear=0,interp_quadratic=1,interp_shape_fallback=2
    integer, parameter :: interp_calendar_fallback=3,interp_no_curvature=4
    type, public :: repaired_surface
        private
        type(discount_curve) :: rates,dividends
        real(dp) :: spot = 0
        integer, allocatable :: days(:),first(:)
        real(dp), allocatable :: k(:),c(:),bend(:)
        integer :: interpolation = interp_linear
    end type repaired_surface
    type, public :: repaired_bounds
        real(dp) :: call_lower,call_upper,put_lower,put_upper
        integer :: status
    end type repaired_bounds
    type, public :: repaired_point
        real(dp) :: strike,forward,discount,dividend_factor,normalized_call,call_price,put_price
        type(iv_result) :: iv
        integer :: status
    end type repaired_point
contains
    pure subroutine make_repaired_surface(spot,rates,days,factors,counts,k,fit,surface,status,quadratic)
        ! Use the *same* counts and normalized strikes as in fit_calendar_prices.
        ! factors are the fitted dividend factors Q at those expiry dates.
        real(dp), intent(in) :: spot,factors(:),k(:)
        type(discount_curve), intent(in) :: rates
        integer, intent(in) :: days(:),counts(:)
        type(calendar_fit_result), intent(in) :: fit
        type(repaired_surface), intent(out) :: surface
        integer, intent(out) :: status
        logical, intent(in), optional :: quadratic
        integer :: n,ne,j,lo,hi,asof
        type(discount_point) :: rate

        status = qf_invalid
        if (fit%status /= qf_ok) then
            status = fit%status
            return
        end if
        if (.not. allocated(fit%price)) return
        n = size(k)
        ne = size(days)
        if (ne < 2 .or. ne > max_joint_expiries .or. n > max_joint_knots) return
        if (ne /= size(counts) .or. n /= size(fit%price)) return
        if (any(counts < 2) .or. any(counts > n)) return
        if (sum(counts) /= n) return
        if (.not. ieee_is_finite(spot)) return
        if (spot < 1.e-100_dp .or. spot > 1.e100_dp) return
        if (.not. all(ieee_is_finite(k)) .or. .not. all(ieee_is_finite(fit%price))) return
        if (any(k < 1.e-8_dp) .or. any(k > 1.e6_dp) .or. any(abs(fit%price) > 2._dp)) return
        asof = curve_valuation_day(rates)
        if (any(days <= asof)) return
        lo = 1
        do j = 1,ne
            hi = lo+counts(j)-1
            if (any(k(lo+1:hi) <= k(lo:hi-1))) return
            rate = discount_at(rates,days(j))
            if (rate%status /= qf_ok) then
                status = rate%status
                return
            end if
            lo = hi+1
        end do
        call make_discount_curve(asof,days,factors,surface%dividends,status)
        if (status /= qf_ok) return
        surface%rates = rates
        surface%spot = spot
        surface%k = k
        surface%c = fit%price
        surface%days = days
        allocate(surface%first(ne+1))
        surface%first(1) = 1
        do j = 1,ne
            surface%first(j+1) = surface%first(j)+counts(j)
        end do
        if (present(quadratic)) then
            if (quadratic) call add_quadratic(surface)
        end if
    end subroutine make_repaired_surface

    pure function repaired_interpolation_name(surface) result(name)
        type(repaired_surface), intent(in) :: surface
        character(:), allocatable :: name
        select case(surface%interpolation)
        case(interp_quadratic)
            name = 'quadratic'
        case(interp_shape_fallback)
            name = 'linear_shape_fallback'
        case(interp_calendar_fallback)
            name = 'linear_calendar_fallback'
        case(interp_no_curvature)
            name = 'linear_no_curvature'
        case default
            name = 'linear'
        end select
    end function repaired_interpolation_name

    pure subroutine add_quadratic(surface)
        type(repaired_surface), intent(inout) :: surface
        real(dp), allocatable :: h(:),s(:),delta(:)
        real(dp) :: anchor,left_limit,right_limit
        real(dp), parameter :: slope_tol = 1.e-9_dp,price_tol = 2.e-11_dp
        integer :: j,l,a,b,i,n
        surface%interpolation = interp_shape_fallback
        allocate(surface%bend(size(surface%k)))
        surface%bend = 0
        do j = 1,size(surface%days)
            a = surface%first(j)
            b = surface%first(j+1)-1
            n = b-a
            if (any(surface%c(a:b) < max(0._dp,1-surface%k(a:b))-price_tol) .or. &
                any(surface%c(a:b) > 1+price_tol)) return
            h = surface%k(a+1:b)-surface%k(a:b-1)
            if (any(h < 1.e-8_dp*max(1._dp,surface%k(a+1:b)))) return
            s = (surface%c(a+1:b)-surface%c(a:b-1))/h
            if (any(s < -1-slope_tol) .or. any(s > slope_tol)) return
            if (any(s(2:)-s(:n-1) < -slope_tol)) return
            anchor = (surface%c(a)-1)/surface%k(a)
            if (s(1) < anchor-slope_tol) return
            if (n < 2) cycle
            allocate(delta(n))
            do i = 1,n
                ! Neighbor intervals share the gap between their secant
                ! slopes in proportion to their widths. Each endpoint
                ! slope of a quadratic moves by delta from its secant.
                left_limit = s(i)-anchor
                right_limit = -s(i)
                if (i > 1) left_limit = (s(i)-s(i-1))*(h(i)/(h(i-1)+h(i)))
                if (i < n) right_limit = (s(i+1)-s(i))*(h(i)/(h(i)+h(i+1)))
                delta(i) = max(0._dp,min(s(i)+1,-s(i),left_limit,right_limit))
            end do
            if (s(1)-delta(1) < anchor-slope_tol) return
            if (any(s(:n-1)+delta(:n-1) > s(2:)-delta(2:)+slope_tol)) return
            surface%bend(a:b-1) = h*delta
            deallocate(delta)
        end do

        if (maxval(surface%bend) <= epsilon(1._dp)) then
            surface%interpolation = interp_no_curvature
            return
        end if
        surface%interpolation = interp_quadratic
        do j = 1,size(surface%days)-1
            do l = j+1,size(surface%days)
                if (.not. quadratic_pair_ordered(surface,j,l)) then
                    ! Revert the whole panel. Mixing interpolants after the
                    ! check would invalidate the cross-expiry comparisons.
                    surface%interpolation = interp_calendar_fallback
                    return
                end if
            end do
        end do
    end subroutine add_quadratic

    pure function quadratic_pair_ordered(surface,j,l) result(ok)
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: j,l
        logical :: ok
        real(dp), parameter :: tol = 2.e-11_dp
        real(dp) :: left,right,r,g0,g1,gm,aa,bb,t
        integer :: a,b,c,d,i,h
        a = surface%first(j)
        b = surface%first(j+1)-1
        c = surface%first(l)
        d = surface%first(l+1)-1
        left = max(surface%k(a),surface%k(c))
        right = min(surface%k(b),surface%k(d))
        ok = .true.
        if (left > right) return
        ok = .false.
        g0 = calendar_gap(surface,left,j,l)
        if (g0 < -tol) return
        i = a+count(surface%k(a:b) <= left)
        h = c+count(surface%k(c:d) <= left)
        do while (left < right)
            r = right
            if (i <= b) r = min(r,surface%k(i))
            if (h <= d) r = min(r,surface%k(h))
            g1 = calendar_gap(surface,r,j,l)
            if (g1 < -tol) return
            gm = calendar_gap(surface,left+(r-left)/2,j,l)
            if (gm < -tol) return
            ! On each subinterval of the union grid, the difference is
            ! g0+bb*t+aa*t**2. Check its interior minimum analytically.
            aa = 2*((g0-gm)+(g1-gm))
            bb = g1-g0-aa
            if (aa > 0 .and. bb < 0 .and. bb > -2*aa) then
                t = -bb/(2*aa)
                if (g0+.5_dp*bb*t < -tol) return
            end if
            left = r
            g0 = g1
            if (i <= b) then
                if (surface%k(i) == r) i = i+1
            end if
            if (h <= d) then
                if (surface%k(h) == r) h = h+1
            end if
        end do
        ok = .true.
    end function quadratic_pair_ordered

    pure elemental real(dp) function calendar_gap(surface,k,j,l) result(gap)
        type(repaired_surface), intent(in) :: surface
        real(dp), intent(in) :: k
        integer, intent(in) :: j,l
        real(dp) :: early,late
        logical :: inside
        call interpolate_slice(surface,j,k,early,inside)
        call interpolate_slice(surface,l,k,late,inside)
        gap = late-early
    end function calendar_gap

    pure elemental function evaluate_repaired_surface(surface,day,log_moneyness) result(point)
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: day
        real(dp), intent(in) :: log_moneyness
        type(repaired_point) :: point
        type(discount_point) :: r,q
        integer :: j,ne,side
        real(dp) :: nan,k,c0,c1,w,pv,normalized_put,quote
        logical :: inside

        nan = ieee_value(0._dp,ieee_quiet_nan)
        point = repaired_point(nan,nan,nan,nan,nan,nan,nan,iv_result(nan,nan,nan,qf_invalid),qf_invalid)
        if (.not. allocated(surface%days) .or. .not. valid_day(day)) return
        if (.not. ieee_is_finite(log_moneyness)) return
        ne = size(surface%days)
        point%status = vol_outside_grid
        if (day < surface%days(1) .or. day > surface%days(ne)) return
        ! Keep exp in range even on arbitrary finite input.
        if (log_moneyness < log(1.e-9_dp) .or. log_moneyness > log(1.e7_dp)) return
        k = exp(log_moneyness)
        j = count(surface%days <= day)
        call interpolate_slice(surface,j,k,c0,inside)
        if (.not. inside) return
        if (day /= surface%days(j)) then
            call interpolate_slice(surface,j+1,k,c1,inside)
            if (.not. inside) return
            ! Actual/365 Fixed is affine in calendar-day count.
            w = real(day-surface%days(j),dp)/real(surface%days(j+1)-surface%days(j),dp)
            c0 = (1-w)*c0+w*c1
        end if
        r = discount_at(surface%rates,day)
        q = discount_at(surface%dividends,day)
        point%status = r%status
        if (r%status /= qf_ok) return
        point%status = q%status
        if (q%status /= qf_ok) return

        pv = surface%spot*q%discount
        point%forward = pv/r%discount
        point%strike = point%forward*k
        point%discount = r%discount
        point%dividend_factor = q%discount
        point%normalized_call = c0
        normalized_put = c0-(1-k)
        ! Ignore roundoff-sized negatives in cash prices; retain the fitted
        ! normalized interpolant itself. Invert the OTM leg in normalized units
        ! (forward = discount = 1), avoiding extreme currency scales.
        point%call_price = pv*max(0._dp,c0)
        point%put_price = pv*max(0._dp,normalized_put)
        side = merge(qf_call,qf_put,k >= 1)
        quote = max(0._dp,merge(c0,normalized_put,side == qf_call))
        point%iv = bsm_implied_vol(side,1._dp,k,r%years,0._dp,0._dp,quote)
    end function evaluate_repaired_surface

    pure elemental function evaluate_repaired_bounds(surface,day,log_moneyness) result(bounds)
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: day
        real(dp), intent(in) :: log_moneyness
        type(repaired_bounds) :: bounds
        bounds = evaluate_bounds(surface,day,log_moneyness,.false.)
    end function evaluate_repaired_bounds

    pure elemental function evaluate_calendar_repaired_bounds(surface,day,log_moneyness) result(bounds)
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: day
        real(dp), intent(in) :: log_moneyness
        type(repaired_bounds) :: bounds
        bounds = evaluate_bounds(surface,day,log_moneyness,.true.)
    end function evaluate_calendar_repaired_bounds

    pure elemental function evaluate_bounds(surface,day,log_moneyness,calendar) result(bounds)
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: day
        real(dp), intent(in) :: log_moneyness
        logical, intent(in) :: calendar
        type(repaired_bounds) :: bounds
        type(discount_point) :: d,q
        real(dp) :: nan,x,lo,hi,pv
        integer :: j,ne
        nan = ieee_value(0._dp,ieee_quiet_nan)
        bounds = repaired_bounds(nan,nan,nan,nan,qf_invalid)
        if (.not. allocated(surface%days) .or. .not. valid_day(day)) return
        if (.not. ieee_is_finite(log_moneyness)) return
        ne = size(surface%days)
        bounds%status = vol_outside_grid
        if (day < surface%days(1) .or. day > surface%days(ne)) return
        j = count(surface%days <= day)
        if (day /= surface%days(j)) then
            bounds%status = bounds_not_exact_expiry
            return
        end if
        if (log_moneyness < log(1.e-9_dp) .or. log_moneyness > log(1.e7_dp)) return
        x = exp(log_moneyness)
        call slice_price_bounds(surface,j,x,lo,hi,bounds%status)
        if (bounds%status /= qf_ok) return
        if (calendar) then
            call calendar_lower_bound(surface,j,x,lo,hi,bounds%status)
            if (bounds%status /= qf_ok) return
        end if
        d = discount_at(surface%rates,day)
        bounds%status = d%status
        if (d%status /= qf_ok) return
        q = discount_at(surface%dividends,day)
        bounds%status = q%status
        if (q%status /= qf_ok) return
        pv = surface%spot*q%discount
        bounds%call_lower = pv*max(0._dp,lo)
        bounds%call_upper = pv*max(0._dp,hi)
        bounds%put_lower = pv*max(0._dp,lo-(1-x))
        bounds%put_upper = pv*max(0._dp,hi-(1-x))
    end function evaluate_bounds

    pure subroutine calendar_lower_bound(surface,target,x,lower,upper,status)
        ! Each inserted node can only move down from its chord. Its effect
        ! elsewhere is the node reduction times a nonnegative linear hat.
        ! A calendar inequality caps the later reduction, and allowing a
        ! larger earlier reduction can only loosen that cap. Thus processing
        ! maturities in order gives simultaneous componentwise maxima.
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: target
        real(dp), intent(in) :: x,upper
        real(dp), intent(inout) :: lower
        integer, intent(out) :: status
        real(dp), parameter :: tol = 2.e-11_dp
        real(dp) :: reduction(max_joint_expiries),left_k(max_joint_expiries),right_k(max_joint_expiries)
        real(dp) :: strike,lo,hi,left,right,early,late,gap,room,w
        integer :: j,l,a,b,c,d,i,h,n,code
        logical :: add_query,inside

        status = bounds_inconsistent
        reduction = 0
        left_k = x
        right_k = x
        do j = 1,size(surface%days)
            a = surface%first(j)
            b = surface%first(j+1)-1
            strike = x
            call slice_price_bounds(surface,j,strike,lo,hi,code)
            if (code == vol_outside_grid) cycle
            if (code /= qf_ok) return
            if (hi <= lo) cycle
            n = a+count(surface%k(a:b) <= x)-1
            if (n < a .or. n >= b) return
            left_k(j) = surface%k(n)
            right_k(j) = surface%k(n+1)
            reduction(j) = hi-lo
        end do

        status = bounds_calendar_inconsistent
        do j = 2,size(surface%days)
            c = surface%first(j)
            d = surface%first(j+1)-1
            do l = 1,j-1
                a = surface%first(l)
                b = surface%first(l+1)-1
                left = max(surface%k(a),surface%k(c))
                right = min(surface%k(b),surface%k(d))
                if (left > right) cycle
                i = a+count(surface%k(a:b) < left)
                h = c+count(surface%k(c:d) < left)
                add_query = x >= left .and. x <= right
                do
                    strike = huge(0._dp)
                    if (i <= b) strike = surface%k(i)
                    if (h <= d) strike = min(strike,surface%k(h))
                    if (add_query) strike = min(strike,x)
                    if (strike > right) exit
                    call interpolate_slice(surface,l,strike,early,inside,chord_only=.true.)
                    if (.not. inside) return
                    call interpolate_slice(surface,j,strike,late,inside,chord_only=.true.)
                    if (.not. inside) return
                    gap = late-early
                    if (gap < -tol) return
                    w = hat(strike,left_k(j),x,right_k(j))
                    room = max(0._dp,gap)+hat(strike,left_k(l),x,right_k(l))*reduction(l)
                    ! Compare before dividing. Very small weights can only
                    ! tighten the range if the available slack is also tiny.
                    if (reduction(j)*w > room) reduction(j) = room/w
                    if (strike == x) add_query = .false.
                    if (i <= b) then
                        if (strike == surface%k(i)) i = i+1
                    end if
                    if (h <= d) then
                        if (strike == surface%k(h)) h = h+1
                    end if
                end do
            end do
        end do
        lower = max(lower,upper-reduction(target))
        status = qf_ok
    end subroutine calendar_lower_bound

    pure elemental real(dp) function hat(k,left,x,right) result(w)
        real(dp), intent(in) :: k,left,x,right
        w = 0
        if (k <= left .or. k >= right) return
        if (k <= x) then
            w = (k-left)/(x-left)
        else
            w = (right-k)/(right-x)
        end if
    end function hat

    pure elemental subroutine slice_price_bounds(surface,j,x,lower,upper,status)
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: j
        real(dp), intent(inout) :: x
        real(dp), intent(out) :: lower,upper
        integer, intent(out) :: status
        real(dp), parameter :: price_tol = 2.e-11_dp,slope_tol = 1.e-8_dp
        real(dp) :: slopes(max_joint_knots),h(max_joint_knots),anchor,left_s,right_s,w
        integer :: a,b,n,i,local
        a = surface%first(j)
        b = surface%first(j+1)-1
        n = b-a
        lower = 0
        upper = 0
        status = vol_outside_grid
        if (x < surface%k(a)*(1-32*epsilon(x)) .or. x > surface%k(b)*(1+32*epsilon(x))) return
        x = max(surface%k(a),min(surface%k(b),x))
        status = bounds_inconsistent
        h(:n) = surface%k(a+1:b)-surface%k(a:b-1)
        if (any(h(:n) < 1.e-8_dp*max(1._dp,surface%k(a+1:b)))) return
        slopes(:n) = (surface%c(a+1:b)-surface%c(a:b-1))/h(:n)
        if (any(slopes(:n) < -1-slope_tol) .or. any(slopes(:n) > slope_tol)) return
        if (any(slopes(2:n)-slopes(:n-1) < -slope_tol)) return
        if (any(surface%c(a:b) < max(0._dp,1-surface%k(a:b))-price_tol) .or. &
            any(surface%c(a:b) > 1+price_tol)) return
        anchor = (surface%c(a)-1)/surface%k(a)
        if (slopes(1) < anchor-slope_tol) return
        i = a+count(surface%k(a:b) <= x)-1
        if (i < b) then
            if (abs(x-surface%k(i+1)) <= 32*epsilon(x)*surface%k(i+1)) i = i+1
        end if
        if (abs(x-surface%k(i)) <= 32*epsilon(x)*surface%k(i)) then
            x = surface%k(i)
            lower = surface%c(i)
            upper = lower
            status = qf_ok
            return
        end if
        local = i-a+1
        w = (x-surface%k(i))/h(local)
        upper = (1-w)*surface%c(i)+w*surface%c(i+1)
        left_s = max(-1._dp,anchor)
        if (local > 1) left_s = max(-1._dp,slopes(local-1))
        right_s = 0
        if (local < n) right_s = min(0._dp,slopes(local+1))
        lower = max(0._dp,1-x,surface%c(i)+(x-surface%k(i))*left_s, &
            surface%c(i+1)-(surface%k(i+1)-x)*right_s)
        if (lower-upper > price_tol) return
        lower = min(lower,upper)
        status = qf_ok
    end subroutine slice_price_bounds

    pure function repaired_bounds_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(bounds_not_exact_expiry)
            name = 'not_exact_expiry'
        case(bounds_inconsistent)
            name = 'inconsistent_fixed_knots'
        case(bounds_calendar_inconsistent)
            name = 'calendar_inconsistent_fixed_knots'
        case(vol_outside_grid)
            name = 'outside_grid'
        case default
            name = curve_status_name(status)
        end select
    end function repaired_bounds_status_name

    pure elemental subroutine interpolate_slice(surface,j,k,c,inside,chord_only)
        type(repaired_surface), intent(in) :: surface
        integer, intent(in) :: j
        real(dp), intent(in) :: k
        real(dp), intent(out) :: c
        logical, intent(out) :: inside
        logical, intent(in), optional :: chord_only
        real(dp) :: x,w,left,right
        integer :: a,b,i
        a = surface%first(j)
        b = surface%first(j+1)-1
        left = surface%k(a)
        right = surface%k(b)
        ! Permit only log/exp and fitted-forward roundoff at the endpoints.
        inside = k >= left*(1-32*epsilon(k)) .and. k <= right*(1+32*epsilon(k))
        c = 0
        if (.not. inside) return
        x = max(left,min(right,k))
        if (x == right) then
            c = surface%c(b)
            return
        end if
        i = a+count(surface%k(a:b) <= x)-1
        w = (x-surface%k(i))/(surface%k(i+1)-surface%k(i))
        c = (1-w)*surface%c(i)+w*surface%c(i+1)
        if (present(chord_only)) then
            if (chord_only) return
        end if
        if (surface%interpolation == interp_quadratic) c = c-surface%bend(i)*w*(1-w)
    end subroutine interpolate_slice
end module qf_repaired_surface

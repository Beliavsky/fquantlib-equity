module qf_surface
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put, black_price, bsm_implied_vol, iv_result
    implicit none
    private
    integer, parameter, public :: axis_strike = 1, axis_log_moneyness = 2
    integer, parameter, public :: vol_outside_grid = 8, vol_bad_quotes = 9, vol_not_applicable = 10
    type, public :: smile_slice
        private
        real(dp) :: time = 0
        integer :: axis = 0
        real(dp), allocatable :: x(:), w(:)
    end type smile_slice
    type, public :: variance_surface
        private
        type(smile_slice), allocatable :: slices(:)
    end type variance_surface
    type, public :: vol_point
        real(dp) :: variance, volatility
        integer :: status
    end type vol_point
    type, public :: butterfly_report
        integer :: status = qf_invalid
        integer :: tested_spreads = 0, tested_butterflies = 0
        integer :: spread_violations = 0, butterfly_violations = 0
    end type butterfly_report
    type, public :: calendar_report
        integer :: status = qf_invalid
        integer :: tested_pairs = 0, uncovered_pairs = 0, test_points = 0, violations = 0
    end type calendar_report
    public :: make_smile, calibrate_smile_bsm, evaluate_smile, make_surface, evaluate_surface, &
        evaluate_surface_for_strike, check_smile_butterfly, check_surface_calendar, vol_status_name
contains
    pure elemental function valid_x(x, axis) result(ok)
        real(dp), intent(in) :: x
        integer, intent(in) :: axis
        logical :: ok
        ok = .false.
        if (.not. ieee_is_finite(x)) return
        select case(axis)
        case(axis_strike)
            ok = x >= 1.0e-100_dp .and. x <= 1.0e100_dp
        case(axis_log_moneyness)
            ok = abs(x) <= 30
        end select
    end function valid_x

    pure elemental function valid_time(t) result(ok)
        real(dp), intent(in) :: t
        logical :: ok
        ok = .false.
        if (.not. ieee_is_finite(t)) return
        ok = t >= 1.0e-16_dp .and. t <= 1.0e6_dp
    end function valid_time

    pure elemental function nan() result(v)
        real(dp) :: v
        v = ieee_value(0._dp,ieee_quiet_nan)
    end function nan

    pure subroutine make_smile(time,x,vol,axis,smile,status)
        real(dp), intent(in) :: time,x(:),vol(:)
        integer, intent(in) :: axis
        type(smile_slice), intent(out) :: smile
        integer, intent(out) :: status
        integer :: n

        status = qf_invalid
        n = size(x)
        if (n < 2 .or. size(vol) /= n) return
        if (.not. valid_time(time) .or. .not. all(valid_x(x,axis))) return
        if (any(x(2:n) <= x(1:n-1))) return
        if (.not. all(ieee_is_finite(vol))) return
        if (any(vol < 0) .or. any(vol > 32/sqrt(time))) return
        smile%time = time
        smile%axis = axis
        smile%x = x
        smile%w = min(1024._dp,(sqrt(time)*vol)**2)
        status = qf_ok
    end subroutine make_smile

    ! Calibrate each quote independently. Do not silently drop unreliable data.
    pure subroutine calibrate_smile_bsm(spot,time,rate,yield,side,strike,quote,axis,smile,row_status,status,quote_tol)
        real(dp), intent(in) :: spot,time,rate,yield,strike(:),quote(:)
        integer, intent(in) :: side(:),axis
        type(smile_slice), intent(out) :: smile
        integer, intent(out) :: row_status(:),status
        real(dp), intent(in), optional :: quote_tol
        type(iv_result), allocatable :: solved(:)
        real(dp), allocatable :: x(:), vol(:)
        real(dp) :: f
        integer :: n

        row_status = qf_invalid
        status = qf_invalid
        n = size(strike)
        if (n < 2 .or. size(side) /= n .or. size(quote) /= n .or. size(row_status) /= n) return
        if (.not. valid_time(time)) return
        if (axis /= axis_strike .and. axis /= axis_log_moneyness) return
        if (.not. all(valid_x(strike,axis_strike))) return
        if (any(strike(2:n) <= strike(1:n-1))) return
        if (present(quote_tol)) then
            solved = bsm_implied_vol(side,spot,strike,time,rate,yield,quote,quote_tol)
        else
            solved = bsm_implied_vol(side,spot,strike,time,rate,yield,quote)
        end if
        row_status = solved%status
        if (any(row_status /= qf_ok)) then
            status = vol_bad_quotes
            return
        end if
        x = strike
        if (axis == axis_log_moneyness) then
            f = spot*exp((rate-yield)*time)
            x = log(strike/f)
        end if
        vol = solved%vol
        call make_smile(time,x,vol,axis,smile,status)
    end subroutine calibrate_smile_bsm

    pure function lower_index(nodes,x) result(j)
        real(dp), intent(in) :: nodes(:),x
        integer :: j, lo, hi, mid
        lo = 1
        hi = size(nodes)
        do while (hi-lo > 1)
            mid = lo+(hi-lo)/2
            if (nodes(mid) <= x) then
                lo = mid
            else
                hi = mid
            end if
        end do
        j = lo
    end function lower_index

    pure elemental function slice_w(smile,x) result(w)
        type(smile_slice), intent(in) :: smile
        real(dp), intent(in) :: x
        real(dp) :: w,u
        integer :: j,n
        n = size(smile%x)
        if (x <= smile%x(1)) then
            w = smile%w(1)
        else if (x >= smile%x(n)) then
            w = smile%w(n)
        else
            j = lower_index(smile%x,x)
            u = (x-smile%x(j))/(smile%x(j+1)-smile%x(j))
            w = (1-u)*smile%w(j)+u*smile%w(j+1)
        end if
    end function slice_w

    pure elemental function evaluate_smile(smile,x,flat_wings) result(point)
        type(smile_slice), intent(in) :: smile
        real(dp), intent(in) :: x
        logical, intent(in), optional :: flat_wings
        type(vol_point) :: point
        logical :: flat
        point = vol_point(nan(),nan(),qf_invalid)
        if (.not. allocated(smile%x)) return
        if (.not. valid_x(x,smile%axis)) return
        flat = .false.
        if (present(flat_wings)) flat = flat_wings
        if (.not. flat) then
            if (x < smile%x(1) .or. x > smile%x(size(smile%x))) then
                point%status = vol_outside_grid
                return
            end if
        end if
        point%variance = slice_w(smile,x)
        point%volatility = sqrt(point%variance/smile%time)
        point%status = qf_ok
    end function evaluate_smile

    pure subroutine make_surface(slices,surface,status)
        type(smile_slice), intent(in) :: slices(:)
        type(variance_surface), intent(out) :: surface
        integer, intent(out) :: status
        integer :: j
        status = qf_invalid
        if (size(slices) < 1) return
        do j = 1,size(slices)
            if (.not. allocated(slices(j)%x)) return
            if (slices(j)%axis /= slices(1)%axis) return
        end do
        if (any(slices(2:)%time <= slices(:size(slices)-1)%time)) return
        surface%slices = slices
        status = qf_ok
    end subroutine make_surface

    pure elemental function evaluate_surface(surface,t,x,flat_wings,flat_long_vol) result(point)
        type(variance_surface), intent(in) :: surface
        real(dp), intent(in) :: t,x
        logical, intent(in), optional :: flat_wings,flat_long_vol
        type(vol_point) :: point,a,b
        integer :: lo,hi,mid,n
        real(dp) :: f,scale
        logical :: long
        point = vol_point(nan(),nan(),qf_invalid)
        if (.not. allocated(surface%slices)) return
        if (.not. ieee_is_finite(t)) return
        if (t < 0 .or. t > 1.0e6_dp) return
        if (.not. valid_x(x,surface%slices(1)%axis)) return
        n = size(surface%slices)
        long = .false.
        if (present(flat_long_vol)) long = flat_long_vol
        if (t > surface%slices(n)%time .and. .not. long) then
            point%status = vol_outside_grid
        else if (t <= surface%slices(1)%time) then
            point = evaluate_smile(surface%slices(1),x,flat_wings)
            if (point%status == qf_ok) point%variance = point%variance*(t/surface%slices(1)%time)
        else if (t >= surface%slices(n)%time) then
            point = evaluate_smile(surface%slices(n),x,flat_wings)
            scale = t/surface%slices(n)%time
            if (point%status == qf_ok) point%variance = point%variance*scale
        else
            lo = 1
            hi = n
            do while (hi-lo > 1)
                mid = lo+(hi-lo)/2
                if (surface%slices(mid)%time <= t) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            a = evaluate_smile(surface%slices(lo),x,flat_wings)
            point = a
            if (t == surface%slices(lo)%time .or. a%status /= qf_ok) return
            b = evaluate_smile(surface%slices(hi),x,flat_wings)
            if (b%status /= qf_ok) then
                point = b
                return
            end if
            f = (t-surface%slices(lo)%time)/(surface%slices(hi)%time-surface%slices(lo)%time)
            point%variance = (1-f)*a%variance+f*b%variance
            point%volatility = sqrt(point%variance/t)
        end if
    end function evaluate_surface

    pure elemental function evaluate_surface_for_strike(surface,t,strike,forward,flat_wings,flat_long_vol) result(point)
        type(variance_surface), intent(in) :: surface
        real(dp), intent(in) :: t,strike
        real(dp), intent(in), optional :: forward
        logical, intent(in), optional :: flat_wings,flat_long_vol
        type(vol_point) :: point
        real(dp) :: x
        point = vol_point(nan(),nan(),qf_invalid)
        if (.not. allocated(surface%slices)) return
        if (.not. valid_x(strike,axis_strike)) return
        x = strike
        if (surface%slices(1)%axis == axis_log_moneyness) then
            if (.not. present(forward)) return
            if (.not. valid_x(forward,axis_strike)) return
            x = log(strike/forward)
        end if
        point = evaluate_surface(surface,t,x,flat_wings,flat_long_vol)
    end function evaluate_surface_for_strike

    ! Check normalized call spreads and butterflies on the smile's sampled grid.
    ! In strike coordinates, forward is required; log-moneyness is already normalized.
    pure elemental function check_smile_butterfly(smile,forward,subdivisions,tolerance) result(report)
        type(smile_slice), intent(in) :: smile
        real(dp), intent(in), optional :: forward,tolerance
        integer, intent(in), optional :: subdivisions
        type(butterfly_report) :: report
        real(dp) :: f,tol,x,x0,x1,k,kprev,tm,tmprev,intrinsic_slope,slope,prev_slope
        integer :: j,i,nsub,n
        logical :: have_prev
        report = butterfly_report()
        if (.not. allocated(smile%x)) return
        f = 1
        if (smile%axis == axis_strike) then
            if (.not. present(forward)) return
            f = forward
            if (.not. valid_x(f,axis_strike)) return
            if (.not. all(valid_x(smile%x/f,axis_strike))) return
        end if
        nsub = 8
        if (present(subdivisions)) nsub = subdivisions
        if (nsub < 1 .or. nsub > 1000) return
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol)) return
        if (tol < 0 .or. tol > 1) return
        n = size(smile%x)
        x = smile%x(1)
        kprev = normalized_strike(x,smile%axis,f)
        tmprev = time_value(kprev,smile%w(1))
        prev_slope = 0
        have_prev = .false.
        do j = 1,n-1
            x0 = smile%x(j)
            x1 = smile%x(j+1)
            do i = 1,nsub
                ! Include knot exactly, even if forming x0+(x1-x0) would round differently.
                x = x1
                if (i < nsub) x = x0 + (x1-x0)*(real(i,dp)/nsub)
                k = normalized_strike(x,smile%axis,f)
                if (k <= kprev) return   ! rounded away the strike step
                tm = time_value(k,slice_w(smile,x))
                if (k <= 1) then
                    intrinsic_slope = -1
                else if (kprev >= 1) then
                    intrinsic_slope = 0
                else
                    intrinsic_slope = -(1-kprev)/(k-kprev)
                end if
                slope = intrinsic_slope+(tm-tmprev)/(k-kprev)
                report%tested_spreads = report%tested_spreads+1
                if (slope > tol .or. slope < -1-tol) report%spread_violations = report%spread_violations+1
                if (have_prev) then
                    report%tested_butterflies = report%tested_butterflies+1
                    if (slope < prev_slope-tol) report%butterfly_violations = report%butterfly_violations+1
                end if
                kprev = k
                tmprev = tm
                prev_slope = slope
                have_prev = .true.
            end do
        end do
        report%status = qf_ok
    end function check_smile_butterfly

    pure elemental function normalized_strike(x,axis,forward) result(k)
        real(dp), intent(in) :: x,forward
        integer, intent(in) :: axis
        real(dp) :: k
        if (axis == axis_strike) then
            k = x/forward
        else
            k = exp(x)
        end if
    end function normalized_strike

    pure elemental function time_value(k,w) result(p)
        real(dp), intent(in) :: k,w
        real(dp) :: p
        p = black_price(merge(qf_call,qf_put,k >= 1),1._dp,k,1._dp,sqrt(w))
    end function time_value

    ! Calendar check at fixed log(K/F), not at fixed absolute strike.
    pure elemental function check_surface_calendar(surface,tolerance) result(report)
        type(variance_surface), intent(in) :: surface
        real(dp), intent(in), optional :: tolerance
        type(calendar_report) :: report
        integer :: row
        real(dp) :: tol
        report = calendar_report()
        if (.not. allocated(surface%slices)) return
        if (surface%slices(1)%axis /= axis_log_moneyness) then
            report%status = vol_not_applicable
            return
        end if
        tol = 1.0e-12_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol)) return
        if (tol < 0) return
        do row = 1,size(surface%slices)-1
            call compare_slices(surface%slices(row),surface%slices(row+1),tol,report)
        end do
        report%status = qf_ok
    end function check_surface_calendar

    pure subroutine compare_slices(a,b,tol,report)
        type(smile_slice), intent(in) :: a,b
        real(dp), intent(in) :: tol
        type(calendar_report), intent(inout) :: report
        integer :: i,j,na,nb
        real(dp) :: lower,upper,x
        na = size(a%x)
        nb = size(b%x)
        lower = max(a%x(1),b%x(1))
        upper = min(a%x(na),b%x(nb))
        if (lower > upper) then
            report%uncovered_pairs = report%uncovered_pairs+1
            return
        end if
        report%tested_pairs = report%tested_pairs+1
        i = count(a%x < lower)+1
        j = count(b%x < lower)+1
        ! Both interval boundaries are knots of at least one slice, so a
        ! sorted union suffices: the variance difference is piecewise linear.
        do while (i <= na .or. j <= nb)
            x = huge(x)
            if (i <= na) x = a%x(i)
            if (j <= nb) x = min(x,b%x(j))
            if (x > upper) exit
            report%test_points = report%test_points+1
            if (slice_w(a,x)-slice_w(b,x) > tol) report%violations = report%violations+1
            if (i <= na) then
                if (a%x(i) == x) i = i+1
            end if
            if (j <= nb) then
                if (b%x(j) == x) j = j+1
            end if
        end do
    end subroutine compare_slices

    pure function vol_status_name(status) result(name)
        use qf_equity, only: status_name
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(vol_outside_grid)
            name = 'outside_grid'
        case(vol_bad_quotes)
            name = 'bad_quotes'
        case(vol_not_applicable)
            name = 'not_applicable'
        case default
            name = status_name(status)
        end select
    end function vol_status_name
end module qf_surface

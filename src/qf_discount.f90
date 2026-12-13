module qf_discount
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,status_name
    use qf_dates, only: valid_day,invalid_date,actual_365_fixed
    implicit none
    private
    integer, parameter, public :: curve_before_valuation = 23, curve_beyond_last_pillar = 24, curve_discount_range = 25
    integer, parameter, public :: curve_valuation_mismatch = 26
    real(dp), parameter :: min_df = 1.e-100_dp, max_df = 1.e100_dp, log_limit = log(max_df)
    type, public :: discount_curve
        private
        integer :: asof = invalid_date
        integer, allocatable :: days(:)
        real(dp), allocatable :: factors(:),log_factors(:)
        logical :: extrapolate = .false.
    end type discount_curve
    type, public :: discount_point
        real(dp) :: discount,log_discount,zero_rate,years
        integer :: status
    end type discount_point
    type, public :: forward_path
        real(dp), allocatable :: ends(:),rates(:)
    end type forward_path
    public :: make_discount_curve,discount_at,curve_status_name,discount_forward_path
    public :: curve_valuation_day
contains
    pure elemental function curve_valuation_day(curve) result(day)
        type(discount_curve), intent(in) :: curve
        integer :: day
        day = curve%asof
    end function curve_valuation_day

    pure subroutine make_discount_curve(valuation,pillars,factors,curve,status,extrapolate)
        integer, intent(in) :: valuation,pillars(:)
        real(dp), intent(in) :: factors(:)
        type(discount_curve), intent(out) :: curve
        integer, intent(out) :: status
        logical, intent(in), optional :: extrapolate
        integer :: first,n

        status = qf_invalid
        n = size(pillars)
        if (.not. valid_day(valuation) .or. n == 0 .or. n /= size(factors)) return
        if (.not. all(valid_day(pillars)) .or. .not. all(ieee_is_finite(factors))) return
        if (any(factors < min_df) .or. any(factors > max_df)) return
        if (n > 1) then
            if (any(pillars(2:) <= pillars(:n-1))) return
        end if
        if (pillars(1) < valuation) return
        first = 1
        if (pillars(1) == valuation) then
            if (factors(1) /= 1 .or. n == 1) return
            first = 2
        end if
        curve%asof = valuation
        curve%days = [valuation,pillars(first:)]
        curve%factors = [1._dp,factors(first:)]
        curve%log_factors = log(curve%factors)
        if (present(extrapolate)) curve%extrapolate = extrapolate
        status = qf_ok
    end subroutine make_discount_curve

    pure elemental function discount_at(curve,day) result(point)
        type(discount_curve), intent(in) :: curve
        integer, intent(in) :: day
        type(discount_point) :: point
        real(dp) :: nan,w,log_df
        integer :: lo,hi,mid,n

        nan = ieee_value(0._dp,ieee_quiet_nan)
        point = discount_point(nan,nan,nan,nan,qf_invalid)
        if (.not. allocated(curve%days) .or. .not. valid_day(day)) return
        if (day < curve%asof) then
            point%status = curve_before_valuation
            return
        end if
        n = size(curve%days)
        if (day > curve%days(n) .and. .not. curve%extrapolate) then
            point%status = curve_beyond_last_pillar
            return
        end if
        if (day == curve%asof) then
            point = discount_point(1._dp,0._dp,nan,0._dp,qf_ok)
            return
        end if

        lo = 1
        hi = n
        do while (hi-lo > 1)
            mid = lo+(hi-lo)/2
            if (day < curve%days(mid)) then
                hi = mid
            else
                lo = mid
            end if
        end do
        point%years = actual_365_fixed(curve%asof,day)
        if (day == curve%days(lo)) then
            point%discount = curve%factors(lo)
            log_df = curve%log_factors(lo)
        else if (day == curve%days(hi)) then
            point%discount = curve%factors(hi)
            log_df = curve%log_factors(hi)
        else
            w = real(day-curve%days(lo),dp)/real(curve%days(hi)-curve%days(lo),dp)
            log_df = curve%log_factors(lo)+w*(curve%log_factors(hi)-curve%log_factors(lo))
            if (abs(log_df) > log_limit) then
                point%status = curve_discount_range
                return
            end if
            point%discount = exp(log_df)
        end if
        point%log_discount = log_df
        point%zero_rate = -log_df/point%years
        point%status = qf_ok
    end function discount_at

    pure subroutine discount_forward_path(curve,expiry,path,status)
        type(discount_curve), intent(in) :: curve
        integer, intent(in) :: expiry
        type(forward_path), intent(out) :: path
        integer, intent(out) :: status
        type(discount_point) :: point
        integer :: n,i,m,last_day
        real(dp) :: first_rate,rate,tol

        point = discount_at(curve,expiry)
        status = point%status
        if (status /= qf_ok) return
        if (point%years == 0) then
            allocate(path%ends(0),path%rates(0))
            return
        end if
        n = size(curve%days)
        m = min(n-1,count(curve%days < expiry))     ! number of forward-rate intervals
        allocate(path%ends(m),path%rates(m))
        do i = 1,m
            last_day = expiry
            if (i < m) last_day = curve%days(i+1)
            path%ends(i) = actual_365_fixed(curve%asof,last_day)
            ! A last pillar is not a rate change when extrapolating.
            if (i < n) then
                rate = -(curve%log_factors(i+1)-curve%log_factors(i))/actual_365_fixed(curve%days(i),curve%days(i+1))
            else
                rate = path%rates(i-1)
            end if
            path%rates(i) = rate
        end do
        first_rate = point%zero_rate
        tol = 64*epsilon(first_rate)*max(1._dp,abs(first_rate))
        ! A numerically flat curve should not force extra mesh intervals.
        if (all(abs(path%rates-first_rate) <= tol)) then
            path%ends = [point%years]
            path%rates = [first_rate]
        end if
    end subroutine discount_forward_path

    pure function curve_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(curve_before_valuation)
            name = 'before_curve_valuation'
        case(curve_beyond_last_pillar)
            name = 'beyond_curve_last_pillar'
        case(curve_discount_range)
            name = 'curve_discount_out_of_range'
        case(curve_valuation_mismatch)
            name = 'curve_valuation_mismatch'
        case default
            name = status_name(status)
        end select
    end function curve_status_name
end module qf_discount

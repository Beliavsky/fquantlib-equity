! VIX futures term structure: the VIX expiry calendar, minute-based times, SPX
! total-variance interpolation, and per-expiry model-free futures prices from
! SPX strips and VIX options.
!
! VIX futures and monthly VIX options settle on the Wednesday 30 days before the
! third Friday of the following month; that Friday's standard (AM) SPX options
! then span exactly the VIX's 30-day window. If the Friday is a holiday, count
! back from the business day before it; if the result is not a business day,
! use the business day before it. Holidays are supplied by the caller.
module qf_vix_term
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_outside_bounds
    use qf_dates, only: valid_day, invalid_date
    use qf_vix, only: vix_minutes_per_year
    use qf_vix_futures, only: vix_futures_result, vix_futures_replication, vix_forward_variance
    implicit none
    private
    ! Settlement clock times, minutes after midnight ET: AM (opening) and PM (close).
    integer, parameter, public :: vix_am_minute = 570, vix_pm_minute = 960
    integer, parameter, public :: vix_window_minutes = 43200

    type, public :: vix_curve_point
        integer :: expiry_day
        real(dp) :: maturity          ! years to the VIX settlement (minutes / 525600)
        real(dp) :: forward_variance  ! SPX forward variance over [T, T + 30d], annualized
        type(vix_futures_result) :: replication
        real(dp) :: quoted            ! quoted futures price (NaN if none)
        real(dp) :: replication_gap   ! replication%price - quoted
        real(dp) :: parity_gap        ! replication%parity_forward - quoted
        integer :: status
    end type vix_curve_point

    public :: vix_day, vix_weekday, vix_iso_text, vix_third_friday, vix_business_day, vix_expiry_day
    public :: vix_minutes, vix_interpolated_variance, vix_curve_point_from_quotes
contains
    ! Day number (as qf_dates%iso_day: 0001-01-01 is day 1) from year, month, day.
    pure elemental integer function vix_day(year, month, day) result(n)
        integer, intent(in) :: year, month, day
        integer, parameter :: offsets(12) = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]
        integer, parameter :: lengths(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
        integer :: yy, last

        n = invalid_date
        if (year < 1 .or. year > 9999 .or. month < 1 .or. month > 12 .or. day < 1) return
        last = lengths(month)
        if (month == 2 .and. leap(year)) last = 29
        if (day > last) return
        yy = year - 1
        n = 365*yy + yy/4 - yy/100 + yy/400 + offsets(month) + day
        if (month > 2 .and. leap(year)) n = n + 1
    end function vix_day

    pure elemental logical function leap(year)
        integer, intent(in) :: year

        leap = mod(year, 4) == 0 .and. (mod(year, 100) /= 0 .or. mod(year, 400) == 0)
    end function leap

    ! 0 = Monday ... 6 = Sunday (day 1, 0001-01-01, is a Monday).
    pure elemental integer function vix_weekday(day) result(w)
        integer, intent(in) :: day

        w = modulo(day - 1, 7)
    end function vix_weekday

    pure function vix_iso_text(day) result(text)
        integer, intent(in) :: day
        character(len=10) :: text
        integer :: y, m, d

        text = 'invalid'
        if (.not. valid_day(day)) return
        y = max(1, int((day - 1)/365.2425_dp))
        do while (vix_day(y + 1, 1, 1) <= day)
            y = y + 1
        end do
        do while (vix_day(y, 1, 1) > day)
            y = y - 1
        end do
        m = 12
        do while (vix_day(y, m, 1) > day)
            m = m - 1
        end do
        d = day - vix_day(y, m, 1) + 1
        write(text, '(i4.4,"-",i2.2,"-",i2.2)') y, m, d
    end function vix_iso_text

    pure elemental integer function vix_third_friday(year, month) result(day)
        integer, intent(in) :: year, month
        integer :: first

        day = invalid_date
        first = vix_day(year, month, 1)
        if (first == invalid_date) return
        day = first + modulo(4 - vix_weekday(first), 7) + 14
    end function vix_third_friday

    pure logical function vix_business_day(day, holidays)
        integer, intent(in) :: day, holidays(:)

        vix_business_day = vix_weekday(day) < 5 .and. .not. any(holidays == day)
    end function vix_business_day

    ! Settlement day of the VIX futures / monthly options for contract month (year, month).
    pure integer function vix_expiry_day(year, month, holidays) result(day)
        integer, intent(in) :: year, month, holidays(:)
        integer :: friday, ny, nm

        day = invalid_date
        if (month < 1 .or. month > 12 .or. year < 1 .or. year > 9998) return
        nm = month + 1
        ny = year
        if (nm == 13) then
            nm = 1
            ny = year + 1
        end if
        friday = vix_third_friday(ny, nm)
        if (.not. vix_business_day(friday, holidays)) friday = previous_business_day(friday, holidays)
        day = friday - 30
        if (.not. vix_business_day(day, holidays)) day = previous_business_day(day, holidays)
    end function vix_expiry_day

    pure integer function previous_business_day(day, holidays) result(d)
        integer, intent(in) :: day, holidays(:)

        d = day - 1
        do while (.not. vix_business_day(d, holidays))
            d = d - 1
        end do
    end function previous_business_day

    ! Minutes from (valuation_day, valuation_minute) to (expiry_day, expiry_minute).
    ! valuation_minute may carry seconds (10:45:15 is 645.25); vix_years floors.
    pure elemental real(dp) function vix_minutes(valuation_day, valuation_minute, expiry_day, expiry_minute) result(m)
        integer, intent(in) :: valuation_day, expiry_day, expiry_minute
        real(dp), intent(in) :: valuation_minute

        m = real(expiry_day - valuation_day, dp)*1440 + expiry_minute - valuation_minute
    end function vix_minutes

    ! Annualized variance at t from term variances (strictly increasing term_years),
    ! interpolating total variance t*sigma^2 linearly, as Cboe's constant-maturity
    ! formula does. Before the first term the first term's variance is used; beyond
    ! the last term there is no extrapolation (status qf_outside_bounds, NaN).
    pure subroutine vix_interpolated_variance(term_years, term_variance, t, variance, status)
        real(dp), intent(in) :: term_years(:), term_variance(:), t
        real(dp), intent(out) :: variance
        integer, intent(out) :: status
        integer :: n, i
        real(dp) :: w1, w2

        variance = ieee_value(0.0_dp, ieee_quiet_nan)
        status = qf_invalid
        n = size(term_years)
        if (n < 1 .or. size(term_variance) /= n) return
        if (.not. all(ieee_is_finite(term_years)) .or. .not. all(ieee_is_finite(term_variance))) return
        if (.not. ieee_is_finite(t) .or. t <= 0.0_dp .or. term_years(1) <= 0.0_dp) return
        if (any(term_years(2:) <= term_years(:n-1))) return
        if (t <= term_years(1)) then
            variance = term_variance(1)
            status = qf_ok
            return
        end if
        if (t > term_years(n)) then
            status = qf_outside_bounds
            return
        end if
        do i = 2, n
            if (t <= term_years(i)) exit
        end do
        w1 = term_years(i-1)*term_variance(i-1)
        w2 = term_years(i)*term_variance(i)
        variance = (w1 + (w2 - w1)*(t - term_years(i-1))/(term_years(i) - term_years(i-1)))/t
        status = qf_ok
    end subroutine vix_interpolated_variance

    ! One curve point: SPX term variances (from vix_term) give the forward variance
    ! over [T, T + 30d]; the expiry's VIX option premiums give the replication.
    pure function vix_curve_point_from_quotes(expiry_day, maturity, term_years, term_variance, rate, strike, &
            call, put, quoted) result(out)
        integer, intent(in) :: expiry_day
        real(dp), intent(in) :: maturity, term_years(:), term_variance(:), rate, strike(:), call(:), put(:), quoted
        type(vix_curve_point) :: out
        real(dp) :: nan, v1, v2, t2
        integer :: s1, s2

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out%expiry_day = expiry_day
        out%maturity = maturity
        out%forward_variance = nan
        out%replication = vix_futures_replication(nan, 0.0_dp, 0.0_dp, [1.0_dp, 2.0_dp], [0.0_dp, 0.0_dp], &
            [0.0_dp, 0.0_dp])
        out%quoted = quoted
        out%replication_gap = nan
        out%parity_gap = nan
        out%status = qf_invalid
        if (.not. ieee_is_finite(maturity) .or. maturity <= 0.0_dp) return
        t2 = maturity + vix_window_minutes/vix_minutes_per_year
        call vix_interpolated_variance(term_years, term_variance, maturity, v1, s1)
        call vix_interpolated_variance(term_years, term_variance, t2, v2, s2)
        if (s1 /= qf_ok .or. s2 /= qf_ok) then
            out%status = max(s1, s2)
            return
        end if
        out%forward_variance = vix_forward_variance(maturity, v1, t2, v2)
        out%replication = vix_futures_replication(out%forward_variance, maturity, rate, strike, call, put)
        out%status = out%replication%status
        if (ieee_is_finite(quoted)) then
            out%replication_gap = out%replication%price - quoted
            out%parity_gap = out%replication%parity_forward - quoted
        end if
    end function vix_curve_point_from_quotes
end module qf_vix_term

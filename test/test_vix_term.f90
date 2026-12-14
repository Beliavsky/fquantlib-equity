program test_vix_term
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_outside_bounds
    use qf_dates, only: iso_day
    use qf_heston, only: heston_parameters, heston_result, heston_price_strip
    use qf_vix, only: vix_term_result, vix_term, vix_years
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option
    use qf_vix_term, only: vix_day, vix_weekday, vix_iso_text, vix_third_friday, vix_expiry_day, vix_minutes, &
        vix_interpolated_variance, vix_curve_point, vix_curve_point_from_quotes, vix_am_minute, vix_pm_minute
    implicit none
    integer, parameter :: nspx = 6, nvix = 3, nk = 301, nv = 73
    integer, parameter :: none(0) = [integer ::]
    integer :: spx_day(nspx), spx_clock(nspx), vix_exp(nvix), i, j, st, side(nk), fallbacks
    integer(int64) :: evaluations
    real(dp) :: t_spx(nspx), var_spx(nspx), k(nk), c(nk), p(nk), kv(nv), t, v, val_minute, fwd, df
    real(dp), parameter :: s0 = 5000, r = 0.04_dp, q = 0.012_dp
    type(heston_parameters) :: model
    type(heston_result) :: hr(nk)
    type(vix_term_result) :: term
    type(heston_vix_option_result) :: oc(nv), op(nv)
    type(heston_vix_future_result) :: fut
    type(vix_curve_point) :: pt

    ! Calendar.
    if (vix_day(2022, 9, 27) /= iso_day('2022-09-27')) error stop 'day numbers match qf_dates'
    if (vix_weekday(iso_day('2022-09-27')) /= 1) error stop 'Tuesday'
    if (vix_iso_text(iso_day('2024-02-29')) /= '2024-02-29') error stop 'ISO text'
    if (vix_third_friday(2022, 11) /= iso_day('2022-11-18')) error stop 'third Friday'
    if (vix_expiry_day(2022, 10, none) /= iso_day('2022-10-19')) error stop 'Oct 2022 VIX expiry'
    if (vix_expiry_day(2026, 12, none) /= iso_day('2026-12-16')) error stop 'Dec 2026 VIX expiry'
    if (vix_expiry_day(2027, 1, none) /= iso_day('2027-01-20')) error stop 'Jan 2027 VIX expiry'
    ! Good Friday 2019-04-19 is April's third Friday: count back from Thursday.
    if (vix_expiry_day(2019, 3, [iso_day('2019-04-19')]) /= iso_day('2019-03-19')) error stop 'Good Friday rule'
    if (vix_expiry_day(2019, 3, none) /= iso_day('2019-03-20')) error stop 'no-holiday Wednesday'
    ! Juneteenth 2024 falls on the Wednesday itself: use the business day before.
    if (vix_expiry_day(2024, 6, [iso_day('2024-06-19')]) /= iso_day('2024-06-18')) error stop 'Wednesday holiday'

    ! Cboe white-paper clock: 2022-09-27 10:45:15 ET to the AM and PM expiries.
    t = vix_minutes(iso_day('2022-09-27'), 645.25_dp, iso_day('2022-10-21'), vix_am_minute)
    if (vix_years(t)*525600 /= 34484) error stop 'near-term minutes'
    t = vix_minutes(iso_day('2022-09-27'), 645.25_dp, iso_day('2022-10-28'), vix_pm_minute)
    if (vix_years(t)*525600 /= 44954) error stop 'next-term minutes'

    ! Total-variance interpolation.
    call vix_interpolated_variance([0.1_dp, 0.3_dp], [0.04_dp, 0.06_dp], 0.2_dp, v, st)
    if (st /= qf_ok .or. abs(v - (0.004_dp + 0.5_dp*(0.018_dp - 0.004_dp))/0.2_dp) > 1.0e-15_dp) error stop 'interp'
    call vix_interpolated_variance([0.1_dp, 0.3_dp], [0.04_dp, 0.06_dp], 0.05_dp, v, st)
    if (st /= qf_ok .or. v /= 0.04_dp) error stop 'flat before first term'
    call vix_interpolated_variance([0.1_dp, 0.3_dp], [0.04_dp, 0.06_dp], 0.4_dp, v, st)
    if (st /= qf_outside_bounds .or. .not. ieee_is_nan(v)) error stop 'no extrapolation'

    ! End to end on a synthetic Heston market valued 2026-12-14 10:00 ET.
    ! SPX: weeklies (PM) and standard monthlies (AM) through the last VIX window.
    model = heston_parameters(0.06_dp, 2.0_dp, 0.04_dp, 0.6_dp, -0.7_dp)
    val_minute = 600
    spx_day = iso_day(['2026-12-18', '2027-01-15', '2027-01-22', '2027-02-19', '2027-02-26', '2027-03-19'])
    spx_clock = [vix_pm_minute, vix_am_minute, vix_pm_minute, vix_am_minute, vix_pm_minute, vix_am_minute]
    k = [(2000.0_dp + 20*i, i = 0, nk - 1)]
    do i = 1, nspx
        t_spx(i) = vix_years(vix_minutes(iso_day('2026-12-14'), val_minute, spx_day(i), spx_clock(i)))
        ! Price the out-of-the-money side as one strip; parity gives the other.
        df = exp(-r*t_spx(i))
        fwd = s0*exp((r - q)*t_spx(i))
        side = qf_put
        where (k > fwd) side = qf_call
        call heston_price_strip(side, s0, k, t_spx(i), r, q, model, hr, evaluations, fallbacks)
        if (any(hr%status /= qf_ok)) error stop 'SPX strip pricing'
        where (side == qf_call)
            c = hr%price
            p = hr%price - df*(fwd - k)
        elsewhere
            p = hr%price
            c = hr%price + df*(fwd - k)
        end where
        c = max(c, 0.0_dp)
        p = max(p, 0.0_dp)
        term = vix_term(t_spx(i), r, k, c, c, p, p)
        if (term%status /= qf_ok) error stop 'SPX term'
        var_spx(i) = term%variance
    end do
    ! VIX: Dec 2026, Jan 2027, Feb 2027 contracts; options from the same model.
    kv = [(8.0_dp + i, i = 0, nv - 1)]
    vix_exp = [vix_expiry_day(2026, 12, none), vix_expiry_day(2027, 1, none), vix_expiry_day(2027, 2, none)]
    if (any(vix_exp /= iso_day(['2026-12-16', '2027-01-20', '2027-02-17']))) error stop 'curve expiries'
    do j = 1, nvix
        t = vix_years(vix_minutes(iso_day('2026-12-14'), val_minute, vix_exp(j), vix_am_minute))
        oc = heston_vix_option(qf_call, model, kv, t, r)
        op = heston_vix_option(qf_put, model, kv, t, r)
        fut = heston_vix_future(model, t)
        pt = vix_curve_point_from_quotes(vix_exp(j), t, t_spx, var_spx, r, kv, oc%price, op%price, fut%price)
        if (pt%status /= qf_ok) error stop 'curve point status'
        ! SPX forward variance equals the model's E[VIX_T^2] (strip and interpolation error only).
        if (abs(pt%forward_variance*1.0e4_dp/fut%expected_square - 1) > 2.0e-3_dp) error stop 'forward variance'
        if (abs(pt%parity_gap) > 1.0e-8_dp) error stop 'parity forward is the model future'
        if (abs(pt%replication_gap) > 0.05_dp) error stop 'replicated futures price'
        if (pt%replication%price >= pt%replication%upper_bound) error stop 'Jensen bound'
    end do
    pt = vix_curve_point_from_quotes(vix_exp(1), 1.0_dp, t_spx, var_spx, r, kv, oc%price, op%price, &
        ieee_value(0.0_dp, ieee_quiet_nan))
    if (pt%status /= qf_outside_bounds) error stop 'window beyond the SPX terms'
end program test_vix_term

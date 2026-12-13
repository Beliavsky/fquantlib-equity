program test_futures_spread
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_dates, only: iso_day
    use qf_equity, only: dp, qf_call, qf_put, qf_invalid, qf_expired, qf_ok, black_price
    use qf_futures_spread, only: futures_spread_market, kirk_spread_result, kirk_futures_spread, &
        kirk_futures_spread_strip, futures_daily_margin, futures_premium_style
    implicit none
    type(futures_spread_market) :: m, bad
    type(kirk_spread_result) :: row(4), one
    real(dp) :: width, value, nan

    m = futures_spread_market(iso_day('2026-01-01'), iso_day('2027-01-01'), iso_day('2027-02-01'), &
        iso_day('2027-04-01'), futures_premium_style, 78.0_dp, 75.0_dp, 0.97_dp)
    call kirk_futures_spread_strip(m, 0.36_dp, 0.32_dp, 0.85_dp, [qf_call, qf_put, qf_put, qf_call], &
        [3.0_dp, 3.0_dp, -5.0_dp, -5.0_dp], row)
    if (any(row%status /= qf_ok)) error stop 'valid strip'
    if (abs(row(1)%price-row(2)%price) > 1.0e-13_dp) error stop 'ATM parity'
    if (abs(row(4)%price-row(3)%price-0.97_dp*8) > 1.0e-13_dp) error stop 'signed strike parity'
    one = kirk_futures_spread(m, 0.36_dp, 0.32_dp, 0.85_dp, qf_call, 3.0_dp)
    if (one%price /= row(1)%price) error stop 'scalar/strip'
    one = kirk_futures_spread(m, 0.36_dp, 0.32_dp, 0.85_dp, qf_call, 0.0_dp)
    width = sqrt(0.36_dp**2+0.32_dp**2-2*0.85_dp*0.36_dp*0.32_dp)
    value = black_price(qf_call, 78.0_dp, 75.0_dp, 0.97_dp, width)
    if (abs(one%price-value) > 1.0e-13_dp) error stop 'Margrabe exchange limit'
    one = kirk_futures_spread(m, 0.4_dp, 0.3_dp, 0.999999999999_dp, qf_call, 25.0_dp)
    if (one%status /= qf_ok .or. one%effective_stddev <= 0.0_dp) error stop 'near perfect correlation'
    one = kirk_futures_spread(m, 0.36_dp, 0.0_dp, -1.0_dp, qf_call, 3.0_dp)
    value = black_price(qf_call, 78.0_dp, 78.0_dp, 0.97_dp, 0.36_dp)
    if (abs(one%price-value) > 1.0e-13_dp) error stop 'fixed second leg'
    one = kirk_futures_spread(m, 0.36_dp, 0.36_dp, 1.0_dp, qf_call, 0.0_dp)
    if (one%effective_stddev /= 0.0_dp .or. one%price /= 0.97_dp*3) error stop 'exact shared shock'
    one = kirk_futures_spread(m, 0.0_dp, 0.0_dp, 0.0_dp, qf_call, -90.0_dp)
    if (one%price /= 0.97_dp*93) error stop 'deterministic'
    bad = m
    bad%margining = futures_daily_margin
    one = kirk_futures_spread(bad, 0.36_dp, 0.32_dp, 0.85_dp, qf_call, 3.0_dp)
    if (abs(one%price*0.97_dp-row(1)%price) > 1.0e-13_dp) error stop 'daily margin'
    bad = m
    bad%second_maturity_day = m%option_expiry_day-1
    one = kirk_futures_spread(bad, 0.36_dp, 0.32_dp, 0.85_dp, qf_call, 3.0_dp)
    if (one%status /= qf_invalid .or. .not. ieee_is_nan(one%price)) error stop 'second maturity'
    bad = m
    bad%valuation_day = m%option_expiry_day+1
    one = kirk_futures_spread(bad, 0.36_dp, 0.32_dp, 0.85_dp, qf_put, 4.0_dp)
    if (one%status /= qf_expired .or. .not. ieee_is_nan(one%price)) error stop 'past expiry'
    bad%valuation_day = m%option_expiry_day
    one = kirk_futures_spread(bad, 0.36_dp, 0.32_dp, 0.85_dp, qf_put, 4.0_dp)
    if (one%status /= qf_expired .or. one%price /= 1.0_dp) error stop 'expiry fixing'
    one = kirk_futures_spread(m, 0.36_dp, 0.32_dp, 0.85_dp, qf_call, -75.0_dp)
    if (one%status /= qf_invalid) error stop 'nonpositive adjusted strike'
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    one = kirk_futures_spread(m, 0.36_dp, 0.32_dp, nan, qf_call, 0.0_dp)
    if (one%status /= qf_invalid) error stop 'invalid correlation'
    call kirk_futures_spread_strip(m, 0.36_dp, 0.32_dp, 0.85_dp, [qf_call], [3.0_dp], row)
    if (any(row%status /= qf_invalid)) error stop 'strip shapes'
end program test_futures_spread

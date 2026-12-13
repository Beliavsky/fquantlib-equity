program test_schwartz_smith
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_dates, only: iso_day, actual_365_fixed
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired, black_price
    use qf_futures_black76, only: futures_option_market, black76_result, futures_premium_style
    use qf_futures_spread, only: futures_spread_market, kirk_spread_result
    use qf_schwartz_smith, only: schwartz_smith_model, schwartz_smith_pair_result, schwartz_smith_pair, &
        schwartz_smith_futures_option, schwartz_smith_spread_strip
    implicit none
    type(schwartz_smith_model) :: p
    type(schwartz_smith_pair_result) :: pair, reverse
    type(futures_option_market) :: single
    type(futures_spread_market) :: spread
    type(black76_result) :: outright
    type(kirk_spread_result) :: row(2)
    real(dp) :: t, d1, d2, w, v
    integer :: today, expiry, first, second

    p = schwartz_smith_model(1.7_dp, 0.38_dp, 0.15_dp, 0.25_dp)
    pair = schwartz_smith_pair(p, 0.25_dp, 0.3_dp, 1.25_dp)
    reverse = schwartz_smith_pair(p, 0.25_dp, 1.25_dp, 0.3_dp)
    if (pair%status /= qf_ok .or. pair%first_stddev <= pair%second_stddev) error stop 'near maturity loading'
    if (pair%log_correlation >= 1.0_dp .or. pair%log_correlation <= 0.0_dp) error stop 'terminal corr'
    if (pair%log_covariance /= reverse%log_covariance .or. &
        pair%first_stddev /= reverse%second_stddev) error stop 'symmetry'
    pair = schwartz_smith_pair(p, 0.25_dp, 1.25_dp, 1.25_dp)
    if (pair%log_correlation /= 1.0_dp) error stop 'same contract'
    pair = schwartz_smith_pair(p, 0.0_dp, 0.25_dp, 1.25_dp)
    if (pair%status /= qf_ok .or. pair%log_covariance /= 0.0_dp) error stop 'zero horizon'
    pair = schwartz_smith_pair(p, 0.25_dp, 0.20_dp, 1.25_dp)
    if (pair%status /= qf_invalid .or. .not. ieee_is_nan(pair%first_stddev)) error stop 'ordering'
    p%mean_reversion = 0.0_dp
    pair = schwartz_smith_pair(p, 0.25_dp, 0.3_dp, 1.25_dp)
    v = (0.38_dp**2+0.15_dp**2+2*0.25_dp*0.38_dp*0.15_dp)*0.25_dp
    if (abs(pair%log_covariance-v) > 2e-16_dp .or. pair%log_correlation /= 1.0_dp) error stop 'no damping'
    p = schwartz_smith_model(1.0e-12_dp, 0.3_dp, 0.3_dp, -1.0_dp)
    pair = schwartz_smith_pair(p, 1.0_dp, 1.0_dp, 1.0_dp)
    if (abs(pair%first_stddev-0.3e-12_dp/sqrt(3.0_dp)) > 1.0e-16_dp) error stop 'near cancellation'
    p = schwartz_smith_model(1.0e-18_dp, 0.3_dp, 0.3_dp, 0.0_dp)
    pair = schwartz_smith_pair(p, 1.0_dp, 1.0_dp, 2.0_dp)
    if (abs(pair%exchange_stddev-3.0e-19_dp) > 1.0e-33_dp) error stop 'tiny exchange variance'
    p = schwartz_smith_model(1.7_dp, 0.38_dp, 0.15_dp, 0.25_dp)
    today = iso_day('2026-01-01')
    expiry = iso_day('2026-04-01')
    first = iso_day('2026-05-01')
    second = iso_day('2027-04-01')
    t = actual_365_fixed(today, expiry)
    d1 = actual_365_fixed(today, first)
    d2 = actual_365_fixed(today, second)
    pair = schwartz_smith_pair(p, t, d1, d2)
    single = futures_option_market(today, expiry, first, futures_premium_style, 78.0_dp, 0.99_dp)
    outright = schwartz_smith_futures_option(p, single, qf_call, 78.0_dp)
    if (abs(outright%price-black_price(qf_call, 78.0_dp, 78.0_dp, 0.99_dp, pair%first_stddev)) > 1e-13_dp) &
        error stop 'outright repricing'
    spread = futures_spread_market(today, expiry, first, second, futures_premium_style, 78.0_dp, 75.0_dp, 0.99_dp)
    call schwartz_smith_spread_strip(p, spread, [qf_call, qf_put], [0.0_dp, 0.0_dp], row)
    if (any(row%status /= qf_ok)) error stop 'spread valid'
    w = sqrt(pair%first_stddev**2+pair%second_stddev**2-2*pair%log_covariance)
    if (abs(row(1)%price-black_price(qf_call, 78.0_dp, 75.0_dp, 0.99_dp, w)) > 1e-13_dp) error stop 'exchange'
    if (abs(row(1)%price-row(2)%price-0.99_dp*3) > 1e-13_dp) error stop 'parity'
    single%valuation_day = expiry+1
    outright = schwartz_smith_futures_option(p, single, qf_call, 78.0_dp)
    if (outright%status /= qf_expired .or. .not. ieee_is_nan(outright%price)) error stop 'past expiry'
end program test_schwartz_smith

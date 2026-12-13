program test_futures_american
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_dates, only: iso_day
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired
    use qf_futures_black76, only: futures_daily_margin
    use qf_futures_american, only: futures_option_market, futures_premium_style, american_futures_result, &
        american_futures_strip, american_futures_option
    implicit none
    type(futures_option_market) :: m
    type(american_futures_result) :: a, b, g(3)
    integer :: start

    start = iso_day('2026-01-01')
    m = futures_option_market(start,start+365,start+440,futures_premium_style,100.0_dp,exp(-0.05_dp))
    call american_futures_strip(m,[qf_call,qf_put,qf_call],[100.0_dp,100.0_dp,-50.0_dp], &
        [0.20_dp,0.20_dp,0.20_dp],400,400,g)
    if (any(g(1:2)%status /= qf_ok) .or. g(3)%status /= qf_invalid) error stop 'mixed strip validity'
    if (maxval(abs(g(1:2)%price-7.66252_dp)) > 8.e-4_dp) error stop 'ATM reference'
    if (abs(g(1)%price-g(2)%price) > 1.e-5_dp) error stop 'ATM symmetry'
    if (any(g(1:2)%early_exercise_premium <= 0)) error stop 'positive exercise premium'
    a = american_futures_option(m,qf_put,115.0_dp,0.24_dp,400,400)
    m%futures_maturity_day = m%option_expiry_day+1
    b = american_futures_option(m,qf_put,115.0_dp,0.24_dp,400,400)
    if (a%price /= b%price) error stop 'delivery-date independence'
    a = american_futures_option(m,qf_put,115.0_dp,0.0_dp,400,400)
    if (a%price /= 15 .or. a%delta /= -1 .or. a%early_exercise_premium <= 0) error stop 'deterministic exercise'
    m%expiry_discount = exp(0.05_dp)
    a = american_futures_option(m,qf_put,115.0_dp,0.24_dp,400,400)
    if (a%status /= qf_ok .or. a%early_exercise_premium /= 0 .or. a%price /= a%european_price) &
        error stop 'nonpositive rate limit'
    m%margining = futures_daily_margin
    a = american_futures_option(m,qf_call,100.0_dp,0.20_dp,400,400)
    if (a%status /= qf_invalid .or. .not. ieee_is_nan(a%price)) error stop 'daily margin out of scope'
    m%margining = futures_premium_style
    m%valuation_day = m%option_expiry_day
    a = american_futures_option(m,qf_call,96.0_dp,0.20_dp,400,400)
    if (a%status /= qf_expired .or. a%price /= 4 .or. a%early_exercise_premium /= 0) error stop 'expiry fixing'
    m%valuation_day = m%valuation_day+1
    a = american_futures_option(m,qf_call,96.0_dp,0.20_dp,400,400)
    if (a%status /= qf_expired .or. .not. ieee_is_nan(a%price)) error stop 'past expiry'
end program test_futures_american

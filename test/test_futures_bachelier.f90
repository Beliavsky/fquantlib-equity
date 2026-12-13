program test_futures_bachelier
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired
    use qf_dates, only: iso_day
    use qf_futures_bachelier, only: futures_option_market, normal_result, bachelier_futures_option, &
        bachelier_futures_strip, futures_premium_style, futures_daily_margin
    implicit none
    integer :: start, expiry
    real(dp) :: vol, h
    type(futures_option_market) :: m
    type(normal_result) :: a, b, c, rows(2)

    start = iso_day('2026-01-01')
    expiry = start+91
    vol = 5.0_dp/sqrt(91.0_dp/365)
    m = futures_option_market(start, expiry, expiry+79, futures_premium_style, -20.0_dp, 0.99_dp)
    call bachelier_futures_strip(m, [qf_call,qf_put], [-15.0_dp,-15.0_dp], [vol,vol], rows)
    if (any(rows%status /= qf_ok)) error stop 'signed strip'
    a = rows(1)
    b = rows(2)
    if (abs(a%price - 0.412411579409047_dp) > 3.e-14_dp) error stop 'negative futures reference'
    if (abs(b%price - a%price - 4.95_dp) > 3.e-14_dp) error stop 'negative futures parity'
    if (abs(a%delta-b%delta-0.99_dp) > 3.e-14_dp) error stop 'negative futures delta parity'
    if (a%gamma /= b%gamma .or. a%vega /= b%vega) error stop 'shared gamma and vega'
    m%futures_price = 0
    c = bachelier_futures_option(m, qf_call, 5.0_dp, vol)
    if (c%price /= a%price .or. c%delta /= a%delta .or. c%vega /= a%vega) error stop 'translation invariance'
    m%margining = futures_daily_margin
    c = bachelier_futures_option(m, qf_call, 5.0_dp, vol)
    if (abs(c%price*0.99_dp-a%price) > 1.e-15_dp) error stop 'quote and PV'
    h = 0.0001_dp
    m%futures_price = h
    a = bachelier_futures_option(m, qf_call, 5.0_dp, vol)
    m%futures_price = -h
    b = bachelier_futures_option(m, qf_call, 5.0_dp, vol)
    if (abs((a%price-b%price)/(2*h)-c%delta) > 1.e-9_dp) error stop 'delta bump'
    if (abs((a%delta-b%delta)/(2*h)-c%gamma) > 1.e-9_dp) error stop 'gamma bump'
    m%futures_price = 0
    a = bachelier_futures_option(m, qf_call, 5.0_dp, vol+h)
    b = bachelier_futures_option(m, qf_call, 5.0_dp, vol-h)
    if (abs((a%price-b%price)/(2*h)-c%vega) > 1.e-9_dp) error stop 'vega bump'

    m%margining = futures_premium_style
    a = bachelier_futures_option(m, qf_call, 175.0_dp, vol)
    if (abs(a%price/1.5883582228e-269_dp-1) > 2.e-8_dp) error stop 'representable deep-tail premium'
    a = bachelier_futures_option(m, qf_put, 0.0_dp, 0.0_dp)
    if (.not. ieee_is_nan(a%gamma) .or. .not. ieee_is_nan(a%delta)) error stop 'zero-vol kink'
    if (a%price /= 0 .or. a%vega <= 0) error stop 'right vega'
    m%valuation_day = expiry
    a = bachelier_futures_option(m, qf_put, 5.0_dp, vol)
    if (a%status /= qf_expired .or. a%price /= 5 .or. a%delta /= -1) error stop 'expiry payoff'
    m%valuation_day = expiry+1
    a = bachelier_futures_option(m, qf_put, 5.0_dp, vol)
    if (a%status /= qf_expired .or. .not. ieee_is_nan(a%price)) error stop 'no historical fixing'
    m%futures_maturity_day = expiry-1
    a = bachelier_futures_option(m, qf_put, 5.0_dp, vol)
    if (a%status /= qf_invalid) error stop 'invalid date order'
    call bachelier_futures_strip(m, [qf_call], [0.0_dp,1.0_dp], [vol,vol], rows)
    if (any(rows%status /= qf_invalid)) error stop 'strip length mismatch'
end program test_futures_bachelier

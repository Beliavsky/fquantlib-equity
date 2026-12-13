program test_futures_black76
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired
    use qf_dates, only: iso_day
    use qf_futures_black76, only: futures_option_market, black76_result, black76_futures_option, &
        black76_futures_strip, futures_premium_style, futures_daily_margin
    implicit none
    type(futures_option_market) :: m
    type(black76_result) :: a, b, c, row(2)
    real(dp) :: d, f, vol, k, h

    d = exp(-0.05_dp*91/365)
    f = 100
    k = 96
    vol = 0.24_dp
    m = futures_option_market(iso_day('2026-01-01'), iso_day('2026-04-02'), iso_day('2026-06-01'), &
        futures_premium_style, f, d)
    call black76_futures_strip(m, [qf_call,qf_put], [k,k], [vol,vol], row)
    a = row(1)
    b = row(2)
    if (any(row%status /= qf_ok)) error stop 'strip'
    if (abs(a%price - b%price - d*(f-k)) > 2.e-14_dp) error stop 'premium parity'
    if (abs(a%delta - b%delta - d) > 2.e-14_dp) error stop 'delta parity'
    if (a%gamma /= b%gamma .or. a%vega /= b%vega) error stop 'put and call gamma or vega'
    m%futures_maturity_day = iso_day('2026-12-31')
    c = black76_futures_option(m,qf_call,k,vol)
    if (c%price /= a%price .or. c%vega /= a%vega) error stop 'delivery horizon used as option tenor'
    m%margining = futures_daily_margin
    c = black76_futures_option(m,qf_call,k,vol)
    if (abs(c%price*d-a%price) > 1.e-14_dp .or. abs(c%delta*d-a%delta) > 1.e-14_dp) error stop 'quote versus PV'
    h = 1.e-3_dp
    m%futures_price = f+h
    a = black76_futures_option(m,qf_call,k,vol)
    m%futures_price = f-h
    b = black76_futures_option(m,qf_call,k,vol)
    if (abs((a%price-b%price)/(2*h)-c%delta) > 1.e-8_dp) error stop 'delta bump'
    if (abs((a%delta-b%delta)/(2*h)-c%gamma) > 1.e-8_dp) error stop 'gamma bump'
    m%futures_price = f
    h = 1.e-5_dp
    a = black76_futures_option(m,qf_call,k,vol+h)
    b = black76_futures_option(m,qf_call,k,vol-h)
    if (abs((a%price-b%price)/(2*h)-c%vega) > 1.e-7_dp) error stop 'vega bump'
    call black76_futures_strip(m, [qf_call], [k,k], [vol,vol], row)
    if (any(row%status /= qf_invalid)) error stop 'mismatched strip'
    call black76_futures_strip(m, [qf_call,qf_put], [k,-1.0_dp], [vol,vol], row)
    if (row(1)%status /= qf_ok .or. row(2)%status /= qf_invalid) error stop 'row-level validation'
    a = black76_futures_option(m,qf_call,f,0.0_dp)
    if (.not. ieee_is_nan(a%delta) .or. a%price /= 0 .or. a%vega <= 0) error stop 'ATM zero volatility'
    m%futures_maturity_day = m%option_expiry_day-1
    a = black76_futures_option(m,qf_call,k,vol)
    if (a%status /= qf_invalid) error stop 'option expires after futures'
    m%futures_maturity_day = m%option_expiry_day
    m%valuation_day = m%option_expiry_day
    m%margining = futures_premium_style
    a = black76_futures_option(m,qf_call,k,vol)
    if (a%status /= qf_expired .or. a%price /= f-k) error stop 'expiry payoff'
    m%valuation_day = m%option_expiry_day+1
    a = black76_futures_option(m,qf_call,k,vol)
    if (a%status /= qf_expired .or. .not. ieee_is_nan(a%price)) error stop 'no past expiry fixing'
    m%valuation_day = iso_day('2026-01-01')
    m%futures_price = ieee_value(f,ieee_quiet_nan)
    a = black76_futures_option(m,qf_call,k,vol)
    if (a%status /= qf_invalid) error stop 'NaN futures mark'
end program test_futures_black76

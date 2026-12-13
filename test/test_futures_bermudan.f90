program test_futures_bermudan
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_dates, only: iso_day
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid
    use qf_futures_american, only: futures_option_market, futures_premium_style, american_futures_result, &
        american_futures_option, bermudan_futures_option, american_futures_strip
    implicit none
    type(futures_option_market) :: m
    type(american_futures_result) :: a, b, c, d, rows(2)
    integer :: start, expday
    real(dp) :: target

    start = iso_day('2026-01-05')
    expday = start+365
    m = futures_option_market(start,expday,expday+80,futures_premium_style,100.0_dp,exp(-0.08_dp))
    a = bermudan_futures_option(m,qf_put,110.0_dp,0.22_dp,[expday],400,480)
    if (a%status /= qf_ok .or. a%price /= a%european_price) error stop 'expiry-only'
    b = bermudan_futures_option(m,qf_put,110.0_dp,0.22_dp,[start+182],400,480)
    c = bermudan_futures_option(m,qf_put,110.0_dp,0.22_dp,[start+91,start+182,start+273],400,480)
    d = american_futures_option(m,qf_put,110.0_dp,0.22_dp,400,480)
    if (any([b%status,c%status,d%status] /= qf_ok)) error stop 'schedule status'
    if (b%price <= a%price .or. c%price <= b%price .or. d%price <= c%price) error stop 'nested rights'
    a = bermudan_futures_option(m,qf_put,150.0_dp,0.22_dp,[start],400,480)
    if (a%status /= qf_ok .or. abs(a%price-50.0_dp) > 1.e-12_dp) error stop 'valuation day projection'
    a = bermudan_futures_option(m,qf_put,110.0_dp,0.0_dp,[start+90],400,480)
    target = exp(-0.08_dp*90/365)
    if (abs(a%price-10*target) > 1.e-13_dp .or. abs(a%delta+target) > 1.e-13_dp) error stop 'deterministic schedule'
    call american_futures_strip(m,[qf_put,qf_call],[110.0_dp,100.0_dp],[0.22_dp,0.22_dp],400,480, &
        rows,[start+91,start+182,start+273])
    if (abs(rows(1)%price-c%price)>0.002_dp .or. any(rows%status /= qf_ok)) error stop 'shared strip'
    a = bermudan_futures_option(m,qf_put,110.0_dp,0.22_dp,[start+90,start+90],400,480)
    if (a%status /= qf_invalid .or. .not. ieee_is_nan(a%price)) error stop 'duplicate date'
    a = bermudan_futures_option(m,qf_put,110.0_dp,0.22_dp,[expday+1],400,480)
    if (a%status /= qf_invalid) error stop 'after expiry date'
    a = bermudan_futures_option(m,qf_put,110.0_dp,0.22_dp,[start-1],400,480)
    if (a%status /= qf_invalid) error stop 'before valuation date'
    m%expiry_discount = exp(0.02_dp)
    a = bermudan_futures_option(m,qf_put,110.0_dp,0.22_dp,[start+182],400,480)
    if (a%status /= qf_ok .or. a%price /= a%european_price) error stop 'negative funding'
end program test_futures_bermudan

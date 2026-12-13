program test_futures_normal_bermudan
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired
    use qf_dates, only: iso_day
    use qf_futures_normal_exercise, only: futures_option_market, futures_premium_style, normal_exercise_result, &
        bachelier_bermudan_option, bachelier_bermudan_strip
    implicit none
    type(futures_option_market) :: m
    type(normal_exercise_result) :: a,b,c,g(3)
    integer :: start, maturity

    start=iso_day('2026-01-05')
    maturity=start+60
    m=futures_option_market(start,maturity,maturity+100,futures_premium_style,-20.0_dp,exp(-0.12_dp*60/365))
    a=bachelier_bermudan_option(m,qf_put,-15.0_dp,12.0_dp,[maturity],800)
    b=bachelier_bermudan_option(m,qf_put,-15.0_dp,12.0_dp,[start+30],800)
    c=bachelier_bermudan_option(m,qf_put,-15.0_dp,12.0_dp,[start+15,start+30,start+45],800)
    if (any([a%status,b%status,c%status]/=qf_ok)) error stop 'scheduled status'
    if (a%price/=a%european_price .or. b%price<=a%price .or. c%price<=b%price) error stop 'nested exercise'
    m%futures_price=0
    g(1)=bachelier_bermudan_option(m,qf_put,5.0_dp,12.0_dp,[start+15,start+30,start+45],800)
    if (g(1)%price/=c%price) error stop 'translation invariance'
    call bachelier_bermudan_strip(m,[qf_call,qf_put,qf_put],[-5.0_dp,5.0_dp,5.0_dp],[12.0_dp,12.0_dp,-1.0_dp], &
        [start+15,start+30,start+45],800,g)
    if (any(g(:2)%status/=qf_ok) .or. g(3)%status/=qf_invalid) error stop 'mixed strip'
    if (abs(g(1)%price-g(2)%price)>2.e-14_dp) error stop 'reflected price'
    a=bachelier_bermudan_option(m,qf_put,5.0_dp,0.0_dp,[start+15],800)
    if (abs(a%price-5*exp(-.12_dp*15/365))>2.e-14_dp) error stop 'deterministic first date'
    a=bachelier_bermudan_option(m,qf_put,10.0_dp,12.0_dp,[start],800)
    if (abs(a%price-10.0_dp)>2.e-14_dp) error stop 'immediate exercise on listed valuation date'
    a=bachelier_bermudan_option(m,qf_put,5.0_dp,12.0_dp,[start+1,start+1],800)
    if (a%status/=qf_invalid .or. .not. ieee_is_nan(a%price)) error stop 'duplicate exercise date'
    m%expiry_discount=exp(.02_dp)
    a=bachelier_bermudan_option(m,qf_put,5.0_dp,12.0_dp,[start+30],800)
    if (a%price/=a%european_price) error stop 'negative rate limit'
    m%valuation_day=maturity+1
    a=bachelier_bermudan_option(m,qf_put,5.0_dp,12.0_dp,[maturity],800)
    if (a%status/=qf_expired .or. .not. ieee_is_nan(a%price)) error stop 'past expiry fixing'
end program test_futures_normal_bermudan

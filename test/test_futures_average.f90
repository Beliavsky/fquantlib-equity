program test_futures_average
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, black_price
    use qf_futures_average
    implicit none
    integer, parameter :: day = 739500
    type(futures_option_market) :: market
    type(futures_average_result) :: p(2), raw(2)
    integer, parameter :: side(2) = [qf_call,qf_put]
    real(dp), parameter :: strike(2) = [73.0_dp,73.0_dp]
    real(dp) :: exact, parity
    market = futures_option_market(day,day+91,day+120,futures_premium_style,75.0_dp,0.99_dp)
    exact = arithmetic_average_payoff([72.0_dp,80.0_dp],70.0_dp,1,qf_call,73.0_dp,0.99_dp)
    if (abs(exact-0.99_dp) > 1.0e-13_dp) error stop 'arithmetic path payoff'
    exact = arithmetic_average_payoff([real(dp)::],0.0_dp,0,qf_call,0.0_dp,0.99_dp)
    if (.not. ieee_is_nan(exact)) error stop 'empty path with no fixings'
    call futures_average_strip(market,0.40_dp,[day,day+45],70.0_dp,1,side,strike,2,17_int64,.true.,p)
    exact = 0.33_dp*black_price(qf_call,75.0_dp,74.0_dp,1.0_dp,0.40_dp*sqrt(45.0_dp/365))
    if (abs(p(1)%price-exact)>2.0e-13_dp .or. .not. all(p%analytic)) error stop 'one stochastic fixing'
    call futures_average_strip(market,0.40_dp,[integer::],150.0_dp,2,side,strike,2,17_int64,.true.,p)
    if (abs(p(1)%price-1.98_dp)>2.0e-13_dp .or. p(2)%price/=0.0_dp) error stop 'all fixed'
    call futures_average_strip(market,0.40_dp,[day+10,day+25,day+72],70.0_dp,1,side,strike,40000,17_int64,.true.,p)
    call futures_average_strip(market,0.40_dp,[day+10,day+25,day+72],70.0_dp,1,side,strike,40000,17_int64,.false.,raw)
    parity = market%expiry_discount*((70.0_dp+3*75.0_dp)/4-strike(1))
    if (any(p%status/=qf_ok) .or. any(raw%status/=qf_ok) .or. any(p%analytic)) error stop 'Monte Carlo status'
    if (abs((p(1)%price-p(2)%price)-parity)>2.0e-13_dp) error stop 'call put parity'
    if (any(p%standard_error>=raw%standard_error/3)) error stop 'expected variance reduction'
    if (abs(p(1)%price-raw(1)%price)>5*(p(1)%standard_error+raw(1)%standard_error)) error stop 'control bias'
    call futures_average_strip(market,0.40_dp,[day+10,day+10],70.0_dp,1,side,strike,2,17_int64,.true.,p)
    if (any(p%status/=qf_invalid)) error stop 'duplicate clock'
    call futures_average_strip(market,0.40_dp,[day-1,day+10],70.0_dp,1,side,strike,2,17_int64,.true.,p)
    if (any(p%status/=qf_invalid)) error stop 'past fixation must be in accumulator'
end program test_futures_average

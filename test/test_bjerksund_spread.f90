program test_bjerksund_spread
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_dates, only: iso_day
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired, black_price
    use qf_futures_spread, only: futures_spread_market, bjerksund_spread_result, &
        bjerksund_stensland_futures_spread, bjerksund_stensland_futures_spread_strip, futures_premium_style, &
        futures_daily_margin
    implicit none
    type(futures_spread_market) :: market, change
    type(bjerksund_spread_result) :: row(4), scalar
    real(dp), parameter :: v1 = 0.40_dp, v2 = 0.30_dp, rho = 0.9999_dp
    real(dp) :: width, parity

    market = futures_spread_market(iso_day('2026-01-01'), iso_day('2027-01-01'), iso_day('2027-02-01'), &
        iso_day('2027-04-01'), futures_premium_style, 78.0_dp, 75.0_dp, 0.97_dp)
    call bjerksund_stensland_futures_spread_strip(market, v1, v2, rho, [qf_call,qf_put,qf_put,qf_call], &
        [25.0_dp,25.0_dp,0.0_dp,0.0_dp], row)
    if (any(row%status /= qf_ok)) error stop 'strip status'
    if (abs(row(1)%price-0.3744554011266868_dp) > 1.0e-11_dp) error stop 'near-lockstep reference'
    parity = 0.97_dp*(78-75-25)
    if (abs(row(1)%price-row(2)%price-parity) > 1.0e-13_dp) error stop 'parity'
    width = sqrt(v1*v1+v2*v2-2*rho*v1*v2)
    if (abs(row(4)%price-black_price(qf_call,78.0_dp,75.0_dp,0.97_dp,width)) > 1.0e-13_dp) error stop 'exchange'
    scalar = bjerksund_stensland_futures_spread(market, v1, v2, rho, qf_call, 25.0_dp)
    if (abs(scalar%price-row(1)%price) > 1.0e-14_dp) error stop 'scalar/strip'
    scalar = bjerksund_stensland_futures_spread(market, 0.25_dp, 0.0_dp, 1.0_dp, qf_call, 3.0_dp)
    if (abs(scalar%price-black_price(qf_call,78.0_dp,78.0_dp,0.97_dp,0.25_dp)) > 1.0e-14_dp) error stop 'fixed second'
    scalar = bjerksund_stensland_futures_spread(market, 0.25_dp, 0.25_dp, 1.0_dp, qf_call, 0.0_dp)
    if (scalar%price /= 0.97_dp*3 .or. scalar%effective_stddev /= 0.0_dp) error stop 'locked exchange'
    scalar = bjerksund_stensland_futures_spread(market, 0.15_dp, 0.30_dp, 1.0_dp, qf_put, 75.0_dp)
    if (scalar%price /= 0.97_dp*72 .or. scalar%effective_stddev /= 0.0_dp) error stop 'constant exercise proxy'
    scalar = bjerksund_stensland_futures_spread(market, v1, v2, rho, qf_call, -75.0_dp)
    if (scalar%status /= qf_invalid .or. .not. ieee_is_nan(scalar%raw_price)) error stop 'invalid strike'
    change = market
    change%first_price = 150.0_dp
    scalar = bjerksund_stensland_futures_spread(change, 0.8_dp, 0.83_dp, 0.98_dp, qf_put, -47.0_dp)
    if (.not. scalar%used_intrinsic_floor .or. scalar%raw_price >= -1.0_dp .or. scalar%price /= 0.0_dp) &
        error stop 'raw negative premium and explicit floor'
    change = market
    change%margining = futures_daily_margin
    scalar = bjerksund_stensland_futures_spread(change, v1, v2, rho, qf_call, 25.0_dp)
    if (abs(scalar%price*market%expiry_discount-row(1)%price) > 1.0e-14_dp) error stop 'margining'
    change%second_maturity_day = change%option_expiry_day-1
    scalar = bjerksund_stensland_futures_spread(change, v1, v2, rho, qf_call, 25.0_dp)
    if (scalar%status /= qf_invalid) error stop 'second maturity'
    change = market
    change%valuation_day = change%option_expiry_day
    scalar = bjerksund_stensland_futures_spread(change, v1, v2, rho, qf_put, 25.0_dp)
    if (scalar%status /= qf_expired .or. scalar%price /= 22.0_dp) error stop 'expiry'
    change%valuation_day = change%option_expiry_day+1
    scalar = bjerksund_stensland_futures_spread(change, v1, v2, rho, qf_put, 25.0_dp)
    if (scalar%status /= qf_expired .or. .not. ieee_is_nan(scalar%price)) error stop 'missing past fixing'
    call bjerksund_stensland_futures_spread_strip(market, v1, v2, rho, [qf_call], [0.0_dp], row)
    if (any(row%status /= qf_invalid)) error stop 'shape failure'
end program test_bjerksund_spread

program test_spread_quadrature
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_dates, only: iso_day
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired, qf_no_convergence
    use qf_futures_spread, only: futures_spread_market, quadrature_spread_result, quadrature_futures_spread, &
        quadrature_futures_spread_strip, futures_premium_style, futures_daily_margin
    implicit none
    type(futures_spread_market) :: m, swapped, other
    type(quadrature_spread_result) :: rows(3), a, b
    real(dp) :: peak

    m = futures_spread_market(iso_day('2026-01-01'),iso_day('2027-01-01'),iso_day('2027-02-01'), &
        iso_day('2027-04-01'),futures_premium_style,150.0_dp,75.0_dp,0.97_dp)
    peak = 75.0_dp*exp(0.0225_dp)
    call quadrature_futures_spread_strip(m,0.15_dp,0.30_dp,1.0_dp, [qf_call,qf_put,qf_call], &
        [75.0_dp,75.0_dp,peak-1.0e-6_dp],rows,1.0e-12_dp)
    if (any(rows%status /= qf_ok)) error stop 'rank one status'
    if (maxval(abs(rows(1:2)%price-0.789190534446784_dp)) > 1.0e-11_dp) error stop 'two roots'
    if (abs(rows(3)%price-3.829303001e-10_dp) > 5.0e-17_dp) error stop 'small exercise pocket'
    if (any(rows%omitted_tail_bound <= 0.0_dp) .or. any(rows%evaluations <= 0)) error stop 'diagnostics'
    a = quadrature_futures_spread(m,0.15_dp,0.30_dp,1.0_dp,qf_call,peak+1.0e-6_dp)
    if (a%price /= 0.0_dp .or. a%status /= qf_ok) error stop 'no exercise pocket'
    a = quadrature_futures_spread(m,0.15_dp,0.30_dp,1.0_dp-1.0e-10_dp,qf_call,75.0_dp)
    if (a%status /= qf_ok .or. abs(a%price-rows(1)%price) > 0.000313_dp) error stop 'near singular'
    a = quadrature_futures_spread(m,0.15_dp,0.30_dp,1.0_dp,qf_call,75.0_dp,1.0e-21_dp)
    if (a%status /= qf_no_convergence) error stop 'unattainable tolerance'
    swapped = m
    swapped%first_price = m%second_price
    swapped%second_price = m%first_price
    swapped%first_maturity_day = m%second_maturity_day
    swapped%second_maturity_day = m%first_maturity_day
    a = quadrature_futures_spread(m,0.15_dp,0.30_dp,-0.9_dp,qf_put,-100.0_dp)
    b = quadrature_futures_spread(swapped,0.30_dp,0.15_dp,-0.9_dp,qf_call,100.0_dp)
    if (a%status /= qf_ok .or. a%price <= 0.0_dp .or. a%price /= b%price) error stop 'signed strike symmetry'
    a = quadrature_futures_spread(m,0.0_dp,0.30_dp,0.0_dp,qf_put,-100.0_dp)
    if (a%status /= qf_ok .or. a%price <= 0.0_dp .or. a%evaluations /= 0) error stop 'fixed first, signed strike'
    a = quadrature_futures_spread(m,0.30_dp,0.30_dp,1.0_dp,qf_call,0.0_dp)
    if (a%status /= qf_ok .or. a%price /= 0.97_dp*75 .or. a%evaluations /= 0) error stop 'exchange'
    other = m
    other%margining = futures_daily_margin
    a = quadrature_futures_spread(other,0.15_dp,0.30_dp,1.0_dp,qf_call,75.0_dp)
    if (abs(a%price*0.97_dp-rows(1)%price) > 1.0e-12_dp) error stop 'daily margin'
    other%valuation_day = other%option_expiry_day+1
    a = quadrature_futures_spread(other,0.15_dp,0.30_dp,-1.0_dp,qf_call,75.0_dp)
    if (a%status /= qf_expired .or. .not. ieee_is_nan(a%price)) error stop 'expired'
    other = m
    other%second_maturity_day = m%option_expiry_day-1
    a = quadrature_futures_spread(other,0.15_dp,0.30_dp,0.0_dp,qf_call,75.0_dp)
    if (a%status /= qf_invalid) error stop 'bad maturity'
end program test_spread_quadrature

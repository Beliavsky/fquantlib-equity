program test_heston
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired, qf_no_convergence, black_price
    use qf_heston, only: heston_parameters, heston_result, heston_price
    implicit none
    type(heston_parameters) :: p
    type(heston_result) :: call_value, put_value, strip(3), result
    real(dp), parameter :: s = 100.0_dp, t = 2.0_dp, r = 0.03_dp, q = 0.01_dp
    real(dp) :: expected, fwd, df, variance, spot, strike, maturity, rate, yield, worst
    integer :: unit, rc, side, cases
    fwd = s*exp((r-q)*t)
    df = exp(-r*t)
    p = heston_parameters(0.04_dp,1.5_dp,0.04_dp,0.3_dp,-0.7_dp)
    call_value = heston_price(qf_call,s,100.0_dp,t,r,q,p)
    put_value = heston_price(qf_put,s,100.0_dp,t,r,q,p)
    if (call_value%status /= qf_ok .or. put_value%status /= qf_ok) error stop 'Heston basic convergence'
    if (call_value%evaluations == 0) error stop 'Heston evaluation count'
    if (abs(call_value%price-put_value%price-df*(fwd-100)) > 5.0e-13_dp) error stop 'Heston put-call parity'
    strip = heston_price(qf_call,s,[90.0_dp,100.0_dp,110.0_dp],t,r,q,p)
    if (any(strip%status /= qf_ok)) error stop 'Heston elemental convergence'
    if (any(strip(:2)%price <= strip(2:)%price)) error stop 'Heston strike monotonicity'
    if (strip(1)%price+strip(3)%price < 2*strip(2)%price) error stop 'Heston strike convexity'
    p%sigma = 0
    p%theta = 0.09_dp
    variance = p%theta*t+(p%v0-p%theta)*(1-exp(-p%kappa*t))/p%kappa
    expected = black_price(qf_call,fwd,100.0_dp,df,sqrt(variance))
    result = heston_price(qf_call,s,100.0_dp,t,r,q,p)
    if (result%status /= qf_ok .or. abs(result%price-expected) > 1.0e-12_dp) error stop 'Mean-reverting Black limit'
    p%kappa = 0
    result = heston_price(qf_put,s,105.0_dp,t,r,q,p)
    expected = black_price(qf_put,fwd,105.0_dp,df,sqrt(p%v0*t))
    if (result%status /= qf_ok .or. abs(result%price-expected) > 1.0e-12_dp) error stop 'Constant variance Black limit'
    p%kappa = 1.5_dp
    p%sigma = 1.0e-10_dp
    result = heston_price(qf_call,s,100.0_dp,t,r,q,p)
    expected = black_price(qf_call,fwd,100.0_dp,df,sqrt(variance))
    if (result%status /= qf_ok .or. abs(result%price-expected) > 2.0e-8_dp) error stop 'Small vol of vol'
    p%v0 = 0
    p%theta = 0
    p%sigma = 1
    result = heston_price(qf_call,s,100.0_dp,t,r,q,p)
    if (result%status /= qf_ok .or. abs(result%price-df*(fwd-100)) > 1.0e-12_dp) error stop 'Absorbed variance'
    result = heston_price(qf_put,s,105.0_dp,0.0_dp,r,q,p)
    if (result%status /= qf_expired .or. result%price /= 5.0_dp) error stop 'Heston expiry'
    p%rho = 1
    result = heston_price(qf_put,s,100.0_dp,t,r,q,p)
    if (result%status /= qf_invalid .or. .not. ieee_is_nan(result%price)) error stop 'Heston invalid correlation'
    p = heston_parameters(1.0e-8_dp,1.0_dp,1.0e-5_dp,1.0_dp,-0.5_dp)
    result = heston_price(qf_call,100.0_dp,50.0_dp,1.0e-6_dp,0.0_dp,0.0_dp,p)
    if (result%status /= qf_no_convergence .or. .not. ieee_is_nan(result%price)) error stop 'Heston budget failure'

    open(newunit=unit,file='fixtures/heston_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    cases = 0
    worst = 0
    do
        read(unit,*,iostat=rc) side,spot,strike,maturity,rate,yield,p%v0,p%kappa,p%theta,p%sigma,p%rho,expected
        if (rc == iostat_end) exit
        if (rc /= 0) error stop 'Bad Heston fixture row'
        result = heston_price(side,spot,strike,maturity,rate,yield,p)
        if (result%status /= qf_ok) error stop 'Heston regression price unavailable'
        worst = max(worst,abs(result%price-expected))
        if (abs(result%price-expected) > 4.0e-9_dp) error stop 'Heston reference mismatch'
        cases = cases+1
    end do
    close(unit)
    if (cases /= 56) error stop 'Incomplete Heston fixtures'
    print '(a,i0,a,es10.3)', 'Heston: ',cases,' QuantLib fixture prices; max error ',worst
end program test_heston

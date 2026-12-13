program test_variance_swap
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_quiet_nan, ieee_value
    use qf_equity, only: dp, black_price, qf_put, qf_call, qf_ok, qf_invalid, qf_outside_bounds
    use qf_variance_swap, only: variance_swap_result, replicate_variance_swap, replicate_variance_swap_ql, &
        variance_swap_weights, variance_swap_pv
    implicit none
    real(dp), parameter :: t = 90.0_dp/365, s = 100.0_dp, r = 0.05_dp, d = exp(-r*t)
    real(dp) :: ps(11), pp(11), cs(8), cp(8), pw(11), cw(8), f, q, exact, tiny_pw(1), tiny_cw(1)
    type(variance_swap_result) :: a, b, c
    integer :: i, st

    ps = [(50.0_dp + 5*i, i = 0, 10)]
    cs = [(100.0_dp + 5*i, i = 0, 7)]
    f = s/d
    pp = black_price(qf_put, f, ps, d, (0.4_dp - 0.002_dp*ps)*sqrt(t))
    cp = black_price(qf_call, f, cs, d, (0.4_dp - 0.002_dp*cs)*sqrt(t))
    a = replicate_variance_swap(f, d, t, 5.0_dp, ps, pp, cs, cp)
    b = replicate_variance_swap_ql(s, d, t, 5.0_dp, ps, pp, cs, cp)
    if (a%status /= qf_ok .or. b%status /= qf_ok) error stop 'published case status'
    if (abs(a%variance - 0.04189_dp) > 1.0e-4_dp) error stop 'published fair variance'
    if (a%variance /= b%variance) error stop 'zero-dividend carry equivalence'
    call variance_swap_weights(t, 5.0_dp, ps, cs, pw, cw, st)
    if (st /= qf_ok .or. any(pw <= 0.0_dp) .or. any(cw <= 0.0_dp)) error stop 'weights'
    c = replicate_variance_swap(f*7, d, t, 35.0_dp, ps*7, pp*7, cs*7, cp*7)
    if (abs(c%variance-a%variance) > 1.0e-13_dp) error stop 'price scale invariance'
    q = 0.04_dp
    f = s*exp(-q*t)/d
    a = replicate_variance_swap(f, d, t, 5.0_dp, ps, pp, cs, cp)
    exact = -2.0_dp*(q + (f-s/d)/(t*100))
    if (abs(a%variance - b%variance - exact) > 1.0e-13_dp) error stop 'dividend carry identity'
    if (variance_swap_pv(a%variance,0.04_dp,50000.0_dp,d) /= &
        -variance_swap_pv(a%variance,0.04_dp,-50000.0_dp,d)) error stop 'long short PV'

    call variance_swap_weights(t, 50.0_dp, ps, cs, pw, cw, st)
    if (st /= qf_invalid .or. .not. all(ieee_is_nan(pw))) error stop 'zero wing guard'
    call variance_swap_weights(t, 5.0_dp, ps, cs+1, pw, cw, st)
    if (st /= qf_invalid) error stop 'shared strike guard'
    call variance_swap_weights(t, 5.0_dp, ps, spread(100.0_dp,1,8), pw, cw, st)
    if (st /= qf_invalid) error stop 'duplicate strike guard'
    call variance_swap_weights(1.0_dp, 1.0e-6_dp, [100.0_dp], [100.0_dp], tiny_pw, tiny_cw, st)
    if (st /= qf_ok .or. abs(tiny_pw(1)/1.0e-10_dp - 1) > 2.0e-8_dp .or. &
        abs(tiny_cw(1)/1.0e-10_dp - 1) > 2.0e-8_dp) error stop 'near-ATM output'
    pp(1) = ieee_value(0.0_dp, ieee_quiet_nan)
    a = replicate_variance_swap(f, d, t, 5.0_dp, ps, pp, cs, cp)
    if (a%status /= qf_invalid .or. .not. ieee_is_nan(a%variance)) error stop 'nonfinite quotes'
    pp = 0
    a = replicate_variance_swap(95.0_dp, d, t, 5.0_dp, ps, pp, cs, cp*0)
    if (a%status /= qf_outside_bounds .or. a%variance >= 0) error stop 'negative result not clipped'
end program test_variance_swap

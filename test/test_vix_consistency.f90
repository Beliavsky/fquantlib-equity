program test_vix_consistency
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_outside_bounds
    use qf_heston, only: heston_parameters
    use qf_vix, only: vix_term_result, vix_index_result, vix_term_30d
    use qf_vix_options, only: vix_option_black76
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_vix_consistency, only: vix_consistency_result, vix_consistency, spx_forward_variance, &
        vix_strip_violations, vvix_term, vvix_index
    implicit none
    real(dp), parameter :: r = 0.03_dp

    call lognormal()
    call heston_strip()
    call arbitrage()
    call forward_variance()
    print '(a)', 'test_vix_consistency: all passed'
contains
    ! VIX_T lognormal with mean F and volatility s: E[VIX^2] = F^2 exp(s^2 T),
    ! so with fv = that / 1e4 the convexity gap vanishes up to the strip's
    ! discretization, and the Cboe term variance of the strip is s^2.
    subroutine lognormal()
        real(dp), parameter :: f = 20, s = 0.9_dp, t = 0.1_dp
        real(dp) :: k(1000), c(1000), p(1000), fv
        type(vix_consistency_result) :: res
        integer :: i

        k = [(0.25_dp*i, i = 1, 1000)]
        c = vix_option_black76(qf_call, f, k, t, r, s)
        p = vix_option_black76(qf_put, f, k, t, r, s)
        fv = f**2*exp(s**2*t)/1.0e4_dp
        res = vix_consistency(fv, t, r, f, k, c, p)
        if (res%status /= qf_ok) error stop 'lognormal status'
        if (abs(res%parity_forward - f) > 1.0e-10_dp) error stop 'lognormal parity'
        if (abs(res%spx_vix_variance - f**2*(exp(s**2*t) - 1)) > 1.0e-9_dp) error stop 'lognormal spx variance'
        if (abs(res%convexity_gap) > 2.0e-3_dp*res%spx_vix_variance) error stop 'lognormal gap'
        if (abs(res%replicated - f) > 2.0e-3_dp) error stop 'lognormal replicated'
        if (abs(res%vvix - 100*s) > 0.05_dp) error stop 'lognormal vvix'
        if (res%violations /= 0 .or. res%bound_violated) error stop 'lognormal clean'
        ! An SPX forward variance too low for the quoted future breaks Jensen.
        res = vix_consistency(0.9_dp*(f/100)**2, t, r, f, k, c, p)
        if (.not. res%bound_violated .or. res%status /= qf_outside_bounds) error stop 'jensen'
        res = vix_consistency(fv, t, r, -1.0_dp, k, c, p)
        if (res%status /= qf_invalid) error stop 'bad future'
    end subroutine lognormal

    ! Heston: exact E[VIX^2] against the model's own option strip.
    subroutine heston_strip()
        type(heston_parameters), parameter :: h = heston_parameters(0.05_dp, 2.5_dp, 0.045_dp, 0.7_dp, -0.7_dp)
        real(dp), parameter :: t = 0.05_dp
        type(heston_vix_future_result) :: hf
        type(heston_vix_option_result) :: oc(145), op(145)
        type(vix_consistency_result) :: res
        real(dp) :: k(145), cp(145), pp(145)
        integer :: i

        hf = heston_vix_future(h, t)
        k = [(8.0_dp + 0.5_dp*i, i = 0, 144)]
        call heston_vix_option_strip([(qf_call, i = 1, 145)], h, k, t, r, oc)
        call heston_vix_option_strip([(qf_put, i = 1, 145)], h, k, t, r, op)
        cp = oc%price
        pp = op%price
        res = vix_consistency(hf%expected_square/1.0e4_dp, t, r, hf%price, k, cp, pp)
        if (res%status /= qf_ok) error stop 'heston status'
        if (abs(res%parity_forward - hf%price) > 1.0e-9_dp) error stop 'heston parity'
        if (abs(res%spx_vix_variance - hf%vix_variance) > 1.0e-9_dp*hf%expected_square) &
            error stop 'heston spx variance'
        if (abs(res%convexity_gap) > 1.0e-3_dp*hf%vix_variance) error stop 'heston gap'
        if (abs(res%replicated - hf%price) > 1.0e-3_dp) error stop 'heston replicated'
        if (res%violations /= 0) error stop 'heston violations'
    end subroutine heston_strip

    subroutine arbitrage()
        real(dp), parameter :: f = 20, t = 0.1_dp
        real(dp) :: k(41), c(41), p(41)
        type(vix_term_result) :: a, b
        type(vix_index_result) :: v
        integer :: i

        k = [(10.0_dp + 0.5_dp*i, i = 0, 40)]
        c = vix_option_black76(qf_call, f, k, t, r, 0.8_dp)
        p = vix_option_black76(qf_put, f, k, t, r, 0.8_dp)
        if (vix_strip_violations(t, r, f, k, c, p) /= 0) error stop 'clean strip'
        ! A call bumped up breaks convexity at its strike and nothing else.
        c(30) = c(30) + 0.05_dp
        if (vix_strip_violations(t, r, f, k, c, p) /= 1) error stop 'convexity violation'
        c(30) = c(30) - 0.05_dp
        ! A put below intrinsic breaks the bound, the slope cap and convexity.
        p(41) = 0.5_dp*exp(-r*t)*(k(41) - f)
        if (vix_strip_violations(t, r, f, k, c, p) < 2) error stop 'intrinsic violation'
        if (vix_strip_violations(t, r, f, k(1:1), c(1:1), p(1:1)) /= -1) error stop 'short strip'
        ! VVIX: two terms with the same variance give that variance at 30 days.
        p = vix_option_black76(qf_put, f, k, t, r, 0.8_dp)
        a = vvix_term(0.05_dp, r, k, vix_option_black76(qf_call, f, k, 0.05_dp, r, 0.8_dp), &
            vix_option_black76(qf_put, f, k, 0.05_dp, r, 0.8_dp))
        b = vvix_term(t, r, k, c, p)
        if (a%status /= qf_ok .or. b%status /= qf_ok) error stop 'vvix terms'
        v = vvix_index(0.05_dp, a%variance, t, b%variance)
        if (v%status /= qf_ok .or. abs(v%index - 80) > 1.0_dp) error stop 'vvix 30d'
    end subroutine arbitrage

    subroutine forward_variance()
        real(dp) :: fv
        integer :: st

        call spx_forward_variance([0.05_dp, 0.2_dp], [0.04_dp, 0.04_dp], 0.1_dp, fv, st)
        if (st /= qf_ok .or. abs(fv - 0.04_dp) > 1.0e-15_dp) error stop 'flat fv'
        ! Total variance 0.04 T + 0.01 (T - 0.05) past 0.05: forward rate 0.05.
        call spx_forward_variance([0.05_dp, 0.3_dp], [0.04_dp, (0.04_dp*0.3_dp + 0.01_dp*0.25_dp)/0.3_dp], &
            0.1_dp, fv, st)
        if (st /= qf_ok .or. abs(fv - 0.05_dp) > 1.0e-14_dp) error stop 'rising fv'
        call spx_forward_variance([0.05_dp, 0.1_dp], [0.04_dp, 0.04_dp], 0.1_dp, fv, st)
        if (st /= qf_outside_bounds) error stop 'beyond last term'
        call spx_forward_variance([0.05_dp, 0.1_dp], [0.04_dp, 0.04_dp], 0.05_dp, fv, st, horizon=0.05_dp)
        if (st /= qf_ok .or. abs(fv - 0.04_dp) > 1.0e-15_dp) error stop 'horizon'
        if (abs(vix_term_30d - 30.0_dp/365) > 1.0e-15_dp) error stop 'window'
    end subroutine forward_variance
end program test_vix_consistency

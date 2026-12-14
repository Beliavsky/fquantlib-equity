program test_vix_futures
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, black_price, qf_put, qf_call, qf_ok, qf_invalid, qf_outside_bounds
    use qf_heston, only: heston_parameters
    use qf_vix, only: vix_term_30d
    use qf_vix_futures, only: vix_futures_result, heston_vix_future_result, vix_forward_variance, &
        vix_futures_replication, heston_vix_future, cir_expected_sqrt
    implicit none
    type(vix_futures_result) :: r, r2
    type(heston_vix_future_result) :: h, h0
    type(heston_parameters) :: m
    real(dp), parameter :: f0 = 20, s = 0.9_dp, t = 0.1_dp, rate = 0.03_dp
    real(dp) :: k(237), c(237), p(237), d, fv, ex2, a, b, vbar, es, mean_v, err, ref(4)
    integer :: i, st

    ! Forward variance from total variances; the Cboe example's terms give 30d->37d.
    if (abs(vix_forward_variance(0.1_dp, 0.04_dp, 0.2_dp, 0.05_dp) - 0.06_dp) > 1.0e-15_dp) error stop 'forward var'
    if (.not. ieee_is_nan(vix_forward_variance(0.2_dp, 0.04_dp, 0.1_dp, 0.05_dp))) error stop 'forward var order'

    ! Lognormal VIX_T with mean f0: VIX options are Black-76 on f0, and
    ! E[VIX^2] = f0^2 exp(s^2 T). Replication must recover f0 and the variance.
    d = exp(-rate*t)
    k = [(2.0_dp + 0.5_dp*i, i = 0, 236)]
    c = black_price(qf_call, f0, k, d, s*sqrt(t))
    p = black_price(qf_put, f0, k, d, s*sqrt(t))
    ex2 = f0**2*exp(s*s*t)
    fv = ex2/1.0e4_dp
    r = vix_futures_replication(fv, t, rate, k, c, p)
    if (r%status /= qf_ok) error stop 'replication status'
    if (abs(r%parity_forward - f0) > 1.0e-10_dp .or. r%split_strike /= f0) error stop 'parity forward'
    if (abs(r%price - f0) > 2.0e-3_dp) error stop 'replicated price'
    if (abs(r%vix_variance - (ex2 - f0**2)) > 0.1_dp) error stop 'convexity correction'
    if (abs(r%upper_bound - sqrt(ex2)) > 1.0e-12_dp .or. r%price >= r%upper_bound) error stop 'Jensen bound'
    ! Off-grid parity forward: the (F - K*)^2 term keeps the answer.
    c = black_price(qf_call, f0 + 0.2_dp, k, d, s*sqrt(t))
    p = black_price(qf_put, f0 + 0.2_dp, k, d, s*sqrt(t))
    r2 = vix_futures_replication((f0 + 0.2_dp)**2*exp(s*s*t)/1.0e4_dp, t, rate, k, c, p)
    if (r2%split_strike /= f0 .or. abs(r2%price - (f0 + 0.2_dp)) > 2.0e-3_dp) error stop 'off-grid split'
    ! A forward variance below what the options imply is flagged, not clipped.
    c = black_price(qf_call, f0, k, d, s*sqrt(t))
    p = black_price(qf_put, f0, k, d, s*sqrt(t))
    r2 = vix_futures_replication(0.01_dp, t, rate, k, c, p)
    if (r2%status /= qf_outside_bounds .or. r2%vix_variance >= 0) error stop 'negative convexity'
    r2 = vix_futures_replication(fv, t, rate, k(237:1:-1), c, p)
    if (r2%status /= qf_invalid) error stop 'unsorted strikes'
    p(5) = -1
    r2 = vix_futures_replication(fv, t, rate, k, c, p)
    if (r2%status /= qf_invalid) error stop 'negative premium'

    ! Heston: SciPy noncentral chi-square references (tools/check_vix_futures.py).
    ref = [17.730326509939115_dp, 18.118105199277135_dp, 22.372706781928965_dp, 15.486312166297427_dp]
    call check(heston_parameters(0.04_dp, 1.5_dp, 0.04_dp, 0.5_dp, -0.7_dp), 0.25_dp, ref(1))
    call check(heston_parameters(0.02_dp, 3.0_dp, 0.05_dp, 0.8_dp, -0.7_dp), 0.5_dp, ref(2))
    call check(heston_parameters(0.09_dp, 0.5_dp, 0.03_dp, 0.3_dp, -0.7_dp), 1.0_dp, ref(3))
    call check(heston_parameters(0.04_dp, 2.0_dp, 0.04_dp, 1.2_dp, -0.7_dp), 0.1_dp, ref(4))

    ! Independent Poisson-series half moment of the noncentral chi-square (beta = 0).
    m = heston_parameters(0.05_dp, 1.2_dp, 0.06_dp, 0.6_dp, 0.0_dp)
    call cir_expected_sqrt(m, 0.7_dp, 1.0_dp, 0.0_dp, es, mean_v, err, st)
    if (st /= qf_ok .or. abs(es - series_mean_sqrt(m, 0.7_dp)) > 1.0e-12_dp) error stop 'series half moment'

    ! Limits: no vol of variance, expiry now, kappa -> 0, and Jensen.
    m = heston_parameters(0.05_dp, 2.0_dp, 0.03_dp, 0.0_dp, 0.0_dp)
    a = -expm1_(-2.0_dp*vix_term_30d)/(2.0_dp*vix_term_30d)
    b = 0.03_dp*(1 - a)
    vbar = 0.03_dp + 0.02_dp*exp(-2.0_dp*0.5_dp)
    h = heston_vix_future(m, 0.5_dp)
    if (h%status /= qf_ok .or. abs(h%price - 100*sqrt(a*vbar + b)) > 1.0e-12_dp) error stop 'sigma = 0'
    m%sigma = 0.7_dp
    h0 = heston_vix_future(m, 0.0_dp)
    if (abs(h0%price - 100*sqrt(a*0.05_dp + b)) > 1.0e-12_dp .or. h0%vix_variance > 1.0e-9_dp) error stop 'T = 0'
    h = heston_vix_future(m, 0.5_dp)
    if (h%price >= sqrt(h%expected_square) .or. h%price >= h0%price) error stop 'Jensen, decay to theta'
    h = heston_vix_future(heston_parameters(0.04_dp, 0.0_dp, 0.04_dp, 0.5_dp, 0.0_dp), 0.25_dp)
    h0 = heston_vix_future(heston_parameters(0.04_dp, 1.0e-14_dp, 0.04_dp, 0.5_dp, 0.0_dp), 0.25_dp)
    if (h%status /= qf_ok .or. abs(h%price - h0%price) > 1.0e-5_dp) error stop 'kappa -> 0'
    h = heston_vix_future(heston_parameters(0.04_dp, 1.0_dp, 0.04_dp, 0.5_dp, 0.0_dp), 0.25_dp, 0.25_dp)
    h0 = heston_vix_future(heston_parameters(0.04_dp, 1.0_dp, 0.04_dp, 0.5_dp, 0.0_dp), 0.25_dp)
    if (h%status /= qf_ok .or. h%price == h0%price) error stop 'horizon argument'
    h = heston_vix_future(heston_parameters(-0.04_dp, 1.0_dp, 0.04_dp, 0.5_dp, 0.0_dp), 0.25_dp)
    if (h%status /= qf_invalid .or. .not. ieee_is_nan(h%price)) error stop 'negative v0'
    h = heston_vix_future(heston_parameters(0.04_dp, 1.0_dp, 0.04_dp, 0.5_dp, 0.0_dp), -1.0_dp)
    if (h%status /= qf_invalid) error stop 'negative maturity'
contains
    subroutine check(model, maturity, expected)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, expected
        type(heston_vix_future_result) :: out

        out = heston_vix_future(model, maturity)
        if (out%status /= qf_ok .or. abs(out%price - expected) > 1.0e-9_dp*expected) error stop 'SciPy reference'
        if (out%estimated_error > 1.0e-9_dp .or. out%price >= sqrt(out%expected_square)) error stop 'Heston bound'
    end subroutine check

    ! E[sqrt(v_t)] = sqrt(2c) sum_j Pois(j; lambda/2) Gamma(d/2 + j + 1/2) / Gamma(d/2 + j).
    real(dp) function series_mean_sqrt(model, maturity) result(v)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp) :: cc, df, mu, lw
        integer :: j

        cc = model%sigma**2*(1 - exp(-model%kappa*maturity))/(4*model%kappa)
        df = 4*model%kappa*model%theta/model%sigma**2
        mu = 0.5_dp*model%v0*exp(-model%kappa*maturity)/cc
        v = 0
        do j = 0, 400
            lw = -mu + j*log(mu) - log_gamma(j + 1.0_dp)
            v = v + exp(lw + log_gamma(0.5_dp*df + j + 0.5_dp) - log_gamma(0.5_dp*df + j))
        end do
        v = sqrt(2*cc)*v
    end function series_mean_sqrt

    real(dp) function expm1_(x)
        real(dp), intent(in) :: x
        real(dp) :: u

        u = exp(x)
        expm1_ = (u - 1)*x/log(u)
    end function expm1_
end program test_vix_futures

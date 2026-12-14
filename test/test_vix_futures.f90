program test_vix_futures
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, black_price, qf_put, qf_call, qf_ok, qf_invalid, qf_outside_bounds, iv_result
    use qf_heston, only: heston_parameters
    use qf_vix, only: vix_term_30d
    use qf_vix_futures, only: vix_futures_result, heston_vix_future_result, vix_forward_variance, &
        vix_futures_replication, heston_vix_future, cir_expected_sqrt, heston_vix_option_result, heston_vix_option, &
        heston_vix_option_strip
    use qf_vix_options, only: vix_option_implied_vol
    implicit none
    type(vix_futures_result) :: r, r2
    type(heston_vix_future_result) :: h, h0
    type(heston_parameters) :: m
    type(heston_vix_option_result) :: oc, op, strip(5)
    real(dp) :: kv(5), ivs(5)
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

    ! Heston VIX options (SPX model): SciPy references, put-call parity against the
    ! Laplace-method futures price, K -> 0, a downward smile, and rho independence.
    call check_option(heston_parameters(0.04_dp, 1.5_dp, 0.04_dp, 0.5_dp, -0.7_dp), 0.25_dp, &
        [15.0_dp, 20.0_dp, 30.0_dp], [5.16398444237976_dp, 2.83199637633275_dp, 0.5727437531486147_dp])
    call check_option(heston_parameters(0.04_dp, 3.0_dp, 0.04_dp, 1.0_dp, -0.7_dp), 1.0_dp/52, &
        [15.0_dp, 20.0_dp, 30.0_dp], [4.928483630099239_dp, 1.9783647407838452_dp, 0.09687025879306645_dp])
    m = heston_parameters(0.04_dp, 2.0_dp, 0.04_dp, 1.2_dp, -0.7_dp)    ! 4 kappa theta / sigma^2 = 0.22
    oc = heston_vix_option(qf_call, m, 1.0e-9_dp, 0.1_dp, 0.0_dp)
    if (oc%status /= qf_ok .or. abs(oc%price - (oc%futures - 1.0e-9_dp)) > 1.0e-10_dp) error stop 'K -> 0 call'
    kv = oc%futures*[0.8_dp, 1.0_dp, 1.2_dp, 1.5_dp, 2.0_dp]
    do i = 1, 5
        oc = heston_vix_option(qf_call, m, kv(i), 0.1_dp, 0.03_dp)
        op = heston_vix_option(qf_put, m, kv(i), 0.1_dp, 0.03_dp)
        if (oc%status /= qf_ok .or. op%status /= qf_ok) error stop 'option status'
        if (abs(oc%price - op%price - exp(-0.03_dp*0.1_dp)*(oc%futures - kv(i))) > 1.0e-12_dp) error stop 'VIX parity'
        ivs(i) = vix_option_implied_vol_value(oc%futures, kv(i), oc%price)
    end do
    if (any(ivs(2:) >= ivs(:4))) error stop 'Heston VIX smile slopes downward'
    m%rho = 0.7_dp
    oc = heston_vix_option(qf_call, m, kv(3), 0.1_dp, 0.03_dp)
    if (abs(oc%price - vix_call_at(kv(3))) > 0) error stop 'rho does not enter'
    m%sigma = 0
    oc = heston_vix_option(qf_call, m, 15.0_dp, 0.1_dp, 0.0_dp)
    if (abs(oc%price - max(oc%futures - 15, 0.0_dp)) > 1.0e-12_dp) error stop 'sigma = 0 intrinsic'
    oc = heston_vix_option(0, m, 15.0_dp, 0.1_dp, 0.0_dp)
    if (oc%status /= qf_invalid) error stop 'bad side'

    ! The strip prices one expiry with the futures computed once: same results as
    ! the per-option call, bad rows flagged without affecting the others.
    m = heston_parameters(0.04_dp, 2.0_dp, 0.04_dp, 1.2_dp, -0.7_dp)
    call heston_vix_option_strip([qf_put, qf_call, 0, qf_call, qf_put], m, [kv(1), kv(2), kv(3), -1.0_dp, kv(5)], &
        0.1_dp, 0.03_dp, strip)
    if (any(strip([1,2,5])%status /= qf_ok) .or. any(strip([3,4])%status /= qf_invalid)) error stop 'strip status'
    oc = heston_vix_option(qf_put, m, kv(1), 0.1_dp, 0.03_dp)
    op = heston_vix_option(qf_call, m, kv(2), 0.1_dp, 0.03_dp)
    if (strip(1)%price /= oc%price .or. strip(2)%price /= op%price .or. strip(1)%futures /= oc%futures) &
        error stop 'strip matches single options'
    oc = heston_vix_option(qf_put, m, kv(5), 0.1_dp, 0.03_dp)
    if (strip(5)%price /= oc%price) error stop 'strip put'
contains
    subroutine check_option(model, maturity, strike, expected)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, strike(:), expected(:)
        type(heston_vix_option_result) :: out
        integer :: j

        do j = 1, size(strike)
            out = heston_vix_option(qf_call, model, strike(j), maturity, 0.03_dp)
            if (out%status /= qf_ok .or. abs(out%price - expected(j)) > 1.0e-9_dp*expected(j)) &
                error stop 'SciPy VIX option reference'
        end do
    end subroutine check_option

    real(dp) function vix_option_implied_vol_value(f, k, price) result(v)
        real(dp), intent(in) :: f, k, price
        type(iv_result) :: iv

        iv = vix_option_implied_vol(qf_call, f, k, 0.1_dp, 0.03_dp, price)
        v = iv%vol
    end function vix_option_implied_vol_value

    real(dp) function vix_call_at(k) result(v)
        real(dp), intent(in) :: k
        type(heston_vix_option_result) :: out

        out = heston_vix_option(qf_call, heston_parameters(0.04_dp, 2.0_dp, 0.04_dp, 1.2_dp, -0.7_dp), k, &
            0.1_dp, 0.03_dp)
        v = out%price
    end function vix_call_at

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

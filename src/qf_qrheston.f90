! The quadratic rough Heston model (Gatheral, Jusselin and Rosenbaum, 2020),
! in its multi-factor Markov ("lifted") form, for SPX options, VIX futures
! and VIX options:
!   dS/S = (r - q) dt + sqrt(V) dB,   B = rho W + sqrt(1 - rho^2) W',
!   V = a (Z - b)^2 + c,   Z = z0 + sum_i w_i Y_i,
!   dY_i = (-gamma_i Y_i + lambda (theta - Z)) dt + sqrt(V) dW,   Y_i(0) = 0.
! Z approximates the Volterra process z0 + int K(t - s) [lambda (theta - Z)
! ds + sqrt(V) dW] with the rough kernel K(t) = t^(alpha-1)/Gamma(alpha),
! 1/2 < alpha < 1 (H = alpha - 1/2), written as a sum of exponentials, as in
! the lifted models of Abi Jaber and El Euch (2019): K(t) = int e^{-gamma t}
! mu(dgamma), mu(dgamma) = gamma^(-alpha)/(Gamma(alpha) Gamma(1-alpha))
! dgamma. With x = ln gamma the integrand is analytic and decays doubly
! exponentially for large x, so the trapezoid rule converges exponentially:
! n - 1 nodes, equally spaced in x from gamma = 0.05 to 2000 per year, and
! one more factor with mu's mass below the first node at its mean rate. With
! 12 factors (the default) the sum is within 0.3% of K for t from about a
! week to two years. With rho = 1 (the paper's model) Z is a
! filter of past returns, the Zumbach effect: falls raise V while Z < b;
! rho < 1 gives volatility noise of its own. V >= c > 0 on every path. The
! noise scale of Z is 1 (a, b, theta and z0 absorb it).
!
! VIX: V is quadratic in the state Y and the drift of Y is linear, so
!   f(s, y) = E[int_0^s V_u du | Y_0 = y] = f0(s) + g(s).y + y.Q(s) y
! exactly, with (generator of Y plus running reward V; e = (1, ..., 1),
! A = -diag(gamma) - lambda e w', beta = lambda (theta - z0) e, d = z0 - b,
! k = 1 + e'Qe from the diffusion term):
!   Q' = A'Q + QA + k a w w',  g' = A'g + 2 Q beta + 2 k a d w,
!   f0' = beta.g + k (a d^2 + c),
! linear ODEs from zero at s = 0, solved by RK4. The model is time-homogeneous,
! so VIX_T^2 = 1e4/tau f(tau, Y_T) at every T, and E[VIX_T^2] =
! 1e4/tau (f0(T + tau) - f0(T)). Futures and options need Monte Carlo of Y to
! T only, with VIX_T^2 (exact mean) as a control variate; the future uses the
! same control, so VIX put-call parity is exact.
!
! SPX: Monte Carlo conditioned on W (Romano-Touzi): given W, ln S_T is Gaussian,
! each path contributing a Black price with forward F exp(rho I - rho^2 V/2)
! and total variance (1 - rho^2) V, I = sum sqrt(V) dW, V = sum V dt (left
! points, so E[exp(rho I - rho^2 V/2)] = 1 exactly). Controls per strike: that
! forward (mean F; put-call parity exact) and I (mean 0). Y steps: exponential
! integrator with the exact OU weights of each factor, Y <- e^{-gamma dt} Y +
! (1 - e^{-gamma dt})/gamma lambda (theta - Z) + sqrt((1 - e^{-2 gamma dt})/
! (2 gamma dt)) sqrt(V) dW, so fast factors stay stable and keep their
! variance. Antithetic pairs; counter-based (Philox) random numbers, so a
! fixed seed gives prices smooth in the parameters.
module qf_qrheston
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_mc_random, only: counter_pair
    implicit none
    private

    integer, parameter, public :: qrh_default_paths = 32768, qrh_default_steps = 1000, qrh_default_factors = 12
    real(dp), parameter :: rate_lo = 0.05_dp, rate_hi = 2000
    integer(int64), parameter :: spx_domain = 7711_int64, vix_domain = 7712_int64, default_seed = 20240611_int64

    type, public :: qrh_parameters
        real(dp) :: rho                          ! correlation of S and the volatility noise
        real(dp) :: alpha                        ! kernel exponent, H = alpha - 1/2
        real(dp) :: lambda, theta                ! mean reversion of Z and its target
        real(dp) :: a, b, c                      ! V = a (Z - b)^2 + c
        real(dp) :: z0                           ! Z at time 0
        integer :: factors = qrh_default_factors
    end type qrh_parameters

    type, public :: qrh_result
        real(dp) :: price, standard_error
        integer :: status
    end type qrh_result

    ! price and standard_error (Monte Carlo), the model future (same paths and
    ! control) and the exact E[VIX^2].
    type, public :: qrh_vix_result
        real(dp) :: price, standard_error, future, expected_square
        integer :: status
    end type qrh_vix_result

    public :: qrh_valid, qrh_kernel, qrh_variance_functional, qrh_expected_variance, qrh_vix_future, &
        qrh_vix_option_strip, qrh_price_strip
contains
    pure elemental logical function qrh_valid(m)
        type(qrh_parameters), intent(in) :: m

        qrh_valid = all(ieee_is_finite([m%rho, m%alpha, m%lambda, m%theta, m%a, m%b, m%c, m%z0]))
        if (.not. qrh_valid) return
        qrh_valid = abs(m%rho) <= 1 .and. m%alpha > 0.5_dp .and. m%alpha < 1 .and. m%lambda >= 0 .and. &
            m%lambda < 1.0e3_dp .and. m%a > 0 .and. m%a < 1.0e3_dp .and. m%c > 0 .and. m%factors >= 3 .and. &
            m%factors <= 64
    end function qrh_valid

    ! Weights w and rates gamma of the factors.
    pure subroutine qrh_kernel(m, w, gam)
        type(qrh_parameters), intent(in) :: m
        real(dp), intent(out) :: w(:), gam(:)
        real(dp) :: h, x, xt, nrm, al
        integer :: n, i

        n = m%factors
        al = m%alpha
        nrm = 1/(gamma(al)*gamma(1 - al))
        h = log(rate_hi/rate_lo)/(n - 2)
        do i = 1, n - 1
            x = log(rate_lo) + (i - 1)*h
            gam(i) = exp(x)
            w(i) = nrm*h*exp((1 - al)*x)
        end do
        ! Below the first node's cell: mass and mean rate.
        xt = log(rate_lo) - 0.5_dp*h
        w(n) = nrm*exp((1 - al)*xt)/(1 - al)
        gam(n) = (1 - al)/(2 - al)*exp(xt)
    end subroutine qrh_kernel

    ! f(s, y) = f0 + g.y + y.Q y = E[int_0^s V du | Y_0 = y].
    pure subroutine qrh_variance_functional(m, s, f0, g, q)
        type(qrh_parameters), intent(in) :: m
        real(dp), intent(in) :: s
        real(dp), intent(out) :: f0, g(:), q(:,:)
        real(dp) :: w(m%factors), gam(m%factors), amat(m%factors, m%factors), beta(m%factors), d, h, nrm
        real(dp) :: k1q(m%factors, m%factors), k2q(m%factors, m%factors), k3q(m%factors, m%factors), &
            k4q(m%factors, m%factors), k1g(m%factors), k2g(m%factors), k3g(m%factors), k4g(m%factors), &
            k1f, k2f, k3f, k4f
        integer :: n, i, steps

        n = m%factors
        call qrh_kernel(m, w, gam)
        do i = 1, n
            amat(i, :) = -m%lambda*w
            amat(i, i) = amat(i, i) - gam(i)
        end do
        beta = m%lambda*(m%theta - m%z0)
        d = m%z0 - m%b
        f0 = 0
        g = 0
        q = 0
        if (.not. (s > 0)) return
        nrm = maxval(sum(abs(amat), dim=2))
        steps = max(32, ceiling(2*nrm*s))
        h = s/steps
        do i = 1, steps
            call rhs(q, g, k1q, k1g, k1f)
            call rhs(q + 0.5_dp*h*k1q, g + 0.5_dp*h*k1g, k2q, k2g, k2f)
            call rhs(q + 0.5_dp*h*k2q, g + 0.5_dp*h*k2g, k3q, k3g, k3f)
            call rhs(q + h*k3q, g + h*k3g, k4q, k4g, k4f)
            q = q + h/6*(k1q + 2*k2q + 2*k3q + k4q)
            g = g + h/6*(k1g + 2*k2g + 2*k3g + k4g)
            f0 = f0 + h/6*(k1f + 2*k2f + 2*k3f + k4f)
        end do
        q = 0.5_dp*(q + transpose(q))
    contains
        pure subroutine rhs(qq, gg, dq, dg, df)
            real(dp), intent(in) :: qq(:,:), gg(:)
            real(dp), intent(out) :: dq(:,:), dg(:), df
            real(dp) :: k
            integer :: ii

            k = 1 + sum(qq)
            dq = matmul(transpose(amat), qq) + matmul(qq, amat)
            do ii = 1, n
                dq(:, ii) = dq(:, ii) + k*m%a*w*w(ii)
            end do
            dg = matmul(transpose(amat), gg) + 2*matmul(qq, beta) + 2*k*m%a*d*w
            df = dot_product(beta, gg) + k*(m%a*d*d + m%c)
        end subroutine rhs
    end subroutine qrh_variance_functional

    ! int_0^t E[V_u] du (from Y = 0).
    pure real(dp) function qrh_expected_variance(m, t) result(v)
        type(qrh_parameters), intent(in) :: m
        real(dp), intent(in) :: t
        real(dp) :: g(m%factors), q(m%factors, m%factors)

        v = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. qrh_valid(m) .or. .not. (t >= 0)) return
        call qrh_variance_functional(m, t, v, g, q)
    end function qrh_expected_variance

    ! Paths of Y to maturity (antithetic pairs: columns 2j-1, 2j), with
    ! I = sum sqrt(V) dW and V = sum V dt along each.
    pure subroutine simulate(m, maturity, npairs, sps, sd, domain, y, isum, vsum)
        type(qrh_parameters), intent(in) :: m
        real(dp), intent(in) :: maturity
        integer, intent(in) :: npairs, sps
        integer(int64), intent(in) :: sd, domain
        real(dp), intent(out) :: y(:,:), isum(:), vsum(:)
        real(dp) :: w(m%factors), gam(m%factors), e1(m%factors), e2(m%factors), en(m%factors), dt, sq, z(2), dw, &
            zz, v, sv
        real(dp) :: yy(m%factors, 2)
        integer :: n, j, i, k
        integer(int64) :: base

        call qrh_kernel(m, w, gam)
        y = 0
        isum = 0
        vsum = 0
        if (.not. (maturity > 0)) return
        n = max(1, ceiling(maturity*sps))
        dt = maturity/n
        sq = sqrt(dt)
        e1 = exp(-gam*dt)
        e2 = -expm1_(-gam*dt)/gam
        en = sqrt(-expm1_(-2*gam*dt)/(2*gam*dt))
        do j = 1, npairs
            yy = 0
            base = int(j - 1, int64)*((n + 1)/2)
            do i = 0, n - 1
                if (mod(i, 2) == 0) call counter_pair(base + i/2, domain, sd, z(1), z(2))
                do k = 1, 2
                    dw = merge(1.0_dp, -1.0_dp, k == 1)*sq*z(mod(i, 2) + 1)
                    zz = m%z0 + dot_product(w, yy(:, k))
                    v = m%a*(zz - m%b)**2 + m%c
                    sv = sqrt(v)
                    isum(2*j-2+k) = isum(2*j-2+k) + sv*dw
                    vsum(2*j-2+k) = vsum(2*j-2+k) + v*dt
                    yy(:, k) = e1*yy(:, k) + e2*m%lambda*(m%theta - zz) + en*sv*dw
                end do
            end do
            y(:, 2*j-1) = yy(:, 1)
            y(:, 2*j) = yy(:, 2)
        end do
    end subroutine simulate

    pure function qrh_vix_future(model, maturity, horizon, paths, steps_per_year, seed) result(out)
        type(qrh_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        type(qrh_vix_result) :: out
        type(qrh_vix_result) :: o(1)

        call qrh_vix_option_strip([qf_call], model, [1.0e-300_dp], maturity, 0.0_dp, o, horizon, paths, &
            steps_per_year, seed)
        out = o(1)
        out%price = out%future
    end function qrh_vix_future

    ! VIX option present values at expiry maturity (0 allowed: spot VIX);
    ! out%future is the model future. paths (default qrh_default_paths) is
    ! rounded down to an even number; steps_per_year (default
    ! qrh_default_steps) sets the time step.
    pure subroutine qrh_vix_option_strip(side, model, strike, maturity, rate, out, horizon, paths, steps_per_year, &
            seed)
        integer, intent(in) :: side(:)
        type(qrh_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(qrh_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: y(:,:), isum(:), vsum(:), vix(:), sq(:), pay(:), ctl(:)
        real(dp) :: tau, f0, g(model%factors), q(model%factors, model%factors), a0, a1, e2, df, fut, sefut
        integer :: npairs, sps, p, l
        integer(int64) :: sd

        out = qrh_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. qrh_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        npairs = qrh_default_paths/2
        if (present(paths)) npairs = paths/2
        sps = qrh_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = default_seed
        if (present(seed)) sd = seed
        if (.not. (tau > 0) .or. npairs < 1 .or. sps < 1) return
        call qrh_variance_functional(model, tau, f0, g, q)
        ! Only the scalar part is needed at T and T + tau.
        a0 = scalar_part(maturity)
        a1 = scalar_part(maturity + tau)
        e2 = 1.0e4_dp/tau*(a1 - a0)
        allocate(y(model%factors, 2*npairs), isum(2*npairs), vsum(2*npairs), vix(2*npairs), sq(2*npairs))
        call simulate(model, maturity, npairs, sps, sd, vix_domain, y, isum, vsum)
        do p = 1, 2*npairs
            sq(p) = max(1.0e4_dp/tau*(f0 + dot_product(g, y(:, p)) + dot_product(y(:, p), matmul(q, y(:, p)))), &
                0.0_dp)
            vix(p) = sqrt(sq(p))
        end do
        allocate(pay(npairs), ctl(npairs))
        do p = 1, npairs
            ctl(p) = 0.5_dp*(sq(2*p-1) + sq(2*p)) - e2
            pay(p) = 0.5_dp*(vix(2*p-1) + vix(2*p))
        end do
        call controlled_mean(pay, ctl, fut, sefut)
        df = exp(-rate*maturity)
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            do p = 1, npairs
                pay(p) = 0.5_dp*(max(side(l)*(vix(2*p-1) - strike(l)), 0.0_dp) + &
                    max(side(l)*(vix(2*p) - strike(l)), 0.0_dp))
            end do
            call controlled_mean(pay, ctl, out(l)%price, out(l)%standard_error)
            out(l)%price = df*out(l)%price
            out(l)%standard_error = df*out(l)%standard_error
            out(l)%future = fut
            out(l)%expected_square = e2
            out(l)%status = qf_ok
        end do
    contains
        pure real(dp) function scalar_part(s)
            real(dp), intent(in) :: s
            real(dp) :: gg(model%factors), qq(model%factors, model%factors)

            call qrh_variance_functional(model, s, scalar_part, gg, qq)
        end function scalar_part
    end subroutine qrh_vix_option_strip

    ! Mean of x adjusted by one control c with mean 0: x - beta c, beta the
    ! regression slope (exact: payoffs differing by a multiple of c plus a
    ! constant keep that difference), and its standard error.
    pure subroutine controlled_mean(x, c, mean, se)
        real(dp), intent(in) :: x(:), c(:)
        real(dp), intent(out) :: mean, se
        real(dp) :: mx, mc, sxc, scc, beta, r(size(x))
        integer :: n

        n = size(x)
        mx = sum(x)/n
        mc = sum(c)/n
        scc = sum((c - mc)**2)
        sxc = sum((c - mc)*(x - mx))
        beta = 0
        if (n > 2 .and. scc > 0) beta = sxc/scc
        r = x - beta*c
        mean = sum(r)/n
        se = sqrt(sum((r - mean)**2)/max(n - 2, 1)/n)
    end subroutine controlled_mean

    ! SPX options by conditional Monte Carlo; out%standard_error is the Monte
    ! Carlo standard error (antithetic pairs as one sample).
    pure subroutine qrh_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, paths, &
            steps_per_year, seed)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(qrh_parameters), intent(in) :: model
        type(qrh_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: y(:,:), isum(:), vsum(:), fwd(:), pay(:), ctl(:,:)
        real(dp) :: rho, rho2, fwd0, df, cxx(2,2), cxy(2), coef(2), det, mx(2), my, mean, ssq, f, pv
        integer :: npairs, sps, j, l, k
        integer(int64) :: sd

        out = qrh_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. qrh_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        npairs = qrh_default_paths/2
        if (present(paths)) npairs = paths/2
        sps = qrh_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = default_seed
        if (present(seed)) sd = seed
        if (npairs < 1 .or. sps < 1) return
        allocate(y(model%factors, 2*npairs), isum(2*npairs), vsum(2*npairs), fwd(2*npairs))
        call simulate(model, maturity, npairs, max(sps, ceiling(8/maturity)), sd, spx_domain, y, isum, vsum)
        rho = model%rho
        rho2 = rho*rho
        fwd0 = spot*exp((rate - dividend_yield)*maturity)
        fwd = fwd0*exp(rho*isum - 0.5_dp*rho2*vsum)
        df = exp(-rate*maturity)
        ! Controls per antithetic pair: the forward (mean fwd0) and I (mean 0).
        allocate(pay(npairs), ctl(2, npairs))
        do j = 1, npairs
            ctl(1, j) = 0.5_dp*(fwd(2*j-1) + fwd(2*j)) - fwd0
            ctl(2, j) = 0.5_dp*(isum(2*j-1) + isum(2*j))
        end do
        mx = sum(ctl, dim=2)/npairs
        cxx(1,1) = sum((ctl(1,:) - mx(1))**2)
        cxx(2,2) = sum((ctl(2,:) - mx(2))**2)
        cxx(1,2) = sum((ctl(1,:) - mx(1))*(ctl(2,:) - mx(2)))
        cxx(2,1) = cxx(1,2)
        det = cxx(1,1)*cxx(2,2) - cxx(1,2)**2
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            do j = 1, npairs
                k = 2*j - 1
                pay(j) = 0.5_dp*(black(side(l), fwd(k), strike(l), (1 - rho2)*vsum(k)) + &
                    black(side(l), fwd(k+1), strike(l), (1 - rho2)*vsum(k+1)))
            end do
            my = sum(pay)/npairs
            coef = 0
            if (npairs > 3 .and. det > 1.0e-14_dp*cxx(1,1)*cxx(2,2) .and. det > 0) then
                cxy(1) = sum((ctl(1,:) - mx(1))*(pay - my))
                cxy(2) = sum((ctl(2,:) - mx(2))*(pay - my))
                coef(1) = (cxx(2,2)*cxy(1) - cxx(1,2)*cxy(2))/det
                coef(2) = (cxx(1,1)*cxy(2) - cxx(1,2)*cxy(1))/det
            end if
            mean = 0
            ssq = 0
            do j = 1, npairs
                pv = pay(j) - coef(1)*ctl(1,j) - coef(2)*ctl(2,j)
                f = pv - mean
                mean = mean + f/j
                ssq = ssq + f*(pv - mean)
            end do
            out(l)%price = df*mean
            out(l)%standard_error = df*sqrt(ssq/max(npairs - 3, 1)/npairs)
            out(l)%status = qf_ok
        end do
    end subroutine qrh_price_strip

    ! Undiscounted Black price on forward fw with total variance v.
    pure real(dp) function black(side, fw, k, v)
        integer, intent(in) :: side
        real(dp), intent(in) :: fw, k, v
        real(dp) :: sv, d1

        if (v <= 1.0e-300_dp) then
            black = max(side*(fw - k), 0.0_dp)
            return
        end if
        sv = sqrt(v)
        d1 = (log(fw/k) + 0.5_dp*v)/sv
        black = side*(fw*0.5_dp*erfc(-side*d1/sqrt(2.0_dp)) - k*0.5_dp*erfc(-side*(d1 - sv)/sqrt(2.0_dp)))
    end function black
    pure elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            expm1_ = x*(1 + x*(0.5_dp + x/6))
        else
            expm1_ = exp(x) - 1
        end if
    end function expm1_
end module qf_qrheston

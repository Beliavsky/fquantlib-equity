! The quintic Ornstein-Uhlenbeck volatility model (Abi Jaber, Illand and Li,
! 2022), which fits SPX and VIX smiles jointly:
!   dS/S = (r - q) dt + sigma_t dB,   B = rho W + sqrt(1 - rho^2) W',
!   sigma_t = g0(t) p(X_t),   p(x) = a0 + a1 x + a3 x^3 + a5 x^5,
!   X_t = eps^(H - 1/2) int_0^t exp(-(1/2 - H)/eps (t - s)) dW_s,
! an OU process with X_0 = 0, mean reversion kappa = (1/2 - H)/eps and
! volatility eta = eps^(H - 1/2). H < 1/2 and eps small make the process fast
! and its short-dated vol-of-vol large, mimicking roughness. g0 normalizes the
! forward variance: g0(t)^2 = xi0(t) / E[p(X_t)^2], so E[sigma_t^2] = xi0(t).
! The forward variance curve here is xi0(t) = xi_inf + (xi0 - xi_inf) e^{-xi_kappa t}.
! An overall scale of (a0, a1, a3, a5) cancels; fits fix a1 = 1.
!
! VIX: with tau = 30 days, X_u given X_T is Gaussian with mean e^{-kappa (u - T)} X_T,
! so E[p(X_u)^2 | X_T] is a degree-10 polynomial in X_T, and
!   VIX_T^2 = 1e4/tau int_T^{T+tau} g0(u)^2 E[p(X_u)^2 | X_T] du
! is a degree-10 polynomial in the Gaussian X_T (time integral by graded
! Gauss-Legendre). Futures and options are one-dimensional Gaussian integrals,
! split at the roots of VIX = K.
!
! SPX: Monte Carlo, conditioned on W (Romano-Touzi): given the W path,
! ln S_T is Gaussian, so each path contributes a Black-Scholes price with
! forward F exp(rho I - rho^2 V/2) and total variance (1 - rho^2) V, where
! I = int sigma dW and V = int sigma^2 dt. Only X is simulated, by its exact
! Gaussian transitions. The stochastic integral is removed by Ito's formula on
! P(x) = int_0^x p: p(X) dW = (dP(X) + (kappa X p(X) - eta^2 p'(X)/2) dt)/eta,
! so I = (1/eta) [int g0 dP(X) + int g0 (kappa X p - eta^2 p'/2) dt], with
! deterministic g0 and trapezoidal time integrals. Variance reduction:
! antithetic pairs and per-strike regression on two controls with known
! means: the conditional forward (mean F) and V (mean: the trapezoid sum of
! xi0). The forward control makes put-call parity exact. Random numbers are
! counter-based (Philox): a fixed seed gives prices smooth in the parameters,
! as a calibration needs.
module qf_quintic_ou
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_mc_random, only: counter_pair
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp), zmax = 13
    integer, parameter :: ngl = 16
    integer, parameter, public :: quintic_default_paths = 32768, quintic_default_steps = 1000
    integer(int64), parameter :: domain = 7301_int64

    type, public :: quintic_parameters
        real(dp) :: rho, h, eps                  ! correlation, H, epsilon
        real(dp) :: a0, a1, a3, a5               ! polynomial p
        real(dp) :: xi0, xi_inf, xi_kappa        ! forward variance curve
    end type quintic_parameters

    type, public :: quintic_result
        real(dp) :: price, standard_error
        integer :: status
    end type quintic_result

    type, public :: quintic_vix_result
        real(dp) :: price, future, expected_square
        integer :: status
    end type quintic_vix_result

    public :: quintic_valid, quintic_forward_variance, quintic_vix_polynomial, quintic_vix_future, &
        quintic_vix_option_strip, quintic_price_strip
contains
    pure elemental logical function quintic_valid(m)
        type(quintic_parameters), intent(in) :: m

        quintic_valid = all(ieee_is_finite([m%rho, m%h, m%eps, m%a0, m%a1, m%a3, m%a5, m%xi0, m%xi_inf, &
            m%xi_kappa]))
        if (.not. quintic_valid) return
        quintic_valid = abs(m%rho) <= 1 .and. m%h > -0.5_dp .and. m%h < 0.5_dp .and. m%eps > 1.0e-6_dp .and. &
            m%eps < 100 .and. m%xi0 >= 0 .and. m%xi_inf > 0 .and. m%xi_kappa >= 0 .and. &
            any([m%a0, m%a1, m%a3, m%a5] /= 0)
        if (quintic_valid) quintic_valid = kappa_of(m) < 1.0e4_dp
    end function quintic_valid

    pure elemental real(dp) function quintic_forward_variance(m, t)
        type(quintic_parameters), intent(in) :: m
        real(dp), intent(in) :: t

        quintic_forward_variance = m%xi_inf + (m%xi0 - m%xi_inf)*exp(-m%xi_kappa*t)
    end function quintic_forward_variance

    pure real(dp) function kappa_of(m)
        type(quintic_parameters), intent(in) :: m

        kappa_of = (0.5_dp - m%h)/m%eps
    end function kappa_of

    ! Var X_t from X_0 = 0: eta^2 (1 - e^{-2 kappa t}) / (2 kappa).
    pure real(dp) function var_x(m, t)
        type(quintic_parameters), intent(in) :: m
        real(dp), intent(in) :: t
        real(dp) :: k, e2

        k = kappa_of(m)
        e2 = m%eps**(2*m%h - 1)
        if (2*k*t < 1.0e-8_dp) then
            var_x = e2*t*(1 - k*t)
        else
            var_x = e2*(-expm1_(-2*k*t))/(2*k)
        end if
    end function var_x

    ! Coefficients of p(x)^2, degree 10.
    pure function p2_coefficients(m) result(c)
        type(quintic_parameters), intent(in) :: m
        real(dp) :: c(0:10), a(0:5)
        integer :: i, j

        a = [m%a0, m%a1, 0.0_dp, m%a3, 0.0_dp, m%a5]
        c = 0
        do i = 0, 5
            do j = 0, 5
                c(i+j) = c(i+j) + a(i)*a(j)
            end do
        end do
    end function p2_coefficients

    ! E[Y^k], Y ~ N(0, v).
    pure elemental real(dp) function moment(k, v)
        integer, intent(in) :: k
        real(dp), intent(in) :: v
        integer :: i

        if (mod(k, 2) == 1) then
            moment = 0
            return
        end if
        moment = 1
        do i = 1, k - 1, 2
            moment = moment*i*v
        end do
    end function moment

    ! E[p(X)^2], X ~ N(0, v).
    pure real(dp) function mean_p2(c, v)
        real(dp), intent(in) :: c(0:10), v
        integer :: k

        mean_p2 = 0
        do k = 0, 10, 2
            mean_p2 = mean_p2 + c(k)*moment(k, v)
        end do
    end function mean_p2

    ! g0(t)^2 = xi0(t) / E[p(X_t)^2]; zero when the denominator vanishes (t = 0
    ! with a0 = 0, where p(X_0) = 0 anyway).
    pure real(dp) function g2(m, c, t)
        type(quintic_parameters), intent(in) :: m
        real(dp), intent(in) :: c(0:10), t
        real(dp) :: d

        d = mean_p2(c, var_x(m, t))
        g2 = 0
        if (d > 0) g2 = quintic_forward_variance(m, t)/d
    end function g2

    ! VIX_T^2 = sum_j b(j) z^j in index points squared, z = X_T / sd(X_T) standard normal.
    pure subroutine quintic_vix_polynomial(m, maturity, b, horizon)
        type(quintic_parameters), intent(in) :: m
        real(dp), intent(in) :: maturity
        real(dp), intent(out) :: b(0:10)
        real(dp), intent(in), optional :: horizon
        real(dp) :: tau, c(0:10), x(ngl), w(ngl), beta(0:10), lo, hi, u, a, wv, gg, s, binom(0:10,0:10), aj
        integer :: panel, i, j, k
        integer, parameter :: npanel = 8

        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        c = p2_coefficients(m)
        call gauss_legendre(x, w)
        binom = 0
        do k = 0, 10
            binom(k, 0) = 1
            do j = 1, k
                binom(k, j) = binom(k-1, j-1) + merge(binom(k-1, j), 0.0_dp, j <= k - 1)
            end do
        end do
        beta = 0
        ! Panels graded quadratically toward u = T, where e^{-kappa (u - T)} moves fastest.
        do panel = 1, npanel
            lo = tau*(real(panel - 1, dp)/npanel)**2
            hi = tau*(real(panel, dp)/npanel)**2
            do i = 1, ngl
                u = 0.5_dp*(lo + hi) + 0.5_dp*(hi - lo)*x(i)
                a = exp(-kappa_of(m)*u)
                wv = var_x(m, u)
                gg = 0.5_dp*(hi - lo)*w(i)*g2(m, c, maturity + u)
                do k = 0, 10
                    if (c(k) == 0) cycle
                    aj = 1
                    do j = 0, k
                        beta(j) = beta(j) + gg*c(k)*binom(k, j)*aj*moment(k - j, wv)
                        aj = aj*a
                    end do
                end do
            end do
        end do
        s = sqrt(var_x(m, maturity))
        do j = 0, 10
            b(j) = 1.0e4_dp/tau*beta(j)*s**j
        end do
    end subroutine quintic_vix_polynomial

    pure function quintic_vix_future(model, maturity, horizon) result(out)
        type(quintic_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(quintic_vix_result) :: out
        real(dp) :: b(0:10)
        integer :: j

        out = quintic_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (.not. quintic_valid(model) .or. .not. (maturity >= 0)) return
        call quintic_vix_polynomial(model, maturity, b, horizon)
        out%expected_square = 0
        do j = 0, 10
            out%expected_square = out%expected_square + b(j)*moment(j, 1.0_dp)
        end do
        out%future = gauss_integral(b, 0.0_dp, 0)
        out%price = out%future
        out%status = qf_ok
    end function quintic_vix_future

    ! VIX option present values; out%future is the model future.
    pure subroutine quintic_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(quintic_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(quintic_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        real(dp) :: b(0:10), fut, df, e2
        integer :: i, j

        out = quintic_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. quintic_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        call quintic_vix_polynomial(model, maturity, b, horizon)
        e2 = 0
        do j = 0, 10
            e2 = e2 + b(j)*moment(j, 1.0_dp)
        end do
        fut = gauss_integral(b, 0.0_dp, 0)
        df = exp(-rate*maturity)
        do i = 1, size(out)
            if ((side(i) /= qf_call .and. side(i) /= qf_put) .or. .not. (strike(i) > 0)) cycle
            out(i)%price = df*gauss_integral(b, strike(i), side(i))
            out(i)%future = fut
            out(i)%expected_square = e2
            out(i)%status = qf_ok
        end do
    end subroutine quintic_vix_option_strip

    ! E[f(z)] for z standard normal, f = sqrt(sum b_j z^j), or (side (f - k))^+.
    pure real(dp) function gauss_integral(b, k, side) result(total)
        real(dp), intent(in) :: b(0:10), k
        integer, intent(in) :: side
        integer, parameter :: nscan = 520
        real(dp) :: x(ngl), w(ngl), cuts(53 + nscan), za, zb, fa, fb, zm, fm, z, v, mid, h
        integer :: nc, i, j, it

        call gauss_legendre(x, w)
        nc = 0
        do i = 0, 52
            nc = nc + 1
            cuts(nc) = -zmax + 0.5_dp*i
        end do
        if (side /= 0) then
            ! Roots of f(z) = k: scan for sign changes, then bisect.
            h = 2*zmax/nscan
            za = -zmax
            fa = vix_of(za) - k
            do i = 1, nscan
                zb = -zmax + h*i
                fb = vix_of(zb) - k
                if ((fa < 0) .neqv. (fb < 0)) then
                    zm = za
                    do it = 1, 60
                        zm = 0.5_dp*(za + zb)
                        fm = vix_of(zm) - k
                        if ((fm < 0) .eqv. (fa < 0)) then
                            za = zm
                            fa = fm
                        else
                            zb = zm
                        end if
                        if (zb - za < 1.0e-15_dp) exit
                    end do
                    nc = nc + 1
                    cuts(nc) = 0.5_dp*(za + zb)
                    zb = -zmax + h*i
                    fb = vix_of(zb) - k
                end if
                za = zb
                fa = fb
            end do
        end if
        call sort(cuts(:nc))
        total = 0
        do i = 1, nc - 1
            za = cuts(i)
            zb = cuts(i+1)
            if (zb - za <= 0) cycle
            if (side /= 0) then
                mid = 0.5_dp*(za + zb)
                if (side*(vix_of(mid) - k) <= 0) cycle
            end if
            do j = 1, ngl
                z = 0.5_dp*(za + zb) + 0.5_dp*(zb - za)*x(j)
                v = vix_of(z)
                if (side /= 0) v = max(side*(v - k), 0.0_dp)
                total = total + 0.5_dp*(zb - za)*w(j)*v*exp(-0.5_dp*z*z)
            end do
        end do
        total = total/sqrt(2*pi)
    contains
        pure real(dp) function vix_of(zz)
            real(dp), intent(in) :: zz
            real(dp) :: s
            integer :: jj

            s = b(10)
            do jj = 9, 0, -1
                s = s*zz + b(jj)
            end do
            vix_of = sqrt(max(s, 0.0_dp))
        end function vix_of

        pure subroutine sort(a1)
            real(dp), intent(inout) :: a1(:)
            real(dp) :: t
            integer :: p, q

            do p = 2, size(a1)
                t = a1(p)
                q = p - 1
                do while (q >= 1)
                    if (a1(q) <= t) exit
                    a1(q+1) = a1(q)
                    q = q - 1
                end do
                a1(q+1) = t
            end do
        end subroutine sort
    end function gauss_integral

    ! SPX options by conditional Monte Carlo. paths (even; default 32768) and
    ! steps_per_year (default 1000, at least 8 steps) set the accuracy; seed
    ! fixes the random numbers. out%standard_error is the Monte Carlo standard
    ! error of each price (antithetic pairs as one sample).
    pure subroutine quintic_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, paths, &
            steps_per_year, seed)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(quintic_parameters), intent(in) :: model
        type(quintic_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: fwd(:), var(:), g(:), tg(:), ea(:), sdxa(:), tmp(:)
        real(dp) :: c(0:10), dt, e, sdx, fwd0, df, rho, rho2, s1, s2, f, z(2), kappa, mean, ssq, pay
        real(dp) :: x1, x2, i1, i2, v1, v2, sig1, sig2, sn1, sn2, eta, xn1, xn2, d1, d2, ev, y(3), cxx(2,2), &
            cxy(2), coef(2), det, mx(2), my
        real(dp), allocatable :: pay2(:), ctl(:,:)
        integer :: npairs, n, i, j, l, k, sps
        integer(int64) :: sd, base

        out = quintic_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. quintic_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        npairs = quintic_default_paths/2
        if (present(paths)) npairs = paths/2
        sps = quintic_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = 20240611_int64
        if (present(seed)) sd = seed
        if (npairs < 1 .or. sps < 1) return
        ! Time grid: geometric steps from 1e-7 up to the uniform step, then
        ! uniform. E[p(X_t)^2] rises from a0^2 within about a0^2/eta^2 of t = 0,
        ! so g0 falls steeply there; with a0 = 0.01 a uniform grid of 1000 steps
        ! a year doubled at-the-money prices.
        n = max(8, ceiling(maturity*sps))
        dt = maturity/n
        tg = [0.0_dp]
        e = 1.0e-7_dp
        do while (e < dt)
            tg = [tg, e]
            e = 1.3_dp*e
        end do
        e = tg(size(tg))
        k = max(1, ceiling((maturity - e)/dt - 1.0e-9_dp))
        tmp = [(e + (maturity - e)*i/real(k, dp), i = 1, k)]
        tg = [tg, tmp]
        n = size(tg) - 1
        kappa = kappa_of(model)
        c = p2_coefficients(model)
        allocate(g(0:n), fwd(2*npairs), var(2*npairs), ea(n), sdxa(n))
        do i = 0, n
            g(i) = sqrt(g2(model, c, tg(i+1)))
        end do
        do i = 1, n
            ea(i) = exp(-kappa*(tg(i+1) - tg(i)))
            sdxa(i) = sqrt(var_x(model, tg(i+1) - tg(i)))
        end do
        rho = model%rho
        rho2 = rho*rho
        eta = model%eps**(model%h - 0.5_dp)
        ev = 0
        do i = 1, n
            ev = ev + 0.5_dp*(quintic_forward_variance(model, tg(i)) + quintic_forward_variance(model, tg(i+1))) &
                *(tg(i+1) - tg(i))
        end do
        do j = 1, npairs
            x1 = 0
            x2 = 0
            i1 = 0
            i2 = 0
            v1 = 0
            v2 = 0
            sig1 = g(0)*p(0.0_dp)
            sig2 = sig1
            d1 = 0
            d2 = 0
            base = int(j - 1, int64)*((n + 1)/2)
            do i = 0, n - 1
                if (mod(i, 2) == 0) call counter_pair(base + i/2, domain, sd, z(1), z(2))
                e = ea(i+1)
                sdx = sdxa(i+1)
                dt = tg(i+2) - tg(i+1)
                xn1 = e*x1 + sdx*z(mod(i, 2) + 1)
                xn2 = e*x2 - sdx*z(mod(i, 2) + 1)
                ! int g0 dP(X), g0 at the midpoint; drift terms by the trapezoid rule.
                i1 = i1 + 0.5_dp*(g(i) + g(i+1))*(pp(xn1) - pp(x1))
                i2 = i2 + 0.5_dp*(g(i) + g(i+1))*(pp(xn2) - pp(x2))
                sn1 = g(i+1)*drift(xn1)
                sn2 = g(i+1)*drift(xn2)
                i1 = i1 + 0.5_dp*(g(i)*drift(x1) + sn1)*dt
                i2 = i2 + 0.5_dp*(g(i)*drift(x2) + sn2)*dt
                x1 = xn1
                x2 = xn2
                sn1 = g(i+1)*p(x1)
                sn2 = g(i+1)*p(x2)
                v1 = v1 + 0.5_dp*(sig1*sig1 + sn1*sn1)*dt
                v2 = v2 + 0.5_dp*(sig2*sig2 + sn2*sn2)*dt
                sig1 = sn1
                sig2 = sn2
            end do
            i1 = i1/eta
            i2 = i2/eta
            fwd(2*j-1) = exp(rho*i1 - 0.5_dp*rho2*v1)
            fwd(2*j) = exp(rho*i2 - 0.5_dp*rho2*v2)
            var(2*j-1) = v1
            var(2*j) = v2
        end do
        fwd0 = spot*exp((rate - dividend_yield)*maturity)
        fwd = fwd*fwd0
        df = exp(-rate*maturity)
        ! Controls per antithetic pair: forward (mean fwd0) and V (mean ev).
        ! A call and a put differ by fwd - K on every path, so their regression
        ! coefficients differ by (1, 0) and put-call parity holds exactly.
        allocate(pay2(npairs), ctl(2, npairs))
        do j = 1, npairs
            ctl(1, j) = 0.5_dp*(fwd(2*j-1) + fwd(2*j)) - fwd0
            ctl(2, j) = 0.5_dp*(var(2*j-1) + var(2*j)) - ev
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
                s1 = black(side(l), fwd(k), strike(l), (1 - rho2)*var(k))
                s2 = black(side(l), fwd(k+1), strike(l), (1 - rho2)*var(k+1))
                pay2(j) = 0.5_dp*(s1 + s2)
            end do
            my = sum(pay2)/npairs
            coef = 0
            if (npairs > 2 .and. det > 1.0e-14_dp*cxx(1,1)*cxx(2,2) .and. det > 0) then
                cxy(1) = sum((ctl(1,:) - mx(1))*(pay2 - my))
                cxy(2) = sum((ctl(2,:) - mx(2))*(pay2 - my))
                coef(1) = (cxx(2,2)*cxy(1) - cxx(1,2)*cxy(2))/det
                coef(2) = (cxx(1,1)*cxy(2) - cxx(1,2)*cxy(1))/det
            end if
            mean = 0
            ssq = 0
            do j = 1, npairs
                pay = pay2(j) - coef(1)*ctl(1,j) - coef(2)*ctl(2,j)
                f = pay - mean
                mean = mean + f/j
                ssq = ssq + f*(pay - mean)
            end do
            out(l)%price = df*mean
            out(l)%standard_error = df*sqrt(ssq/max(npairs - 3, 1)/npairs)
            out(l)%status = qf_ok
        end do
    contains
        pure real(dp) function p(xx)
            real(dp), intent(in) :: xx
            real(dp) :: x2_

            x2_ = xx*xx
            p = model%a0 + xx*(model%a1 + x2_*(model%a3 + x2_*model%a5))
        end function p

        ! P(x) = int_0^x p.
        pure real(dp) function pp(xx)
            real(dp), intent(in) :: xx
            real(dp) :: x2_

            x2_ = xx*xx
            pp = xx*(model%a0 + xx*(0.5_dp*model%a1 + x2_*(0.25_dp*model%a3 + x2_*model%a5/6)))
        end function pp

        ! kappa x p(x) - eta^2 p'(x)/2.
        pure real(dp) function drift(xx)
            real(dp), intent(in) :: xx
            real(dp) :: x2_

            x2_ = xx*xx
            drift = kappa*xx*p(xx) - 0.5_dp*eta*eta*(model%a1 + x2_*(3*model%a3 + 5*x2_*model%a5))
        end function drift
    end subroutine quintic_price_strip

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

    ! Gauss-Legendre nodes and weights on [-1, 1] (Newton on P_n).
    pure subroutine gauss_legendre(x, w)
        real(dp), intent(out) :: x(:), w(:)
        real(dp) :: z, p0, p1, p2, dp1
        integer :: n, i, j, it

        n = size(x)
        do i = 1, n
            z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
            do it = 1, 100
                p0 = 1
                p1 = z
                do j = 2, n
                    p2 = ((2*j - 1)*z*p1 - (j - 1)*p0)/j
                    p0 = p1
                    p1 = p2
                end do
                dp1 = n*(z*p1 - p0)/(z*z - 1)
                if (abs(p1/dp1) < 1.0e-16_dp) exit
                z = z - p1/dp1
            end do
            x(i) = z
            w(i) = 2/((1 - z*z)*dp1*dp1)
        end do
    end subroutine gauss_legendre
end module qf_quintic_ou

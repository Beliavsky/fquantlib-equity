! European options under models known through the characteristic function of
! x = ln(S_T/F):
!
! - double Heston (Christoffersen, Heston and Jacobs 2009): two independent
!   square-root variances, dS/S = sqrt(v1) dW1 + sqrt(v2) dW2,
!   dv_j = kappa_j (theta_j - v_j) dt + sigma_j sqrt(v_j) dZ_j,
!   d<W_j, Z_j> = rho_j dt. E[e^{i u x}] is the product of two Heston factors
!   exp(C_j + D_j v0_j) in the "little trap" form (Albrecher et al. 2007):
!     b = kappa - rho sigma i u, d = sqrt(b^2 + sigma^2 (i u + u^2)),
!     g = (b - d)/(b + d), D = (b - d)/sigma^2 (1 - e^{-d T})/(1 - g e^{-d T}),
!     C = kappa theta/sigma^2 [(b - d) T - 2 ln((1 - g e^{-d T})/(1 - g))].
!   With v0_2 = theta_2 = 0 it is Heston. Parameters
!   (v01, kappa1, theta1, sigma1, rho1, v02, kappa2, theta2, sigma2, rho2).
!
! - Levy models, x = L_T - T psi(-i) with L a Levy process of exponent psi
!   (E[e^{i u L_t}] = e^{t psi(u)}), so E[e^x] = 1:
!   NIG (alpha, beta, delta):
!     psi(u) = delta (sqrt(alpha^2 - beta^2) - sqrt(alpha^2 - (beta + i u)^2)),
!     needs |beta| < alpha and |beta + 1| < alpha;
!   CGMY (C, G, M, Y), 0 <= Y < 2:
!     psi(u) = C Gamma(-Y) [(M - i u)^Y - M^Y + (G + i u)^Y - G^Y],
!     the variance gamma limit at Y = 0 and the derivative limit at Y = 1;
!     needs M > 1;
!   Meixner (alpha, beta, delta):
!     psi(u) = 2 delta [ln cos(beta/2) - ln cosh((alpha u - i beta)/2)],
!     needs |beta| < pi and |alpha + beta| < pi.
!   Kou (sigma, lambda, p, eta1, eta2): Brownian motion plus compound
!     Poisson jumps of intensity lambda whose log sizes are Exp(eta1) up with
!     probability p and -Exp(eta2) down,
!     psi(u) = -sigma^2 u^2/2 + lambda (p eta1/(eta1 - i u)
!              + (1 - p) eta2/(eta2 + i u) - 1),
!     needs eta1 > 1 (E[e^J] finite); lambda = 0 is Black-Scholes.
!   Generalized hyperbolic (lambda, alpha, beta, delta), as in the R script
!     xgen_hyp_options.r: the log return to T is GH(lambda, alpha, beta,
!     delta T) shifted to E[S_T] = F, with moment generating function
!       M(s) = (gamma/gamma_s)^lambda K_lambda(delta T gamma_s)/K_lambda(delta T gamma),
!     gamma_s = sqrt(alpha^2 - (beta + s)^2); needs |beta| < alpha and
!     |beta + 1| < alpha. lambda = -1/2 is NIG, lambda = 1 hyperbolic. For
!     lambda /= -1/2 the laws at different T are not those of one Levy
!     process (GH is not closed under convolution); each maturity is its own
!     distribution. K_lambda(z) at complex z, Re z > 0, is
!       e^{-z} int_0^inf exp(-z (cosh t - 1)) cosh(lambda t) dt
!     by the trapezoid rule (cfm_bessel_kve), exponentially convergent.
!   Displaced diffusion (sigma, d) and displaced Merton (sigma, d, lambda,
!     mu_J, sigma_J): Y = S_T + d, in price units, is lognormal, or Merton
!     (Brownian motion plus compound Poisson N(mu_J, sigma_J^2) log jumps,
!     psi(u) = -sigma^2 u^2/2 + lambda (exp(i u mu_J - sigma_J^2 u^2/2) - 1)),
!     with E[Y] = F + d; an option on S at K is one on Y at K + d (a call
!     with K + d <= 0 is the forward D (F - K), the put 0). cfm_cf gives
!     the characteristic function of ln(Y/(F + d)). d > 0 adds downside skew
!     (S >= -d); d < 0 upside skew.
!   Levy parameters are per year; the smile of every maturity follows from
!   one distribution, so the skew decays like 1/sqrt(T).
!
! Prices: Lewis formula (qf_lewis). Calibration (cfm_calibrate):
! Levenberg-Marquardt on Black-Scholes implied-volatility residuals over
! slices of any maturities, each parameter mapped logistically inside its
! bounds; equal bounds hold a parameter (double Heston with the second
! factor held at zero is Heston).
module qf_cf_models
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put, iv_result, bsm_implied_vol
    use qf_lewis, only: lewis_strip
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)
    complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)
    integer, parameter, public :: cfm_double_heston = 1, cfm_nig = 2, cfm_cgmy = 3, cfm_meixner = 4, cfm_kou = 5, &
        cfm_displaced = 6, cfm_displaced_merton = 7, cfm_gh = 8
    integer, parameter, public :: cfm_nparam = 10

    type, public :: cfm_model
        integer :: family = 0
        real(dp) :: p(cfm_nparam) = 0       ! the first cfm_count(family) are used
    end type cfm_model

    ! European options of one maturity; prices are present values.
    type, public :: cfm_slice
        real(dp) :: maturity = 0, forward = 0, discount = 1
        integer, allocatable :: side(:)       ! qf_call or qf_put
        real(dp), allocatable :: strike(:), price(:)
    end type cfm_slice

    type, public :: cfm_fit_result
        type(cfm_model) :: model
        real(dp) :: rmse_vol = 0              ! RMS implied-volatility error over used quotes
        integer :: iterations = 0, used = 0, status = qf_invalid
    end type cfm_fit_result

    public :: cfm_count, cfm_name, cfm_valid, cfm_cf, cfm_variance, cfm_price_strip, cfm_slice_vols, &
        cfm_calibrate, cfm_black_vol, cfm_bessel_kve
contains
    pure integer function cfm_count(family)
        integer, intent(in) :: family

        select case (family)
        case (cfm_double_heston)
            cfm_count = 10
        case (cfm_nig, cfm_meixner)
            cfm_count = 3
        case (cfm_cgmy, cfm_gh)
            cfm_count = 4
        case (cfm_kou, cfm_displaced_merton)
            cfm_count = 5
        case (cfm_displaced)
            cfm_count = 2
        case default
            cfm_count = 0
        end select
    end function cfm_count

    function cfm_name(family) result(s)
        integer, intent(in) :: family
        character(len=:), allocatable :: s

        select case (family)
        case (cfm_double_heston)
            s = 'double_heston'
        case (cfm_nig)
            s = 'nig'
        case (cfm_cgmy)
            s = 'cgmy'
        case (cfm_meixner)
            s = 'meixner'
        case (cfm_kou)
            s = 'kou'
        case (cfm_displaced)
            s = 'displaced'
        case (cfm_displaced_merton)
            s = 'displaced_merton'
        case (cfm_gh)
            s = 'gh'
        case default
            s = 'unknown'
        end select
    end function cfm_name

    pure logical function cfm_valid(m)
        type(cfm_model), intent(in) :: m
        integer :: n

        cfm_valid = .false.
        n = cfm_count(m%family)
        if (n == 0) return
        if (.not. all(ieee_is_finite(m%p(1:n)))) return
        associate(p => m%p)
            select case (m%family)
            case (cfm_double_heston)
                cfm_valid = heston_ok(p(1:5)) .and. heston_ok(p(6:10))
            case (cfm_nig)
                cfm_valid = p(1) > 0 .and. p(3) > 0 .and. abs(p(2)) < p(1) .and. abs(p(2) + 1) < p(1)
            case (cfm_cgmy)
                cfm_valid = p(1) > 0 .and. p(2) > 0 .and. p(3) > 1 .and. p(4) >= 0 .and. p(4) < 2
            case (cfm_meixner)
                cfm_valid = p(1) > 0 .and. p(3) > 0 .and. abs(p(2)) < pi .and. abs(p(1) + p(2)) < pi
            case (cfm_kou)
                cfm_valid = p(1) >= 0 .and. p(2) >= 0 .and. p(3) >= 0 .and. p(3) <= 1 .and. p(4) > 1 .and. &
                    p(5) > 0 .and. (p(1) > 0 .or. p(2) > 0)
            case (cfm_displaced)
                cfm_valid = p(1) > 0
            case (cfm_gh)
                cfm_valid = abs(p(1)) <= 50 .and. p(2) > 0 .and. p(4) > 0 .and. abs(p(3)) < p(2) .and. &
                    abs(p(3) + 1) < p(2)
            case (cfm_displaced_merton)
                cfm_valid = p(1) >= 0 .and. p(3) >= 0 .and. p(5) >= 0 .and. (p(1) > 0 .or. (p(3) > 0 .and. p(5) > 0))
            end select
        end associate
    contains
        pure logical function heston_ok(h)
            real(dp), intent(in) :: h(5)

            heston_ok = h(1) >= 0 .and. h(2) > 0 .and. h(3) >= 0 .and. h(4) > 1.0e-8_dp .and. abs(h(5)) <= 1
        end function heston_ok
    end function cfm_valid

    ! Variance of x per year (Levy), or the larger of the initial and long-run
    ! total variance (double Heston): a scale for the Fourier grid.
    pure real(dp) function cfm_variance(m) result(v)
        type(cfm_model), intent(in) :: m

        associate(p => m%p)
            select case (m%family)
            case (cfm_double_heston)
                v = max(p(1) + p(6), p(3) + p(8))
            case (cfm_nig)
                v = p(3)*p(1)**2/sqrt(p(1)**2 - p(2)**2)**3
            case (cfm_cgmy)
                v = p(1)*gamma(2 - p(4))*(p(3)**(p(4) - 2) + p(2)**(p(4) - 2))
            case (cfm_meixner)
                v = p(1)**2*p(3)/(2*cos(p(2)/2)**2)
            case (cfm_kou)
                v = p(1)**2 + p(2)*(2*p(3)/p(4)**2 + 2*(1 - p(3))/p(5)**2)
            case (cfm_displaced)
                v = p(1)**2
            case (cfm_gh)
                v = p(4)*p(2)**2/sqrt(p(2)**2 - p(3)**2)**3
            case (cfm_displaced_merton)
                v = p(1)**2 + p(3)*(p(4)**2 + p(5)**2)
            case default
                v = ieee_value(0.0_dp, ieee_quiet_nan)
            end select
        end associate
        v = max(v, 1.0e-6_dp)
    end function cfm_variance

    ! phi = E[(S_T/F)^{i u}] at complex u.
    pure subroutine cfm_cf(m, u, maturity, phi, status)
        type(cfm_model), intent(in) :: m
        complex(dp), intent(in) :: u
        real(dp), intent(in) :: maturity
        complex(dp), intent(out) :: phi
        integer, intent(out) :: status
        complex(dp) :: e

        status = qf_invalid
        phi = 0
        if (.not. cfm_valid(m) .or. .not. (maturity >= 0)) return
        associate(p => m%p)
            select case (m%family)
            case (cfm_double_heston)
                e = heston_log_cf(u, maturity, p(1:5)) + heston_log_cf(u, maturity, p(6:10))
            case (cfm_gh)
                if (maturity == 0) then
                    e = 0
                else
                    e = gh_log_mgf(ci*u) - ci*u*real(gh_log_mgf((1.0_dp, 0.0_dp)), dp)
                end if
            case default
                e = maturity*(levy_psi(m, u) - ci*u*real(levy_psi(m, -ci), dp))
            end select
        end associate
        if (.not. (ieee_is_finite(real(e)) .and. ieee_is_finite(aimag(e)))) return
        phi = exp(e)
        status = qf_ok
    contains
        ! ln M(s) of GH(lambda, alpha, beta, delta T), up to 2 pi i.
        pure complex(dp) function gh_log_mgf(s) result(l)
            complex(dp), intent(in) :: s
            complex(dp) :: gs, zs
            real(dp) :: g0, z0

            associate(p => m%p)
                g0 = sqrt(p(2)**2 - p(3)**2)
                gs = sqrt(p(2)**2 - (p(3) + s)**2)
                zs = p(4)*maturity*gs
                z0 = p(4)*maturity*g0
                l = p(1)*log(g0/gs) + log(cfm_bessel_kve(p(1), zs)) - zs - log(cfm_bessel_kve(p(1), cmplx(z0, &
                    0.0_dp, dp))) + z0
            end associate
        end function gh_log_mgf
    end subroutine cfm_cf

    ! e^z K_nu(z) for real nu and Re z > 0: the trapezoid rule on
    ! int_0^inf exp(-z (cosh t - 1)) cosh(nu t) dt, whose integrand is
    ! analytic in the strip |Im t| < pi/2 - |arg z|; the step is set from
    ! that width (error about exp(-2 pi width/h) < 1e-20).
    pure elemental complex(dp) function cfm_bessel_kve(nu, z) result(k)
        real(dp), intent(in) :: nu
        complex(dp), intent(in) :: z
        real(dp) :: h, t, width, peak, mag
        complex(dp) :: term
        integer :: j

        if (.not. (real(z) > 0)) then
            k = cmplx(ieee_value(0.0_dp, ieee_quiet_nan), 0.0_dp, dp)
            return
        end if
        width = pi/2 - abs(atan2(aimag(z), real(z)))
        h = min(0.1_dp, 2*pi*width/46)
        ! the integrand peaks where sinh t = |nu|/Re z
        peak = asinh(abs(nu)/real(z))
        k = 0.5_dp
        do j = 1, 2000000
            t = j*h
            mag = -real(z)*(cosh(t) - 1) + abs(nu)*t
            term = exp(-z*(cosh(t) - 1))*cosh(nu*t)
            k = k + term
            if (t > peak .and. mag < log(1.0e-18_dp*abs(k)) ) exit
        end do
        k = h*k
    end function cfm_bessel_kve

    pure complex(dp) function heston_log_cf(u, t, h) result(e)
        complex(dp), intent(in) :: u
        real(dp), intent(in) :: t, h(5)
        complex(dp) :: iu, b, d, g, x, cc, dd

        if (h(1) == 0 .and. h(3) == 0) then
            e = 0
            return
        end if
        iu = ci*u
        b = h(2) - h(5)*h(4)*iu
        d = sqrt(b*b + h(4)**2*(iu + u*u))
        g = (b - d)/(b + d)
        x = exp(-d*t)
        dd = (b - d)/h(4)**2*(1 - x)/(1 - g*x)
        cc = h(2)*h(3)/h(4)**2*((b - d)*t - 2*log((1 - g*x)/(1 - g)))
        e = cc + dd*h(1)
    end function heston_log_cf

    pure complex(dp) function levy_psi(m, u) result(s)
        type(cfm_model), intent(in) :: m
        complex(dp), intent(in) :: u
        complex(dp) :: iu, a, c, z
        real(dp) :: y

        iu = ci*u
        associate(p => m%p)
            select case (m%family)
            case (cfm_nig)
                s = p(3)*(sqrt(p(1)**2 - p(2)**2) - sqrt(p(1)**2 - (p(2) + iu)**2))
            case (cfm_cgmy)
                y = p(4)
                a = p(3) - iu
                c = p(2) + iu
                if (abs(y) < 1.0e-6_dp) then
                    s = -p(1)*(log(a/p(3)) + log(c/p(2)))
                else if (abs(y - 1) < 1.0e-6_dp) then
                    s = p(1)*(a*log(a) - p(3)*log(p(3)) + c*log(c) - p(2)*log(p(2)))
                else
                    s = p(1)*gamma(-y)*(exp(y*log(a)) - p(3)**y + exp(y*log(c)) - p(2)**y)
                end if
            case (cfm_meixner)
                z = (p(1)*u - ci*p(2))/2
                s = 2*p(3)*(log(cos(p(2)/2)) - log_cosh(z))
            case (cfm_kou)
                s = 0.5_dp*p(1)**2*iu*iu + p(2)*(p(3)*p(4)/(p(4) - iu) + (1 - p(3))*p(5)/(p(5) + iu) - 1)
            case (cfm_displaced)
                s = 0.5_dp*p(1)**2*iu*iu
            case (cfm_displaced_merton)
                s = 0.5_dp*p(1)**2*iu*iu + p(3)*(exp(iu*p(4) + 0.5_dp*p(5)**2*iu*iu) - 1)
            case default
                s = 0
            end select
        end associate
    end function levy_psi

    ! ln cosh z up to a multiple of 2 pi i, without overflow.
    pure complex(dp) function log_cosh(z)
        complex(dp), intent(in) :: z
        complex(dp) :: w

        w = merge(z, -z, real(z) >= 0)
        log_cosh = w + log((1 + exp(-2*w))/2)
    end function log_cosh

    ! Present values of European options; status per strike (qf_ok or a
    ! qf_lewis failure). tolerance: absolute, relative to max(F, K) (1e-9).
    pure subroutine cfm_price_strip(m, maturity, forward, discount, side, strike, price, status, tolerance)
        type(cfm_model), intent(in) :: m
        real(dp), intent(in) :: maturity, forward, discount, strike(:)
        integer, intent(in) :: side(:)
        real(dp), intent(out) :: price(:)
        integer, intent(out) :: status(:)
        real(dp), intent(in), optional :: tolerance
        real(dp) :: tol, err(size(strike)), shift, ks(size(strike))
        integer :: nev, j, sd(size(strike))

        price = ieee_value(0.0_dp, ieee_quiet_nan)
        status = qf_invalid
        if (.not. cfm_valid(m) .or. .not. (maturity >= 0) .or. .not. (forward > 0) .or. .not. (discount > 0)) return
        shift = 0
        if (m%family == cfm_displaced .or. m%family == cfm_displaced_merton) shift = m%p(2)
        if (.not. (forward + shift > 0)) return
        if (maturity == 0) then
            do j = 1, size(strike)
                if (side(j) == qf_call) price(j) = discount*max(forward - strike(j), 0.0_dp)
                if (side(j) == qf_put) price(j) = discount*max(strike(j) - forward, 0.0_dp)
                if (side(j) == qf_call .or. side(j) == qf_put) status(j) = qf_ok
            end do
            return
        end if
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        ks = strike + shift
        sd = side
        where (.not. (ks > 0)) sd = 0
        call lewis_strip(cf, sd, forward + shift, discount, ks, 1/sqrt(maturity*cfm_variance(m)), tol, price, err, &
            status, nev)
        do j = 1, size(strike)
            if (sd(j) /= 0 .or. .not. (strike(j) == strike(j))) cycle
            ! Y > 0 >= K + d: the call is the forward, the put worthless
            if (side(j) == qf_call) price(j) = discount*(forward - strike(j))
            if (side(j) == qf_put) price(j) = 0
            if (side(j) == qf_call .or. side(j) == qf_put) status(j) = qf_ok
        end do
    contains
        pure subroutine cf(u, phi, st)
            complex(dp), intent(in) :: u
            complex(dp), intent(out) :: phi
            integer, intent(out) :: st

            call cfm_cf(m, u, maturity, phi, st)
        end subroutine cf
    end subroutine cfm_price_strip

    ! Black-Scholes volatility of a present value on a forward F with discount
    ! factor D; NaN if none.
    pure elemental real(dp) function cfm_black_vol(side, price, forward, strike, maturity, discount) result(v)
        integer, intent(in) :: side
        real(dp), intent(in) :: price, forward, strike, maturity, discount
        type(iv_result) :: iv
        real(dp) :: r

        v = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. (maturity > 0) .or. .not. ieee_is_finite(price)) return
        r = -log(discount)/maturity
        iv = bsm_implied_vol(side, forward, strike, maturity, r, r, price)
        if (iv%status == qf_ok) v = iv%vol
    end function cfm_black_vol

    ! Market and model Black volatilities of a slice.
    pure subroutine cfm_slice_vols(m, s, market_vol, model_vol)
        type(cfm_model), intent(in) :: m
        type(cfm_slice), intent(in) :: s
        real(dp), intent(out) :: market_vol(:), model_vol(:)
        real(dp) :: pr(size(s%strike))
        integer :: st(size(s%strike))

        market_vol = cfm_black_vol(s%side, s%price, s%forward, s%strike, s%maturity, s%discount)
        call cfm_price_strip(m, s%maturity, s%forward, s%discount, s%side, s%strike, pr, st)
        where (st /= qf_ok) pr = ieee_value(0.0_dp, ieee_quiet_nan)
        model_vol = cfm_black_vol(s%side, pr, s%forward, s%strike, s%maturity, s%discount)
    end subroutine cfm_slice_vols

    ! Levenberg-Marquardt on implied-volatility residuals. start, lo, hi hold
    ! the first cfm_count(family) parameters; lo == hi holds a parameter. A
    ! quote with no market volatility is ignored; a model price with none is
    ! a residual of 1.
    function cfm_calibrate(family, slices, start, lo, hi, limit) result(out)
        integer, intent(in) :: family
        type(cfm_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: start(:), lo(:), hi(:)
        integer, intent(in) :: limit
        type(cfm_fit_result) :: out
        integer, allocatable :: free(:)
        real(dp), allocatable :: z(:), r(:), rt(:), jac(:, :), a(:, :), g(:), step(:), zt(:), mvol(:)
        real(dp) :: cost, tcost, mu, h
        integer :: n, nf, nr, it, k, info, o, q, ns
        logical :: ok

        n = cfm_count(family)
        out%status = qf_invalid
        out%model%family = family
        if (n == 0 .or. size(start) /= n .or. size(lo) /= n .or. size(hi) /= n) return
        out%model%p(1:n) = start
        if (any(lo > hi) .or. any(start < lo) .or. any(start > hi)) return
        free = pack([(k, k = 1, n)], hi > lo)
        nf = size(free)
        nr = sum([(size(slices(k)%strike), k = 1, size(slices))])
        if (nr < max(nf, 1)) return
        allocate(mvol(nr))
        o = 0
        do q = 1, size(slices)
            ns = size(slices(q)%strike)
            mvol(o+1:o+ns) = cfm_black_vol(slices(q)%side, slices(q)%price, slices(q)%forward, slices(q)%strike, &
                slices(q)%maturity, slices(q)%discount)
            o = o + ns
        end do
        allocate(r(nr), rt(nr), jac(nr, nf), a(nf, nf), g(nf), step(nf))
        z = [(logit(start(free(k)), lo(free(k)), hi(free(k))), k = 1, nf)]
        call residuals(z, r, ok)
        if (.not. ok) return
        cost = sum(r*r)
        tcost = cost
        mu = 1.0e-3_dp
        do it = 1, limit
            out%iterations = it
            if (nf == 0) exit
            h = 1.0e-6_dp
            do k = 1, nf
                zt = z
                zt(k) = zt(k) + h
                call residuals(zt, rt, ok)
                if (.not. ok) then
                    zt(k) = z(k) - h
                    call residuals(zt, rt, ok)
                    if (.not. ok) return
                    jac(:, k) = (r - rt)/h
                else
                    jac(:, k) = (rt - r)/h
                end if
            end do
            g = matmul(transpose(jac), r)
            do
                a = matmul(transpose(jac), jac)
                do k = 1, nf
                    a(k, k) = a(k, k)*(1 + mu) + 1.0e-12_dp
                end do
                call solve(a, -g, step, info)
                if (info == 0) then
                    zt = z + step
                    call residuals(zt, rt, ok)
                    if (ok) then
                        tcost = sum(rt*rt)
                        if (tcost < cost) exit
                    end if
                end if
                mu = mu*10
                if (mu > 1.0e10_dp) exit
            end do
            if (mu > 1.0e10_dp) exit
            z = zt
            r = rt
            if (cost - tcost < 1.0e-12_dp*(1 + cost) .and. maxval(abs(step)) < 1.0e-8_dp) then
                cost = tcost
                exit
            end if
            cost = tcost
            mu = max(mu/10, 1.0e-12_dp)
        end do
        out%model%p(1:n) = params(z)
        out%used = count(ieee_is_finite(mvol))
        out%rmse_vol = sqrt(cost/max(out%used, 1))
        out%status = qf_ok
    contains
        pure real(dp) function logit(x, l, u)
            real(dp), intent(in) :: x, l, u
            real(dp) :: p

            p = min(max((x - l)/(u - l), 1.0e-9_dp), 1 - 1.0e-9_dp)
            logit = log(p/(1 - p))
        end function logit

        pure function params(zz) result(v)
            real(dp), intent(in) :: zz(:)
            real(dp) :: v(n)
            integer :: j

            v = start
            do j = 1, nf
                v(free(j)) = lo(free(j)) + (hi(free(j)) - lo(free(j)))/(1 + exp(-zz(j)))
            end do
        end function params

        subroutine residuals(zz, res, good)
            real(dp), intent(in) :: zz(:)
            real(dp), intent(out) :: res(:)
            logical, intent(out) :: good
            type(cfm_model) :: m
            real(dp), allocatable :: pr(:), pv(:)
            integer, allocatable :: st(:)
            integer :: j, off, ln

            good = .false.
            res = 0
            m%family = family
            m%p(1:n) = params(zz)
            if (.not. cfm_valid(m)) return
            off = 0
            do j = 1, size(slices)
                associate(s => slices(j))
                    ln = size(s%strike)
                    allocate(pr(ln), pv(ln), st(ln))
                    call cfm_price_strip(m, s%maturity, s%forward, s%discount, s%side, s%strike, pr, st, 1.0e-10_dp)
                    where (st /= qf_ok) pr = ieee_value(0.0_dp, ieee_quiet_nan)
                    pv = cfm_black_vol(s%side, pr, s%forward, s%strike, s%maturity, s%discount)
                    where (ieee_is_finite(mvol(off+1:off+ln)) .and. ieee_is_finite(pv))
                        res(off+1:off+ln) = pv - mvol(off+1:off+ln)
                    elsewhere (ieee_is_finite(mvol(off+1:off+ln)))
                        res(off+1:off+ln) = 1
                    end where
                    off = off + ln
                    deallocate(pr, pv, st)
                end associate
            end do
            good = .true.
        end subroutine residuals

        pure subroutine solve(mat, b, x, flag)
            real(dp), intent(in) :: mat(:, :), b(:)
            real(dp), intent(out) :: x(:)
            integer, intent(out) :: flag
            real(dp) :: w(size(b), size(b) + 1), t(size(b) + 1)
            integer :: i, j, piv, m

            m = size(b)
            w(:, 1:m) = mat
            w(:, m+1) = b
            flag = 0
            do i = 1, m
                piv = maxloc(abs(w(i:, i)), 1) + i - 1
                if (abs(w(piv, i)) < 1.0e-300_dp) then
                    flag = 1
                    x = 0
                    return
                end if
                t = w(i, :)
                w(i, :) = w(piv, :)
                w(piv, :) = t
                do j = i + 1, m
                    w(j, :) = w(j, :) - w(j, i)/w(i, i)*w(i, :)
                end do
            end do
            do i = m, 1, -1
                x(i) = (w(i, m+1) - sum(w(i, i+1:m)*x(i+1:m)))/w(i, i)
            end do
        end subroutine solve
    end function cfm_calibrate
end module qf_cf_models

! VIX futures: model-free replication from the SPX forward variance and VIX
! options (Carr-Wu; Hulsbusch-Kraftschik, Theorem 1), the classical Jensen upper
! bound, and under Heston (the SPX variance model) the futures price
! E[sqrt(a v_T + b)] by Laplace-transform quadrature and VIX option prices by
! quadrature against the noncentral chi-square law of v_T.
module qf_vix_futures
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_outside_bounds, qf_no_convergence, qf_call, qf_put
    use qf_heston, only: heston_parameters
    use qf_vix, only: vix_term_30d
    implicit none
    private
    real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp

    type, public :: vix_futures_result
        real(dp) :: price            ! VIX futures price, index points
        real(dp) :: upper_bound      ! 100 sqrt(forward variance)
        real(dp) :: vix_variance     ! convexity correction Var(VIX_T), points^2
        real(dp) :: parity_forward   ! K + exp(rT)(C - P) at the ATM VIX strike
        real(dp) :: split_strike     ! strike K* dividing puts from calls
        real(dp) :: strip_sum        ! sum of dK Q(K), discounted premiums
        integer :: status
    end type vix_futures_result

    type, public :: heston_vix_future_result
        real(dp) :: price            ! E[VIX_T], index points
        real(dp) :: expected_square  ! E[VIX_T^2], points^2
        real(dp) :: vix_variance     ! expected_square - price^2
        real(dp) :: estimated_error  ! quadrature error estimate, points
        integer :: status
    end type heston_vix_future_result

    type, public :: heston_vix_option_result
        real(dp) :: price            ! present value, index points
        real(dp) :: futures          ! E[VIX_T] for the same expiry, index points
        real(dp) :: estimated_error  ! quadrature error estimate of price
        integer :: status
    end type heston_vix_option_result

    public :: vix_forward_variance, vix_futures_replication
    public :: heston_vix_future, cir_expected_sqrt
    public :: heston_vix_option, heston_vix_option_strip, cir_option_sqrt, noncentral_chi2_density
contains
    ! Annualized forward variance between t1 and t2 from total variances.
    pure elemental function vix_forward_variance(t1, variance1, t2, variance2) result(v)
        real(dp), intent(in) :: t1, variance1, t2, variance2
        real(dp) :: v

        v = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. (t1 >= 0.0_dp .and. t2 > t1)) return
        v = (t2*variance2 - t1*variance1)/(t2 - t1)
    end function vix_forward_variance

    ! F^2 = 1e4 * forward_variance - Var(VIX_T), with
    ! Var(VIX_T) = 2 exp(rT) [int_0^K* P dK + int_K*^inf C dK] - (F - K*)^2
    ! by put-call parity on VIX options (European, on the same settlement value).
    ! Solving for F gives F = (1e4 fv - 2 exp(rT) S + K*^2) / (2 K*).
    ! Strikes strictly increase; premiums are present values in index points.
    pure function vix_futures_replication(forward_variance, maturity, rate, strike, call, put) result(out)
        real(dp), intent(in) :: forward_variance, maturity, rate, strike(:), call(:), put(:)
        type(vix_futures_result) :: out
        real(dp) :: nan, growth, best, diff, tol, dk, q, ex2
        integer :: n, i, atm, is

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = vix_futures_result(nan, nan, nan, nan, nan, nan, qf_invalid)
        n = size(strike)
        if (n < 2 .or. size(call) /= n .or. size(put) /= n) return
        if (.not. all(ieee_is_finite([forward_variance, maturity, rate]))) return
        if (forward_variance < 0.0_dp .or. forward_variance > 1.0e6_dp) return
        if (maturity < 0.0_dp .or. maturity > 1.0e4_dp .or. abs(rate*maturity) > 50.0_dp) return
        if (.not. all(ieee_is_finite(strike)) .or. .not. all(ieee_is_finite(call)) .or. &
            .not. all(ieee_is_finite(put))) return
        if (any(strike <= 0.0_dp) .or. any(strike > 1.0e100_dp)) return
        if (any(strike(2:) <= strike(:n-1))) return
        if (any(call < 0.0_dp) .or. any(put < 0.0_dp) .or. any(call > 1.0e100_dp) .or. any(put > 1.0e100_dp)) return

        growth = exp(rate*maturity)
        ex2 = 1.0e4_dp*forward_variance
        out%upper_bound = sqrt(ex2)
        ! ATM: smallest |C - P|, ties to the lowest strike (as in qf_vix).
        atm = 1
        best = abs(call(1) - put(1))
        do i = 2, n
            diff = abs(call(i) - put(i))
            tol = 16*epsilon(1.0_dp)*max(call(i), put(i), call(atm), put(atm))
            if (diff < best - tol) then
                best = diff
                atm = i
            end if
        end do
        out%parity_forward = strike(atm) + growth*(call(atm) - put(atm))
        is = 1
        do i = 1, n
            if (strike(i) <= out%parity_forward) is = i
        end do
        out%split_strike = strike(is)

        ! Cboe-style strike intervals over the supplied grid.
        out%strip_sum = 0.0_dp
        do i = 1, n
            if (i == 1) then
                dk = strike(2) - strike(1)
            else if (i == n) then
                dk = strike(n) - strike(n-1)
            else
                dk = 0.5_dp*(strike(i+1) - strike(i-1))
            end if
            if (i < is) then
                q = put(i)
            else if (i > is) then
                q = call(i)
            else
                q = 0.5_dp*(put(i) + call(i))
            end if
            out%strip_sum = out%strip_sum + dk*q
        end do
        out%price = (ex2 - 2.0_dp*growth*out%strip_sum + out%split_strike**2)/(2.0_dp*out%split_strike)
        out%vix_variance = 2.0_dp*growth*out%strip_sum - (out%price - out%split_strike)**2
        out%status = qf_ok
        if (out%vix_variance < 0.0_dp .or. out%price < 0.0_dp) out%status = qf_outside_bounds
    end function vix_futures_replication

    ! Heston VIX futures price for expiry t and VIX horizon tau (default 30 days):
    ! VIX_t^2 = a v_t + b with a = (1 - exp(-kappa tau))/(kappa tau), b = theta (1 - a).
    ! Continuous monitoring, no jumps; rho does not enter.
    pure function heston_vix_future(model, maturity, horizon) result(out)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(heston_vix_future_result) :: out
        real(dp) :: tau, a, b, mean_v, es, err
        integer :: status
        logical :: ok

        out = heston_vix_future_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        call vix_affine(model, tau, a, b, ok)
        if (.not. ok) return
        call cir_expected_sqrt(model, maturity, a, b, es, mean_v, err, status)
        if (status /= qf_ok) return
        out%price = 100.0_dp*es
        out%expected_square = 1.0e4_dp*(a*mean_v + b)
        out%vix_variance = max(out%expected_square - out%price**2, 0.0_dp)
        out%estimated_error = 100.0_dp*err
        out%status = qf_ok
    end function heston_vix_future

    ! E[sqrt(alpha v_t + beta)] for the CIR variance of a Heston model, alpha, beta >= 0.
    ! sqrt(z) = pi^(-1/2) int_0^inf (1 - exp(-u^2 z)) / u^2 du, so
    ! E sqrt(Z) = pi^(-1/2) int_0^inf (1 - L(u^2)) / u^2 du with the CIR Laplace
    ! transform L(s) = exp(-s beta) (1 + 2 c alpha s)^(-2 kappa theta / sigma^2)
    !                 * exp(-s alpha m / (1 + 2 c alpha s)),
    ! m = v0 exp(-kappa t), c = sigma^2 (1 - exp(-kappa t)) / (4 kappa).
    ! u = u0 t/(1-t) maps to (0,1), integrated by tanh-sinh quadrature.
    pure subroutine cir_expected_sqrt(model, maturity, alpha, beta, value, mean_v, estimated_error, status)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, alpha, beta
        real(dp), intent(out) :: value, mean_v, estimated_error
        integer, intent(out) :: status
        real(dp) :: m, c, decay, ez, u0, h, total, previous
        integer :: level, j, jmax

        value = ieee_value(0.0_dp, ieee_quiet_nan)
        mean_v = value
        estimated_error = value
        status = qf_invalid
        if (.not. all(ieee_is_finite([model%v0, model%kappa, model%theta, model%sigma, maturity, alpha, beta]))) return
        if (model%v0 < 0.0_dp .or. model%kappa < 0.0_dp .or. model%theta < 0.0_dp .or. model%sigma < 0.0_dp) return
        if (maturity < 0.0_dp .or. maturity > 1.0e3_dp .or. alpha < 0.0_dp .or. beta < 0.0_dp) return
        if (model%v0 > 1.0e6_dp .or. model%theta > 1.0e6_dp .or. model%sigma > 1.0e3_dp .or. model%kappa > 1.0e6_dp) return

        decay = exp(-model%kappa*maturity)
        m = model%v0*decay
        if (model%kappa*maturity < 1.0e-8_dp) then
            c = 0.25_dp*model%sigma**2*maturity*(1.0_dp - 0.5_dp*model%kappa*maturity)
        else
            c = -0.25_dp*model%sigma**2*expm1_(-model%kappa*maturity)/model%kappa
        end if
        mean_v = m + model%theta*(1.0_dp - decay)
        ez = alpha*mean_v + beta
        status = qf_ok
        if (ez == 0.0_dp) then
            value = 0.0_dp
            estimated_error = 0.0_dp
            return
        end if
        if (c*alpha == 0.0_dp) then          ! deterministic variance
            value = sqrt(ez)
            estimated_error = 0.0_dp
            return
        end if

        ! Tanh-sinh on (0,1): x = 1/(1+exp(-pi sinh k)), 1-x = 1/(1+exp(pi sinh k)).
        ! Nested levels: each halves h and adds only the odd multiples of h.
        u0 = 1.0_dp/sqrt(ez)
        h = 0.5_dp
        jmax = ceiling(4.0_dp/h)
        total = 0.0_dp
        do j = -jmax, jmax
            total = total + weighted(j*h)
        end do
        total = h*total
        previous = huge(1.0_dp)
        do level = 2, 10
            previous = total
            h = 0.5_dp*h
            jmax = ceiling(4.0_dp/h)
            total = 0.0_dp
            do j = -jmax, jmax
                if (mod(j, 2) == 0) cycle
                total = total + weighted(j*h)
            end do
            total = 0.5_dp*previous + h*total
            if (level > 2 .and. abs(total - previous) <= 1.0e-13_dp*abs(total)) exit
        end do
        value = total/sqrt(pi)
        estimated_error = abs(total - previous)/sqrt(pi)
    contains
        ! Integrand times dx/dk at tanh-sinh abscissa kk (without the factor h).
        pure real(dp) function weighted(kk)
            real(dp), intent(in) :: kk
            real(dp) :: sh, ch, e, x, xc

            weighted = 0.0_dp
            sh = sinh(kk)
            ch = cosh(kk)
            e = exp(-pi*abs(sh))
            if (sh >= 0.0_dp) then
                xc = e/(1.0_dp + e)
                x = 1.0_dp/(1.0_dp + e)
            else
                x = e/(1.0_dp + e)
                xc = 1.0_dp/(1.0_dp + e)
            end if
            if (x <= 0.0_dp .or. xc <= 0.0_dp) return
            weighted = pi*ch*x*xc*integrand(x, xc)
        end function weighted

        ! (1 - L(u^2)) du/dx / u^2 with u = u0 x/(1-x): equals (1 - L)/(u0 x^2).
        pure real(dp) function integrand(x, xc)
            real(dp), intent(in) :: x, xc
            real(dp) :: s, y, log_l

            s = (u0*x/xc)**2
            y = 2.0_dp*c*alpha*s
            log_l = -s*beta - s*alpha*m/(1.0_dp + y)
            if (model%theta > 0.0_dp .and. model%kappa > 0.0_dp) &
                log_l = log_l - 2.0_dp*model%kappa*model%theta/model%sigma**2*log1p_(y)
            integrand = -expm1_(log_l)/(u0*x*x)
        end function integrand
    end subroutine cir_expected_sqrt

    ! VIX_T^2 = a v_T + b (annualized decimal) under Heston for horizon tau.
    pure subroutine vix_affine(model, tau, a, b, ok)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: tau
        real(dp), intent(out) :: a, b
        logical, intent(out) :: ok
        real(dp) :: x

        ok = .false.
        a = 0.0_dp
        b = 0.0_dp
        if (.not. all(ieee_is_finite([tau, model%kappa, model%theta]))) return
        if (tau <= 0.0_dp .or. tau > 1.0e3_dp .or. model%kappa < 0.0_dp .or. model%theta < 0.0_dp) return
        x = model%kappa*tau
        if (x < 1.0e-8_dp) then
            a = 1.0_dp - 0.5_dp*x
        else
            a = -expm1_(-x)/x
        end if
        b = model%theta*(1.0_dp - a)
        ok = .true.
    end subroutine vix_affine

    ! European VIX option under Heston as the SPX model: present value of
    ! (side)(VIX_T - K)^+ with VIX_T = 100 sqrt(a v_T + b). rho does not enter.
    ! Not to be confused with qf_vix_options' vix_option_heston, which puts
    ! Heston dynamics on the VIX future itself.
    pure elemental function heston_vix_option(side, model, strike, maturity, rate, horizon) result(out)
        integer, intent(in) :: side
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: strike, maturity, rate
        real(dp), intent(in), optional :: horizon
        type(heston_vix_option_result) :: out
        type(heston_vix_future_result) :: fut
        real(dp) :: tau, a, b, value, err
        integer :: status
        logical :: ok

        out = heston_vix_option_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([strike, rate, maturity]))) return
        if (strike <= 0.0_dp .or. strike > 1.0e6_dp .or. abs(rate*maturity) > 40.0_dp) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        call vix_affine(model, tau, a, b, ok)
        if (.not. ok) return
        fut = heston_vix_future(model, maturity, tau)
        if (fut%status /= qf_ok) return
        out%futures = fut%price
        call cir_option_sqrt(side, model, maturity, a, b, strike/100.0_dp, value, err, status)
        out%status = status
        if (status /= qf_ok) return
        out%price = 100.0_dp*exp(-rate*maturity)*value
        out%estimated_error = 100.0_dp*exp(-rate*maturity)*err
    end function heston_vix_option

    ! One expiry's VIX options under Heston (SPX model), mixed sides: the futures
    ! price and the VIX_T^2 coefficients are computed once for the whole strip.
    pure subroutine heston_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(heston_vix_option_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        type(heston_vix_future_result) :: fut
        real(dp) :: tau, a, b, value, err, df, nan
        integer :: i, status
        logical :: ok

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = heston_vix_option_result(nan, nan, nan, qf_invalid)
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) return
        if (.not. all(ieee_is_finite([rate, maturity]))) return
        if (abs(rate*maturity) > 40.0_dp) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        call vix_affine(model, tau, a, b, ok)
        if (.not. ok) return
        fut = heston_vix_future(model, maturity, tau)
        if (fut%status /= qf_ok) return
        df = exp(-rate*maturity)
        do i = 1, size(strike)
            if (side(i) /= qf_call .and. side(i) /= qf_put) cycle
            if (.not. ieee_is_finite(strike(i)) .or. strike(i) <= 0.0_dp .or. strike(i) > 1.0e6_dp) cycle
            out(i)%futures = fut%price
            call cir_option_sqrt(side(i), model, maturity, a, b, strike(i)/100.0_dp, value, err, status)
            out(i)%status = status
            if (status /= qf_ok) cycle
            out(i)%price = 100.0_dp*df*value
            out(i)%estimated_error = 100.0_dp*df*err
        end do
    end subroutine heston_vix_option_strip

    ! Density at x > 0 of the noncentral chi-square with 2 half_d degrees of
    ! freedom and noncentrality 2 mu, as a Poisson(mu) mixture of chi-square
    ! (2 half_d + 2j) densities. The series is summed outward from its largest
    ! term by the ratio mu x / (2 (j+1) (half_d + j)), so it costs one exp and
    ! two log-gamma calls however many terms it needs. With half_d = 0 the j = 0
    ! term is an atom at zero of mass exp(-mu), which is excluded here.
    pure elemental real(dp) function noncentral_chi2_density(x, half_d, mu) result(density)
        real(dp), intent(in) :: x, half_d, mu
        real(dp) :: lx, log_top, s, r, q
        integer :: j, jtop, jmin

        density = 0.0_dp
        if (.not. (x > 0.0_dp) .or. half_d < 0.0_dp .or. mu < 0.0_dp) return
        jmin = 0
        if (half_d == 0.0_dp) jmin = 1
        if (jmin == 1 .and. mu == 0.0_dp) return
        lx = log(x)
        if (mu > 0.0_dp) then
            q = half_d - 1.0_dp
            jtop = max(jmin, floor(0.5_dp*(-q + sqrt(q*q + 2.0_dp*mu*x))))
            log_top = -mu + jtop*log(mu) - log_gamma(jtop + 1.0_dp)
        else
            jtop = 0
            log_top = 0.0_dp
        end if
        log_top = log_top + (half_d + jtop - 1.0_dp)*lx - 0.5_dp*x - (half_d + jtop)*log(2.0_dp) &
            - log_gamma(half_d + jtop)
        if (log_top < -745.0_dp) return
        s = 1.0_dp
        if (mu > 0.0_dp) then
            r = 1.0_dp
            j = jtop
            do
                r = r*mu*x/(2.0_dp*(j + 1)*(half_d + j))
                s = s + r
                j = j + 1
                if (r <= 1.0e-17_dp*s) exit
            end do
            r = 1.0_dp
            do j = jtop - 1, jmin, -1
                r = r*(2.0_dp*(j + 1)*(half_d + j))/(mu*x)
                s = s + r
                if (r <= 1.0e-17_dp*s) exit
            end do
        end if
        density = exp(log_top)*s
    end function noncentral_chi2_density

    ! E[(side)(sqrt(alpha v_t + beta) - k)^+] for the Heston CIR variance.
    ! v_t = c X, X noncentral chi-square with d = 4 kappa theta / sigma^2 degrees
    ! of freedom and noncentrality 2 mu, mu = v0 exp(-kappa t) / (2c); its density
    ! is the Poisson(mu) mixture of chi-square(d + 2j) densities. Calls integrate
    ! over (x*, inf), puts over (0, x*), x* = max(0, (k^2 - beta)/alpha)/c, by
    ! tanh-sinh quadrature, which absorbs the x^(d/2 - 1) singularity when d < 2.
    ! With kappa theta = 0 the j = 0 term is an atom at x = 0. tolerance
    ! (relative, default 1e-12, with an absolute floor of 1e-15 of
    ! max(k, sqrt(alpha E v + beta))) stops the refinement.
    pure subroutine cir_option_sqrt(side, model, maturity, alpha, beta, k, value, estimated_error, status, tolerance)
        integer, intent(in) :: side
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, alpha, beta, k
        real(dp), intent(out) :: value, estimated_error
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        real(dp) :: m, c, decay, mean_v, mu, half_d, xstar, scale, h, total, previous, p, tol, floor_abs
        integer :: level, i, imax

        value = ieee_value(0.0_dp, ieee_quiet_nan)
        estimated_error = value
        status = qf_invalid
        tol = 1.0e-12_dp
        if (present(tolerance)) tol = tolerance
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. (tol >= 1.0e-14_dp .and. tol <= 1.0e-3_dp)) return
        if (.not. all(ieee_is_finite([model%v0, model%kappa, model%theta, model%sigma, maturity, alpha, beta, k]))) return
        if (model%v0 < 0.0_dp .or. model%kappa < 0.0_dp .or. model%theta < 0.0_dp .or. model%sigma < 0.0_dp) return
        if (maturity < 0.0_dp .or. maturity > 1.0e3_dp .or. alpha < 0.0_dp .or. beta < 0.0_dp .or. k < 0.0_dp) return
        if (model%v0 > 1.0e6_dp .or. model%theta > 1.0e6_dp .or. model%sigma > 1.0e3_dp .or. model%kappa > 1.0e6_dp) return

        decay = exp(-model%kappa*maturity)
        m = model%v0*decay
        if (model%kappa*maturity < 1.0e-8_dp) then
            c = 0.25_dp*model%sigma**2*maturity*(1.0_dp - 0.5_dp*model%kappa*maturity)
        else
            c = -0.25_dp*model%sigma**2*expm1_(-model%kappa*maturity)/model%kappa
        end if
        mean_v = m + model%theta*(1.0_dp - decay)
        status = qf_ok
        estimated_error = 0.0_dp
        if (c*alpha == 0.0_dp) then          ! deterministic variance
            value = max(side*(sqrt(alpha*mean_v + beta) - k), 0.0_dp)
            return
        end if

        half_d = 0.0_dp
        if (model%kappa > 0.0_dp .and. model%theta > 0.0_dp) half_d = 2.0_dp*model%kappa*model%theta/model%sigma**2
        mu = 0.5_dp*m/c
        if (mu > 1.0e7_dp) then
            status = qf_no_convergence
            return
        end if
        xstar = max(0.0_dp, (k*k - beta)/alpha)/c
        ! Absolute floor: a deep out-of-the-money value of ~1e-14 has no
        ! relative accuracy left (x* comes from k^2 - beta).
        floor_abs = 1.0e-15_dp*max(k, sqrt(alpha*mean_v + beta))
        value = 0.0_dp
        ! Atom at zero when kappa theta = 0: weight exp(-mu), payoff at x = 0.
        if (half_d == 0.0_dp) value = exp(-mu)*max(side*(sqrt(beta) - k), 0.0_dp)
        if (side == qf_put .and. xstar == 0.0_dp) return
        if (half_d == 0.0_dp .and. mu == 0.0_dp) return     ! all mass in the atom
        scale = sqrt(4.0_dp*half_d + 8.0_dp*mu) + 2.0_dp
        ! Near x = 0 the j = 0 density behaves like x^(half_d - 1). When the range
        ! starts at 0 and half_d < 1, integrate in y with x = y^p, p = 1/half_d,
        ! so x^(half_d - 1) dx = p dy has no singularity.
        p = 1.0_dp
        if (half_d > 0.0_dp .and. half_d < 1.0_dp .and. (side == qf_put .or. xstar == 0.0_dp)) p = 1.0_dp/half_d

        ! Nested tanh-sinh: each level halves h and adds only the odd nodes.
        h = 0.5_dp
        imax = ceiling(4.0_dp/h)
        total = 0.0_dp
        do i = -imax, imax
            total = total + node(i*h)
        end do
        total = h*total
        previous = huge(1.0_dp)
        do level = 2, 10
            previous = total
            h = 0.5_dp*h
            imax = ceiling(4.0_dp/h)
            total = 0.0_dp
            do i = -imax, imax              ! only the new, odd multiples of h
                if (mod(i, 2) == 0) cycle
                total = total + node(i*h)
            end do
            total = 0.5_dp*previous + h*total
            if (abs(total - previous) <= max(tol*abs(total), floor_abs)) exit
        end do
        value = value + total
        estimated_error = abs(total - previous)
        if (level > 10) status = qf_no_convergence
    contains
        ! Weighted integrand at tanh-sinh abscissa kk (without the factor h).
        pure real(dp) function node(kk)
            real(dp), intent(in) :: kk
            real(dp) :: sh, ch, e, u, uc, w, x, y, dxdu

            node = 0.0_dp
            sh = sinh(kk)
            ch = cosh(kk)
            e = exp(-pi*abs(sh))
            if (sh >= 0.0_dp) then
                uc = e/(1.0_dp + e)
                u = 1.0_dp/(1.0_dp + e)
            else
                u = e/(1.0_dp + e)
                uc = 1.0_dp/(1.0_dp + e)
            end if
            if (u <= 0.0_dp .or. uc <= 0.0_dp) return
            w = pi*ch*u*uc
            if (side == qf_call .and. xstar > 0.0_dp) then
                x = xstar + scale*u/uc
                dxdu = scale/(uc*uc)
            else
                if (side == qf_call) then      ! y over (0, inf)
                    y = scale**(1.0_dp/p)*u/uc
                    dxdu = scale**(1.0_dp/p)/(uc*uc)
                else                           ! y over (0, xstar^(1/p))
                    y = xstar**(1.0_dp/p)*u
                    dxdu = xstar**(1.0_dp/p)
                end if
                x = y**p
                dxdu = dxdu*p*y**(p - 1.0_dp)
            end if
            if (x <= 0.0_dp .or. .not. ieee_is_finite(x*dxdu)) return
            node = w*dxdu*max(side*(sqrt(alpha*c*x + beta) - k), 0.0_dp)*noncentral_chi2_density(x, half_d, mu)
        end function node

    end subroutine cir_option_sqrt

    ! Kahan's accurate log(1+y) and exp(x)-1.
    pure elemental real(dp) function log1p_(y)
        real(dp), intent(in) :: y
        real(dp) :: u

        u = 1.0_dp + y
        if (u == 1.0_dp) then
            log1p_ = y
        else
            log1p_ = log(u)*y/(u - 1.0_dp)
        end if
    end function log1p_

    pure elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x
        real(dp) :: u

        u = exp(x)
        if (u == 1.0_dp) then
            expm1_ = x
        else if (u - 1.0_dp == -1.0_dp) then
            expm1_ = -1.0_dp
        else
            expm1_ = (u - 1.0_dp)*x/log(u)
        end if
    end function expm1_
end module qf_vix_futures

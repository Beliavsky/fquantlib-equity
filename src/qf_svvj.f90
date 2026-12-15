! Heston with jumps in the variance (SVVJ; Duffie, Pan and Singleton 2000,
! Sepp 2008 for VIX):
!   dS/S = (r - q) dt + sqrt(v) dW1,
!   dv = kappa (theta - v) dt + sigma sqrt(v) dW2 + dJ,   d<W1, W2> = rho dt,
! J compound Poisson with rate lambda and exponential jumps of mean eta.
! v jumps up only, so the long-run mean is theta + lambda eta/kappa and the
! VIX can spike without a large sigma. lambda = 0 is Heston.
!
! SVCJ (correlated jumps). With mu_j, rho_j or delta_j nonzero, every variance
! jump Z comes with a log-price jump N(mu_j + rho_j Z, delta_j^2), compensated
! in the drift. All three default to 0 (SVVJ). eta = 0 with price jumps is
! Bates (Heston with Merton jumps).
!
! SPX options. The model is affine: ln phi = A + B v0 + lambda int_0^T
! [1/(1 - eta B(s)) - 1] ds with Heston's A and B. With B(s) = c0 (1 - y)/(1 - g y),
! y = exp(-d s), the jump integral is
!   (eta c0/p) [T - (1 - y_T)/d L(z)],   p = 1 - eta c0,  q = g - eta c0,
!   z = q (1 - y_T)/(1 - g),  L(z) = ln(1 + z)/z,
! and 1 + z = (1 - eta B_T)(1 - g y_T)/(1 - g), which gives L's branch.
! With price jumps the integrand is a/(1 - eta (r + B)) - 1, a = exp(i u mu_j -
! u^2 delta_j^2/2), r = i u rho_j: the same integral with the complex
! eta' = eta/(1 - eta r), times a/(1 - eta r), minus i u lambda mbar T for the
! compensator mbar = E[exp(J)] - 1 = exp(mu_j + delta_j^2/2)/(1 - eta rho_j) - 1.
!
! VIX. E[v_s | v_T] = theta' + (v_T - theta') exp(-kappa (s - T)), theta' = theta
! + lambda eta/kappa, so VIX_T^2 = alpha v_T + beta as under Heston with theta'.
! Price jumps add 2 lambda E[exp(J) - 1 - J] to beta (the log contract).
! v_T = X + Y in law, X the jump-free Heston variance (noncentral chi-square)
! and Y independent: by the branching property of CIR each jump starts a
! zero-drift CIR of its own. Its Laplace transform is
!   E exp(-s Y) = ((1 + m s)/(1 + eta s))^nu,  m = 2c + eta w, w = exp(-kappa T),
!   c = sigma^2 (1 - w)/(4 kappa),  nu = lambda eta/(kappa (eta - sigma^2/(2 kappa))),
! an atom p0 = (m/eta)^nu at 0 plus the density
!   f(y) = p0 nu c' exp(-y/eta) M(1 - nu, 2, -c' y),   c' = 1/m - 1/eta,
! M Kummer's function (inverse Laplace transform of ((s + a)/(s + b))^nu).
! A VIX option is then p0 H(0) + int f(y) H(y) dy with H(y) the Heston VIX
! option with beta + alpha y in place of beta.
module qf_svvj
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_expired, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_heston, only: heston_parameters
    use qf_vix_futures, only: cir_option_sqrt
    implicit none
    private
    real(dp), parameter :: pi = acos(-1.0_dp)
    complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)

    type, public :: svvj_parameters
        real(dp) :: v0, kappa, theta, sigma, rho
        real(dp) :: lambda               ! jump rate, per year
        real(dp) :: eta                  ! mean jump in variance
        real(dp) :: mu_j = 0             ! SVCJ: log-price jump N(mu_j + rho_j Z, delta_j^2)
        real(dp) :: rho_j = 0            ! given the variance jump Z
        real(dp) :: delta_j = 0
    end type svvj_parameters

    type, public :: svvj_result
        real(dp) :: price, estimated_error
        integer :: status, evaluations
    end type svvj_result

    type, public :: svvj_vix_future_result
        real(dp) :: price            ! E[VIX_T], index points
        real(dp) :: expected_square  ! E[VIX_T^2], points^2
        real(dp) :: vix_variance     ! expected_square - price^2
        real(dp) :: estimated_error  ! quadrature error estimate, points
        integer :: status
    end type svvj_vix_future_result

    type, public :: svvj_vix_option_result
        real(dp) :: price            ! present value, index points
        real(dp) :: futures          ! E[VIX_T] for the same expiry, index points
        real(dp) :: estimated_error  ! quadrature error estimate of price
        integer :: status
    end type svvj_vix_option_result

    ! The jump part Y of v_T at one maturity.
    type :: jump_law
        real(dp) :: log_atom = 0     ! ln P(Y = 0)
        real(dp) :: rate = 0         ! nu c' = lambda (1 - w)/(kappa m), f(0+) = p0 rate
        real(dp) :: abs_c = 0        ! |c'|
        real(dp) :: decay = 0        ! 1/min(m, eta)
        real(dp) :: mean = 0, sd = 0
        logical :: none = .true.     ! lambda eta = 0
    end type jump_law

    public :: svvj_valid, svvj_heston, svvj_cf, svvj_price, svvj_price_strip
    public :: svvj_variance_laplace, svvj_jump_atom, svvj_jump_density
    public :: svvj_vix_future, svvj_vix_option, svvj_vix_option_strip
contains
    ! v0, kappa, theta, sigma > 0, |rho| <= 1, lambda, eta >= 0. No Feller
    ! condition: v reaches 0 below it and the pricers handle that. Price jumps:
    ! |mu_j| <= 1, 0 <= delta_j <= 1, |rho_j| <= 10 and eta rho_j < 1 (so
    ! E[exp(J)] is finite).
    pure elemental logical function svvj_valid(model) result(ok)
        type(svvj_parameters), intent(in) :: model

        ok = all(ieee_is_finite([model%v0, model%kappa, model%theta, model%sigma, model%rho, model%lambda, &
            model%eta, model%mu_j, model%rho_j, model%delta_j]))
        if (.not. ok) return
        ok = model%v0 > 0 .and. model%v0 <= 100 .and. model%kappa > 0 .and. model%kappa <= 1.0e4_dp .and. &
            model%theta > 0 .and. model%theta <= 100 .and. model%sigma > 0 .and. model%sigma <= 100 .and. &
            abs(model%rho) <= 1 .and. model%lambda >= 0 .and. model%lambda <= 1.0e3_dp .and. &
            model%eta >= 0 .and. model%eta <= 100 .and. abs(model%mu_j) <= 1 .and. model%delta_j >= 0 .and. &
            model%delta_j <= 1 .and. abs(model%rho_j) <= 10 .and. model%eta*model%rho_j < 1
    end function svvj_valid

    ! The diffusion part as Heston parameters.
    pure elemental type(heston_parameters) function svvj_heston(model) result(h)
        type(svvj_parameters), intent(in) :: model

        h = heston_parameters(model%v0, model%kappa, model%theta, model%sigma, model%rho)
    end function svvj_heston

    ! E[exp(i u ln(S_T/F_T))] for complex u with Im u in [-1, 0].
    pure elemental subroutine svvj_cf(u, model, maturity, value, status)
        complex(dp), intent(in) :: u
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        complex(dp), intent(out) :: value
        integer, intent(out) :: status
        complex(dp) :: xi, d, g, y, c0, bt, one_y, ratio, lg, jump, p, q, z, el, wv, jr, den, ae, ee, vint
        real(dp) :: t, s2, mbar

        value = cmplx(ieee_value(0.0_dp, ieee_quiet_nan), 0.0_dp, dp)
        status = qf_invalid
        if (.not. svvj_valid(model)) return
        if (.not. (ieee_is_finite(real(u)) .and. ieee_is_finite(aimag(u)))) return
        if (aimag(u) > 0 .or. aimag(u) < -1 .or. abs(real(u)) > 1.0e8_dp) return
        if (.not. ieee_is_finite(maturity) .or. maturity < 0 .or. maturity > 1.0e3_dp) return
        status = qf_ok
        if (maturity == 0) then
            value = 1
            return
        end if
        t = maturity
        s2 = model%sigma**2
        xi = model%kappa - model%rho*model%sigma*ci*u
        d = sqrt(xi*xi + s2*(ci*u + u*u))
        if (abs(xi + d) == 0) then
            status = qf_no_convergence
            return
        end if
        g = (xi - d)/(xi + d)
        y = exp(-d*t)
        ! (1 - y)/d without cancellation for small d T.
        if (abs(d*t) < 1.0e-4_dp) then
            one_y = t*(1 - 0.5_dp*d*t + (d*t)**2/6)
        else
            one_y = (1 - y)/d
        end if
        c0 = (xi - d)/s2
        bt = c0*d*one_y/(1 - g*y)                    ! B(T)
        lg = log(1 - g*y) - log(1 - g)
        value = model%kappa*model%theta/s2*((xi - d)*t - 2*lg) + bt*model%v0
        if (model%lambda > 0) then
            ! lambda int_0^T [a/(1 - eta (r + B(s))) - 1] ds - i u lambda mbar T
            jr = ci*u*model%rho_j
            den = 1 - model%eta*jr
            ae = exp(ci*u*model%mu_j - 0.5_dp*u*u*model%delta_j**2)
            vint = 0                             ! int [1/(1 - eta' B) - 1] ds
            if (model%eta > 0) then
                ee = model%eta/den
                p = 1 - ee*c0
                q = g - ee*c0
                z = q*d*one_y/(1 - g)
                if (abs(z) < 0.5_dp) then
                    wv = 1 + z
                    if (wv == (1.0_dp, 0.0_dp)) then
                        el = 1
                    else
                        el = log(wv)/(wv - 1)
                    end if
                else
                    ! 1 - eta' B_T = (1 - eta (r + B_T))/(1 - eta r), both factors
                    ! in the right half-plane, so the principal logs are continuous.
                    ratio = log(1 - model%eta*(jr + bt)) - log(den) + lg
                    el = ratio/z
                end if
                vint = ee*c0/p*(t - one_y*el)
            end if
            mbar = jump_compensator(model)
            jump = model%lambda*(ae/den*(t + vint) - t) - ci*u*model%lambda*mbar*t
            value = value + jump
        end if
        value = exp(value)
        if (.not. (ieee_is_finite(real(value)) .and. ieee_is_finite(aimag(value)))) status = qf_no_convergence
    end subroutine svvj_cf

    pure elemental function svvj_price(side, spot, strike, maturity, rate, dividend_yield, model, &
            tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot, strike, maturity, rate, dividend_yield
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        type(svvj_result) :: out
        type(svvj_result) :: strip(1)
        integer :: evaluations

        if (present(tolerance)) then
            call svvj_price_strip([side], spot, [strike], maturity, rate, dividend_yield, model, strip, &
                evaluations, tolerance)
        else
            call svvj_price_strip([side], spot, [strike], maturity, rate, dividend_yield, model, strip, evaluations)
        end if
        out = strip(1)
    end function svvj_price

    ! European options on one expiry by the Lewis formula
    !   call = df (F - sqrt(F K)/pi int_0^inf Re[exp(i u k) phi(u - i/2)]/(u^2 + 1/4) du),
    ! k = ln(F/K), puts by parity, exp-sinh quadrature as in four_two_price_strip.
    pure subroutine svvj_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, &
            evaluations, tolerance)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(svvj_parameters), intent(in) :: model
        type(svvj_result), intent(out) :: out(:)
        integer, intent(out) :: evaluations
        real(dp), intent(in), optional :: tolerance
        real(dp), allocatable :: logk(:), total(:), previous(:), scale(:)
        logical, allocatable :: use(:)
        real(dp) :: tol, fwd, df, uscale, h, tlo, thi, nan, cut, bound1, bound2
        integer :: n, j, level, i, imin, imax, status
        logical :: failed

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = svvj_result(nan, nan, qf_invalid, 0)
        evaluations = 0
        n = size(strike)
        if (size(side) /= n .or. size(out) /= n) return
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol) .or. tol < 1.0e-13_dp .or. tol > 1.0e-3_dp) return
        if (.not. svvj_valid(model)) return
        if (.not. all(ieee_is_finite([spot, maturity, rate, dividend_yield]))) return
        if (spot <= 0 .or. maturity < 0 .or. maturity > 1.0e3_dp .or. abs(rate) > 1 .or. abs(dividend_yield) > 1) return
        allocate(use(n))
        use = (side == qf_call .or. side == qf_put) .and. ieee_is_finite(strike)
        where (use) use = strike > 0
        if (.not. any(use)) return
        fwd = spot*exp((rate - dividend_yield)*maturity)
        df = exp(-rate*maturity)
        if (maturity == 0) then
            where (use)
                out%price = max(side*(spot - strike), 0.0_dp)
                out%estimated_error = 0
                out%status = qf_expired
            end where
            return
        end if
        where (use) out%status = qf_no_convergence
        allocate(logk(n), total(n), previous(n), scale(n))
        logk = 0
        where (use) logk = log(fwd/strike)
        scale = 0
        where (use) scale = sqrt(fwd*strike)/pi
        uscale = 1/sqrt(maturity*max(model%v0, model%theta + model%lambda*model%eta/model%kappa + &
            model%lambda*((model%mu_j + model%rho_j*model%eta)**2 + (model%rho_j*model%eta)**2 + &
            model%delta_j**2), 1.0e-6_dp))
        cut = 1.0e-3_dp*tol

        tlo = -4
        thi = 0
        failed = .false.
        do
            thi = thi + 0.5_dp
            if (thi > 4) exit
            call weight_bound(thi, bound1, evaluations, failed)
            if (failed) return
            if (bound1 < cut) then
                call weight_bound(thi + 0.5_dp, bound2, evaluations, failed)
                if (failed) then
                    failed = .false.
                    exit
                end if
                if (bound2 < cut) exit
            end if
        end do

        h = 0.5_dp
        imin = floor(tlo/h)
        imax = ceiling(thi/h)
        total = 0
        do i = imin, imax
            call add(i*h, total, evaluations, failed)
            if (failed) return
        end do
        total = h*total
        do level = 2, 9
            previous = total
            h = 0.5_dp*h
            imin = floor(tlo/h)
            imax = ceiling(thi/h)
            total = 0
            do i = imin, imax
                if (mod(i, 2) == 0) cycle
                call add(i*h, total, evaluations, failed)
                if (failed) return
            end do
            total = 0.5_dp*previous + h*total
            if (level >= 3 .and. all(.not. use .or. scale*abs(total - previous) <= tol*max(fwd, strike))) exit
        end do
        status = qf_ok
        if (level > 9) status = qf_no_convergence
        do j = 1, n
            if (.not. use(j)) cycle
            out(j)%price = df*(fwd - scale(j)*total(j))
            if (side(j) == qf_put) out(j)%price = out(j)%price - df*(fwd - strike(j))
            out(j)%price = max(out(j)%price, 0.0_dp)
            out(j)%estimated_error = df*scale(j)*abs(total(j) - previous(j))
            out(j)%status = status
            out(j)%evaluations = evaluations
        end do
    contains
        pure subroutine weight_bound(tt, bound, calls, fail)
            real(dp), intent(in) :: tt
            real(dp), intent(out) :: bound
            integer, intent(inout) :: calls
            logical, intent(inout) :: fail
            complex(dp) :: phi
            real(dp) :: u
            integer :: st

            u = uscale*exp(0.5_dp*pi*sinh(tt))
            bound = 0
            if (u > 1.0e8_dp) return
            call svvj_cf(cmplx(u, -0.5_dp, dp), model, maturity, phi, st)
            calls = calls + 1
            if (st /= qf_ok) then
                fail = .true.
                return
            end if
            bound = abs(phi)*u*0.5_dp*pi*cosh(tt)/(u*u + 0.25_dp)*maxval(scale)
        end subroutine weight_bound

        pure subroutine add(tt, acc, calls, fail)
            real(dp), intent(in) :: tt
            real(dp), intent(inout) :: acc(:)
            integer, intent(inout) :: calls
            logical, intent(inout) :: fail
            complex(dp) :: phi
            real(dp) :: u, jac
            integer :: st

            u = uscale*exp(0.5_dp*pi*sinh(tt))
            jac = u*0.5_dp*pi*cosh(tt)
            if (jac == 0 .or. u > 1.0e8_dp) return
            call svvj_cf(cmplx(u, -0.5_dp, dp), model, maturity, phi, st)
            calls = calls + 1
            if (st /= qf_ok) then
                fail = .true.
                return
            end if
            where (use) acc = acc + jac*real(exp(ci*u*logk)*phi)/(u*u + 0.25_dp)
        end subroutine add
    end subroutine svvj_price_strip

    ! ---------------------------------------------------------- v_T law ---
    pure function make_jump_law(model, maturity) result(law)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        type(jump_law) :: law
        real(dp) :: w, omw, c, m, gs, delta

        law%none = .not. (model%lambda > 0 .and. model%eta > 0 .and. maturity > 0)
        if (law%none) return
        w = exp(-model%kappa*maturity)
        omw = -expm1_(-model%kappa*maturity)
        gs = 0.5_dp*model%sigma**2/model%kappa
        c = 0.5_dp*gs*omw
        m = 2*c + model%eta*w
        ! ln p0 = nu ln(m/eta) = -(lambda (1 - w)/kappa) lr(delta), finite at eta = gs.
        delta = (model%eta - gs)*omw/model%eta
        law%log_atom = -model%lambda*omw/model%kappa*lr(delta)
        law%rate = model%lambda*omw/(model%kappa*m)
        law%abs_c = abs(1/m - 1/model%eta)
        law%decay = 1/min(m, model%eta)
        ! Cumulants of Y: mean nu (eta - m), variance nu (eta^2 - m^2) = mean (eta + m).
        law%mean = model%lambda*model%eta*omw/model%kappa
        law%sd = sqrt(law%mean*(model%eta + m))
    end function make_jump_law

    ! f(y) = p0 nu c' exp(-y/min(m, eta)) M with M = Kummer's M(1 + nu, 2, c' y)
    ! for c' > 0 (after Kummer's transformation) or M(1 - nu, 2, -c' y), so the
    ! series has positive terms. Term ratio ((n+1) X + nu c' y)/((n+1)(n+2)),
    ! X = |c'| y, which stays finite as eta -> sigma^2/(2 kappa) (nu -> inf).
    pure real(dp) function law_density(law, y) result(f)
        type(jump_law), intent(in) :: law
        real(dp), intent(in) :: y
        real(dp) :: x, q, t, s, logs
        integer :: n

        f = 0
        if (law%none .or. .not. (y > 0)) return
        x = law%abs_c*y
        q = law%rate*y
        t = 1
        s = 1
        logs = 0
        do n = 0, 1000000
            t = t*((n + 1)*x + q)/((n + 1)*(n + 2.0_dp))
            s = s + t
            if (s > 1.0e250_dp) then
                logs = logs + log(s)
                t = t/s
                s = 1
            end if
            if (t <= 1.0e-17_dp*s .and. (n + 1)*x + q < 0.5_dp*(n + 1)*(n + 2)) exit
        end do
        f = exp(law%log_atom + log(law%rate) - y*law%decay + logs + log(s))
    end function law_density

    ! P(Y = 0) and the density of Y at y > 0, for tests and diagnostics.
    pure elemental real(dp) function svvj_jump_atom(model, maturity) result(p0)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        type(jump_law) :: law

        p0 = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. svvj_valid(model) .or. .not. (maturity >= 0 .and. maturity <= 1.0e3_dp)) return
        law = make_jump_law(model, maturity)
        p0 = exp(law%log_atom)
    end function svvj_jump_atom

    pure elemental real(dp) function svvj_jump_density(model, maturity, y) result(f)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, y
        type(jump_law) :: law

        f = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. svvj_valid(model) .or. .not. (maturity >= 0 .and. maturity <= 1.0e3_dp)) return
        if (.not. ieee_is_finite(y)) return
        law = make_jump_law(model, maturity)
        f = law_density(law, y)
    end function svvj_jump_density

    ! ln E[exp(-s v_T)], s >= 0: the CIR transform times the jump factor.
    pure real(dp) function log_laplace(model, maturity, s) result(ll)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, s
        real(dp) :: w, omw, c, gs, y, delta

        w = exp(-model%kappa*maturity)
        omw = -expm1_(-model%kappa*maturity)
        gs = 0.5_dp*model%sigma**2/model%kappa
        c = 0.5_dp*gs*omw
        y = 2*c*s
        ll = -s*model%v0*w/(1 + y) - 2*model%kappa*model%theta/model%sigma**2*log1p_(y)
        if (model%lambda > 0 .and. model%eta > 0) then
            ! nu ln((1 + m s)/(1 + eta s)) = -(lambda eta (1 - w) s/(kappa (1 + eta s))) lr(delta)
            delta = (model%eta - gs)*omw*s/(1 + model%eta*s)
            ll = ll - model%lambda*model%eta*omw*s/(model%kappa*(1 + model%eta*s))*lr(delta)
        end if
    end function log_laplace

    pure elemental real(dp) function svvj_variance_laplace(model, maturity, s) result(l)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, s

        l = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. svvj_valid(model) .or. .not. (maturity >= 0 .and. maturity <= 1.0e3_dp)) return
        if (.not. (s >= 0 .and. s <= 1.0e12_dp)) return
        l = exp(log_laplace(model, maturity, s))
    end function svvj_variance_laplace

    ! ---------------------------------------------------------------- VIX ---
    ! VIX_T^2 = alpha v_T + beta (annualized decimal).
    pure subroutine vix_affine(model, tau, alpha, beta)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: tau
        real(dp), intent(out) :: alpha, beta
        real(dp) :: x

        x = model%kappa*tau
        if (x < 1.0e-8_dp) then
            alpha = 1 - 0.5_dp*x
        else
            alpha = -expm1_(-x)/x
        end if
        beta = (model%theta + model%lambda*model%eta/model%kappa)*(1 - alpha)
        ! Price jumps: the log contract picks up 2 lambda E[exp(J) - 1 - J].
        beta = beta + 2*model%lambda*(jump_compensator(model) - model%mu_j - model%rho_j*model%eta)
    end subroutine vix_affine

    ! E[exp(J)] - 1 = exp(mu_j + delta_j^2/2)/(1 - eta rho_j) - 1.
    pure real(dp) function jump_compensator(model) result(mbar)
        type(svvj_parameters), intent(in) :: model

        mbar = expm1_(model%mu_j + 0.5_dp*model%delta_j**2 - log1p_(-model%eta*model%rho_j))
    end function jump_compensator

    ! E[VIX_T] = 100 E sqrt(Z), Z = alpha v_T + beta, from
    ! E sqrt(Z) = pi^(-1/2) int_0^inf (1 - E exp(-u^2 Z))/u^2 du, by tanh-sinh
    ! with u = u0 x/(1 - x), as cir_expected_sqrt in qf_vix_futures.
    pure function svvj_vix_future(model, maturity, horizon) result(out)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(svvj_vix_future_result) :: out
        real(dp) :: tau, alpha, beta, ez, u0, h, total, previous, nan, w, mx
        type(jump_law) :: law
        integer :: level, j, jmax

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = svvj_vix_future_result(nan, nan, nan, nan, qf_invalid)
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. svvj_valid(model)) return
        if (.not. all(ieee_is_finite([tau, maturity]))) return
        if (tau <= 0 .or. tau > 1.0e3_dp .or. maturity < 0 .or. maturity > 1.0e3_dp) return
        call vix_affine(model, tau, alpha, beta)
        law = make_jump_law(model, maturity)
        w = exp(-model%kappa*maturity)
        mx = model%v0*w + model%theta*(1 - w)          ! E of the jump-free part
        ez = alpha*(mx + law%mean) + beta
        out%expected_square = 1.0e4_dp*ez
        u0 = 1/sqrt(ez)
        h = 0.5_dp
        jmax = ceiling(4/h)
        total = 0
        do j = -jmax, jmax
            total = total + weighted(j*h)
        end do
        total = h*total
        previous = huge(1.0_dp)
        do level = 2, 10
            previous = total
            h = 0.5_dp*h
            jmax = ceiling(4/h)
            total = 0
            do j = -jmax, jmax
                if (mod(j, 2) == 0) cycle
                total = total + weighted(j*h)
            end do
            total = 0.5_dp*previous + h*total
            if (level > 2 .and. abs(total - previous) <= 1.0e-13_dp*abs(total)) exit
        end do
        out%price = 100*total/sqrt(pi)
        out%estimated_error = 100*abs(total - previous)/sqrt(pi)
        out%vix_variance = max(out%expected_square - out%price**2, 0.0_dp)
        out%status = qf_ok
        if (level > 10 .or. .not. ieee_is_finite(out%price)) out%status = qf_no_convergence
    contains
        pure real(dp) function weighted(kk)
            real(dp), intent(in) :: kk
            real(dp) :: sh, e, x, xc, s

            weighted = 0
            sh = sinh(kk)
            e = exp(-pi*abs(sh))
            if (sh >= 0) then
                xc = e/(1 + e)
                x = 1/(1 + e)
            else
                x = e/(1 + e)
                xc = 1/(1 + e)
            end if
            if (x <= 0 .or. xc <= 0) return
            s = (u0*x/xc)**2
            ! (1 - L(s)) du/dx / u^2 = (1 - L)/(u0 x^2)
            weighted = pi*cosh(kk)*x*xc*(-expm1_(-s*beta + log_laplace(model, maturity, alpha*s)))/(u0*x*x)
        end function weighted
    end function svvj_vix_future

    pure elemental function svvj_vix_option(side, model, strike, maturity, rate, horizon) result(out)
        integer, intent(in) :: side
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: strike, maturity, rate
        real(dp), intent(in), optional :: horizon
        type(svvj_vix_option_result) :: out
        type(svvj_vix_option_result) :: strip(1)

        if (present(horizon)) then
            call svvj_vix_option_strip([side], model, [strike], maturity, rate, strip, horizon)
        else
            call svvj_vix_option_strip([side], model, [strike], maturity, rate, strip)
        end if
        out = strip(1)
    end function svvj_vix_option

    ! One expiry's VIX options, mixed sides; the future is computed once.
    ! put = 100 df [p0 H(0) + int_0^y0 f(y) H(y) dy], H(y) = E[(k - sqrt(alpha
    ! (X + y) + beta))^+] by cir_option_sqrt, y0 = (k^2 - beta)/alpha; the y
    ! integral is split where alpha (E X + y) + beta = k^2. Calls by parity.
    pure subroutine svvj_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(svvj_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(svvj_vix_option_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        type(svvj_vix_future_result) :: fut
        type(heston_parameters) :: hm
        type(jump_law) :: law
        real(dp) :: tau, alpha, beta, df, nan, k, value, err, h0, e0, mx, ystar, v1, e1, v2, e2, floor_abs, y0, ya
        integer :: i, st

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = svvj_vix_option_result(nan, nan, nan, qf_invalid)
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) return
        if (.not. svvj_valid(model)) return
        if (.not. all(ieee_is_finite([rate, maturity]))) return
        if (abs(rate*maturity) > 40 .or. maturity < 0 .or. maturity > 1.0e3_dp) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        fut = svvj_vix_future(model, maturity, tau)
        if (fut%status /= qf_ok) return
        call vix_affine(model, tau, alpha, beta)
        hm = svvj_heston(model)
        law = make_jump_law(model, maturity)
        df = exp(-rate*maturity)
        mx = model%v0*exp(-model%kappa*maturity) + model%theta*(-expm1_(-model%kappa*maturity))
        floor_abs = 1.0e-14_dp*fut%price/100
        do i = 1, size(strike)
            if (side(i) /= qf_call .and. side(i) /= qf_put) cycle
            if (.not. ieee_is_finite(strike(i)) .or. strike(i) <= 0 .or. strike(i) > 1.0e6_dp) cycle
            out(i)%futures = fut%price
            k = strike(i)/100
            if (law%none) then
                call cir_option_sqrt(side(i), hm, maturity, alpha, beta, k, value, err, st)
                if (st /= qf_ok) then
                    out(i)%status = st
                    cycle
                end if
            else
                ! Puts only: H_put(y) = 0 for y >= y0 = (k^2 - beta)/alpha, so
                ! the y range is finite, and each H_put integrates (0, x*) with
                ! the CIR density's singularity at an endpoint. Calls follow by
                ! parity, E[sqrt(Z) - k] = F/100 - k.
                call cir_option_sqrt(qf_put, hm, maturity, alpha, beta, k, h0, e0, st)
                if (st /= qf_ok) then
                    out(i)%status = st
                    cycle
                end if
                y0 = (k*k - beta)/alpha
                ystar = y0 - mx          ! where H bends most
                v1 = 0
                e1 = 0
                ya = 0
                if (ystar > 0) then
                    call y_integral(k, 0.0_dp, ystar, v2, e2, st)
                    v1 = v1 + v2
                    e1 = e1 + e2
                    ya = ystar
                end if
                if (st == qf_ok .and. y0 > ya) then
                    call y_integral(k, ya, y0 - ya, v2, e2, st)
                    v1 = v1 + v2
                    e1 = e1 + e2
                end if
                if (st /= qf_ok) then
                    out(i)%status = st
                    cycle
                end if
                value = exp(law%log_atom)*h0 + v1
                err = exp(law%log_atom)*e0 + e1
                if (side(i) == qf_call) then
                    value = value + fut%price/100 - k
                    err = err + fut%estimated_error/100
                end if
            end if
            out(i)%price = 100*df*max(value, 0.0_dp)
            out(i)%estimated_error = 100*df*err
            out(i)%status = qf_ok
        end do
    contains
        ! int f(y) H_put(y) dy over (ya, ya + width), by nested tanh-sinh.
        pure subroutine y_integral(kk, ya, width, val, error, status)
            real(dp), intent(in) :: kk, ya, width
            real(dp), intent(out) :: val, error
            integer, intent(out) :: status
            real(dp) :: h, total, previous, v
            integer :: level, j, jmax

            status = qf_ok
            val = 0
            error = 0
            h = 0.5_dp
            jmax = ceiling(3.0_dp/h)
            total = 0
            do j = -jmax, jmax
                call ynode(kk, ya, width, j*h, v, status)
                if (status /= qf_ok) return
                total = total + v
            end do
            total = h*total
            previous = huge(1.0_dp)
            do level = 2, 9
                previous = total
                h = 0.5_dp*h
                jmax = ceiling(3.0_dp/h)
                total = 0
                do j = -jmax, jmax
                    if (mod(j, 2) == 0) cycle
                    call ynode(kk, ya, width, j*h, v, status)
                    if (status /= qf_ok) return
                    total = total + v
                end do
                total = 0.5_dp*previous + h*total
                if (level >= 3 .and. abs(total - previous) <= max(1.0e-11_dp*abs(total), floor_abs)) exit
            end do
            val = total
            error = abs(total - previous)
            if (level > 9) status = qf_no_convergence
        end subroutine y_integral

        pure subroutine ynode(kk, ya, width, tt, ynv, st2)
            real(dp), intent(in) :: kk, ya, width, tt
            real(dp), intent(out) :: ynv
            integer, intent(out) :: st2
            real(dp) :: sh, e, u, uc, y, dy, fy, hy, ey, wgt

            ynv = 0
            st2 = qf_ok
            sh = sinh(tt)
            e = exp(-pi*abs(sh))
            if (sh >= 0) then
                uc = e/(1 + e)
                u = 1/(1 + e)
            else
                u = e/(1 + e)
                uc = 1/(1 + e)
            end if
            if (u <= 0 .or. uc <= 0) return
            y = ya + width*u
            dy = width
            if (.not. (y > 0) .or. .not. ieee_is_finite(y*dy)) return
            fy = law_density(law, y)
            wgt = pi*cosh(tt)*u*uc*dy*fy
            if (wgt*kk <= 1.0e-3_dp*floor_abs) return     ! H_put <= k
            call cir_option_sqrt(qf_put, hm, maturity, alpha, beta + alpha*y, kk, hy, ey, st2, 1.0e-11_dp)
            if (st2 /= qf_ok) return
            ynv = wgt*hy
        end subroutine ynode
    end subroutine svvj_vix_option_strip

    ! -log1p(-x)/x, 1 at x = 0 (x < 1).
    pure real(dp) function lr(x)
        real(dp), intent(in) :: x
        real(dp) :: u

        u = 1 - x
        if (u == 1) then
            lr = 1
        else
            lr = log(u)/(u - 1)
        end if
    end function lr

    pure real(dp) function log1p_(y)
        real(dp), intent(in) :: y
        real(dp) :: u

        u = 1 + y
        if (u == 1) then
            log1p_ = y
        else
            log1p_ = log(u)*y/(u - 1)
        end if
    end function log1p_

    pure real(dp) function expm1_(x)
        real(dp), intent(in) :: x
        real(dp) :: u

        u = exp(x)
        if (u == 1) then
            expm1_ = x
        else if (u - 1 == -1) then
            expm1_ = -1
        else
            expm1_ = (u - 1)*x/log(u)
        end if
    end function expm1_
end module qf_svvj

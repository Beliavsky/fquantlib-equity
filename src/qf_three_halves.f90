! The 3/2 stochastic volatility model (Heston 1997, Lewis 2000, Carr and Sun 2007):
!   dS/S = (r - q) dt + sqrt(v) dW1,   dv = kappa v (theta - v) dt + epsilon v^(3/2) dW2,
!   d<W1, W2> = rho dt.
! X = 1/v is a CIR process, dX = (kappa + epsilon^2 - kappa theta X) dt - epsilon sqrt(X) dW2,
! so variance mean-reverts faster when it is high and vol-of-vol grows with the level.
!
! SPX options: the characteristic function of ln(S_T/F_T) (Lewis 2000) is
!   phi(u) = Gamma(gamma - alpha)/Gamma(gamma) w^alpha M(alpha, gamma, -w),
!   w = 2/(epsilon^2 y), y = v0 (exp(kappa theta T) - 1)/(kappa theta),
!   p = -kappa + i epsilon rho u, q = (i u + u^2)/2, b = 1/2 - p/epsilon^2,
!   alpha = -b + sqrt(b^2 + 2 q/epsilon^2), gamma = 2 (alpha + 1 - p/epsilon^2),
! with M Kummer's confluent hypergeometric function. For large u, alpha and gamma
! have large imaginary parts and the textbook integral for M cancels by about
! exp(pi |Im alpha|/2). Here, after one integration by parts,
!   phi = w^a/Gamma(a+1) int_0^1 t^a exp(-w t) (1-t)^(c-1) (w (1-t) + c) dt,
! a = alpha, c = alpha + 2 b, is integrated by tanh-sinh along two straight
! segments 0 -> t* -> 1 through the saddle point t* of the integrand, where it
! does not oscillate. Options are priced by the Lewis (2001) formula.
module qf_three_halves
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_expired, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_vix_futures, only: noncentral_chi2_density
    implicit none
    private
    real(dp), parameter :: pi = acos(-1.0_dp)
    complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)

    type, public :: three_halves_parameters
        real(dp) :: v0, kappa, theta, epsilon, rho
    end type three_halves_parameters

    type, public :: three_halves_result
        real(dp) :: price, estimated_error
        integer :: status, evaluations
    end type three_halves_result

    type, public :: three_halves_vix_future_result
        real(dp) :: price            ! E[VIX_T], index points
        real(dp) :: expected_square  ! E[VIX_T^2], points^2
        real(dp) :: vix_variance     ! expected_square - price^2
        real(dp) :: estimated_error  ! quadrature error estimate, points
        integer :: status
    end type three_halves_vix_future_result

    type, public :: three_halves_vix_option_result
        real(dp) :: price            ! present value, index points
        real(dp) :: futures          ! E[VIX_T] for the same expiry, index points
        real(dp) :: estimated_error  ! quadrature error estimate of price
        integer :: status
    end type three_halves_vix_option_result

    ! Chebyshev interpolant of ln VIX^2 in ln v on [xa, xb], built per call.
    type :: vix_table
        real(dp) :: xa = 0, xb = 0, tau = 0
        integer :: n = 0
        real(dp), allocatable :: coef(:)
    end type vix_table

    public :: three_halves_valid, three_halves_cf, three_halves_price, three_halves_price_strip
    public :: kummer_integral, chi2_reciprocal_integral
    public :: complex_log_gamma
    public :: three_halves_expected_variance, three_halves_vix_squared, three_halves_vix_future
    public :: three_halves_vix_option, three_halves_vix_option_strip
contains
    ! Parameters the formulas cover: positive v0 and epsilon, kappa, theta >= 0,
    ! |rho| <= 1, and kappa - rho epsilon + epsilon^2/2 > 0 so that S is a
    ! martingale (Drimus 2012).
    pure elemental logical function three_halves_valid(model) result(ok)
        type(three_halves_parameters), intent(in) :: model

        ok = all(ieee_is_finite([model%v0, model%kappa, model%theta, model%epsilon, model%rho]))
        if (.not. ok) return
        ok = model%v0 > 0 .and. model%v0 <= 1.0e3_dp .and. model%kappa >= 0 .and. model%kappa <= 1.0e4_dp &
            .and. model%theta >= 0 .and. model%theta <= 1.0e3_dp .and. model%epsilon > 0 &
            .and. model%epsilon <= 1.0e3_dp .and. abs(model%rho) <= 1
        if (ok) ok = model%kappa - model%rho*model%epsilon + 0.5_dp*model%epsilon**2 > 0
    end function three_halves_valid

    ! E[exp(i u ln(S_T/F_T))] for complex u with Im u in [-1, 0]: real u, the
    ! Lewis line u - i/2, and u = -i (value 1). estimated_error is the change at
    ! the last quadrature refinement.
    pure elemental subroutine three_halves_cf(u, model, maturity, value, estimated_error, status)
        complex(dp), intent(in) :: u
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        complex(dp), intent(out) :: value
        real(dp), intent(out) :: estimated_error
        integer, intent(out) :: status
        complex(dp) :: p, q, b, a, c
        real(dp) :: kt, y, w, e2

        value = cmplx(ieee_value(0.0_dp, ieee_quiet_nan), 0.0_dp, dp)
        estimated_error = real(value)
        status = qf_invalid
        if (.not. three_halves_valid(model)) return
        if (.not. (ieee_is_finite(real(u)) .and. ieee_is_finite(aimag(u)))) return
        if (aimag(u) > 0 .or. aimag(u) < -1 .or. abs(real(u)) > 1.0e8_dp) return
        if (.not. ieee_is_finite(maturity) .or. maturity < 0 .or. maturity > 1.0e3_dp) return
        status = qf_ok
        estimated_error = 0
        if (maturity == 0) then
            value = 1
            return
        end if
        e2 = model%epsilon**2
        kt = model%kappa*model%theta
        if (kt*maturity < 1.0e-8_dp) then
            y = model%v0*maturity*(1 + 0.5_dp*kt*maturity)
        else
            y = model%v0*expm1_(kt*maturity)/kt
        end if
        w = 2/(e2*y)
        p = -model%kappa + ci*model%epsilon*model%rho*u
        q = 0.5_dp*(ci*u + u*u)
        b = 0.5_dp - p/e2
        a = -b + sqrt(b*b + 2*q/e2)
        c = a + 2*b
        if (real(a) <= -1 .or. real(c) <= 0) then
            status = qf_invalid
            return
        end if
        call kummer_integral(a, c, cmplx(w, 0.0_dp, dp), log(cmplx(w, 0.0_dp, dp))*a - complex_log_gamma(a + 1), &
            value, estimated_error, status)
    end subroutine three_halves_cf

    ! int_0^1 exp(a ln t - w t + (c-1) ln(1-t) + shift) (w (1-t) + c) dt
    ! = exp(shift) Gamma(a+1) Gamma(c+1)/Gamma(a+c+1) M(a, a+c+1, -w),
    ! Re a > -1, Re c > 0, any complex w. The caller picks shift so that the
    ! result is O(1) (the stopping test is absolute below 1); the 3/2 model uses
    ! shift = a ln w - log Gamma(a+1), which makes the result its CF.
    pure subroutine kummer_integral(a, c, w, shift, value, estimated_error, status)
        complex(dp), intent(in) :: a, c, w, shift
        complex(dp), intent(out) :: value
        real(dp), intent(out) :: estimated_error
        integer, intent(out) :: status
        complex(dp) :: bq, disc, qq, ts, total, previous
        complex(dp) :: roots(2)
        real(dp) :: h, q1, q2
        integer :: level, i, imax, nroot

        ! Saddle of t^a exp(-w t) (1-t)^(c-1): w t^2 - (w + a + c - 1) t + a = 0,
        ! roots in the cancellation-free form q/w and a/q.
        bq = w + a + c - 1
        disc = sqrt(bq*bq - 4*w*a)
        if (real(conjg(bq)*disc) < 0) disc = -disc
        qq = 0.5_dp*(bq + disc)
        nroot = 0
        if (qq /= 0) then
            nroot = nroot + 1
            roots(nroot) = a/qq
            if (w /= 0) then
                nroot = nroot + 1
                roots(nroot) = qq/w
            end if
        end if
        ts = (0.5_dp, 0.0_dp)
        if (nroot >= 1) then
            ts = roots(1)
            if (nroot == 2) then
                if (abs(roots(2) - 0.5_dp) < abs(roots(1) - 0.5_dp)) ts = roots(2)
            end if
        end if
        ! Any path from 0 to 1 that avoids the cuts t <= 0 and t >= 1 gives the
        ! same integral. Two segments 0 -> t* -> 1 meet the real axis only at
        ! their ends when Im t* /= 0; a real corner must lie in (0, 1).
        ! A corner outside the strip 0 < Re t < 1 but close to the real axis would
        ! run the path along a cut, past t = 0 or t = 1 mid-segment; the straight
        ! path is used instead. Corners well off the axis are kept.
        if (.not. (ieee_is_finite(real(ts)) .and. ieee_is_finite(aimag(ts)))) ts = (0.5_dp, 0.0_dp)
        if (real(ts) <= 0 .or. real(ts) >= 1) then
            if (abs(aimag(ts)) <= 0.25_dp*max(-real(ts), real(ts) - 1)) ts = (0.5_dp, 0.0_dp)
        end if
        if (abs(aimag(ts)) <= 1.0e-12_dp*abs(ts)) ts = cmplx(min(1 - 1.0e-6_dp, max(1.0e-6_dp, real(ts))), 0.0_dp, dp)

        q1 = 1
        q2 = 1
        if (real(a) < 0) q1 = min(1.0e4_dp, 1/(real(a) + 1))
        if (real(c) < 1) q2 = min(1.0e4_dp, 1/real(c))
        h = 0.5_dp
        imax = ceiling(4/h)
        total = 0
        do i = -imax, imax
            total = total + node(i*h)
        end do
        total = h*total
        status = qf_no_convergence
        do level = 2, 9
            previous = total
            h = 0.5_dp*h
            imax = ceiling(4/h)
            total = 0
            do i = -imax, imax
                if (mod(i, 2) == 0) cycle
                total = total + node(i*h)
            end do
            total = 0.5_dp*previous + h*total
            if (level >= 4 .and. abs(total - previous) <= 2.0e-13_dp*max(1.0_dp, abs(total))) then
                status = qf_ok
                exit
            end if
        end do
        value = total
        estimated_error = abs(total - previous)
        if (.not. (ieee_is_finite(real(value)) .and. ieee_is_finite(aimag(value)))) status = qf_no_convergence
    contains
        ! Both segments at tanh-sinh abscissa k (without the factor h). Near t = 0
        ! the integrand goes like t^a and near t = 1 like (1-t)^(c-1); when those
        ! are singular (Re a < 0, Re c < 1) the ends are stretched, t = ts lo^q1
        ! and 1 - t = (1 - ts) hi^q2 with q1 = 1/(Re a + 1), q2 = 1/Re c, so
        ! tanh-sinh sees a bounded integrand. Otherwise q = 1 and t = ts lo.
        pure complex(dp) function node(k)
            real(dp), intent(in) :: k
            real(dp) :: s, lo, hi, wt, ll, lh, big, jac1, jac2, el, eh, oml, omh
            complex(dp) :: s1, s2

            s = 0.5_dp*pi*sinh(k)
            lo = 1/(1 + exp(-2*s))
            hi = 1/(1 + exp(2*s))
            wt = pi*cosh(k)*lo*hi
            node = 0
            if (wt <= 0) return
            if (q1 == 1 .and. q2 == 1) then
                ! 0 -> ts: t = ts lo, 1 - t = (1 - ts) + ts hi.
                s1 = segment(ts*lo, (1 - ts) + ts*hi)
                ! ts -> 1: t = ts + (1 - ts) lo, 1 - t = (1 - ts) hi.
                s2 = segment(ts + (1 - ts)*lo, (1 - ts)*hi)
                node = wt*(ts*s1 + (1 - ts)*s2)
                return
            end if
            ! ln lo and ln hi without cancellation.
            big = log1p_(exp(-abs(2*s)))
            ll = -(max(-2*s, 0.0_dp) + big)
            lh = -(max(2*s, 0.0_dp) + big)
            ! Logs of t, 1 - t and the Jacobians go straight into the exponent:
            ! lo^q1 or hi^q2 may underflow where the product does not.
            el = exp(q1*ll)
            oml = -expm1_(q1*ll)
            eh = exp(q2*lh)
            omh = -expm1_(q2*lh)
            jac1 = log(q1) + (q1 - 1)*ll
            jac2 = log(q2) + (q2 - 1)*lh
            s1 = stretched(ts*el, log(ts) + q1*ll, (1 - ts) + ts*oml, log((1 - ts) + ts*oml), jac1)
            s2 = stretched(ts + (1 - ts)*omh, log(ts + (1 - ts)*omh), (1 - ts)*eh, log(1 - ts) + q2*lh, jac2)
            node = wt*(ts*s1 + (1 - ts)*s2)
        end function node

        pure complex(dp) function stretched(t, logt, omt, logomt, logjac)
            complex(dp), intent(in) :: t, logt, omt, logomt
            real(dp), intent(in) :: logjac
            complex(dp) :: e

            stretched = 0
            e = a*logt - w*t + (c - 1)*logomt + shift + logjac
            if (real(e) < -740 .or. .not. ieee_is_finite(real(e))) return
            stretched = exp(e)*(w*omt + c)
        end function stretched

        pure complex(dp) function segment(t, omt)
            complex(dp), intent(in) :: t, omt
            complex(dp) :: e

            segment = 0
            if (t == 0 .or. omt == 0) return
            e = a*log(t) - w*t + (c - 1)*log(omt) + shift
            if (real(e) < -740) return
            segment = exp(e)*(w*omt + c)
        end function segment
    end subroutine kummer_integral

    ! log Gamma(z) for Re z > 0, up to a multiple of 2 pi i: Stirling's series
    ! after shifting Re z to at least 15.
    pure elemental complex(dp) function complex_log_gamma(z) result(g)
        complex(dp), intent(in) :: z
        real(dp), parameter :: bern(8) = [1.0_dp/12, -1.0_dp/360, 1.0_dp/1260, -1.0_dp/1680, 1.0_dp/1188, &
            -691.0_dp/360360, 1.0_dp/156, -3617.0_dp/122400]
        complex(dp) :: x, r, r2, s
        integer :: k

        g = 0
        x = z
        do while (real(x) < 15)
            g = g - log(x)
            x = x + 1
        end do
        r = 1/x
        r2 = r*r
        s = 0
        do k = 8, 1, -1
            s = s*r2 + bern(k)
        end do
        g = g + (x - 0.5_dp)*log(x) - x + 0.5_dp*log(2*pi) + s*r
    end function complex_log_gamma

    pure elemental function three_halves_price(side, spot, strike, maturity, rate, dividend_yield, model, &
            tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot, strike, maturity, rate, dividend_yield
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        type(three_halves_result) :: out
        type(three_halves_result) :: strip(1)
        integer :: evaluations

        if (present(tolerance)) then
            call three_halves_price_strip([side], spot, [strike], maturity, rate, dividend_yield, model, strip, &
                evaluations, tolerance)
        else
            call three_halves_price_strip([side], spot, [strike], maturity, rate, dividend_yield, model, strip, &
                evaluations)
        end if
        out = strip(1)
    end function three_halves_price

    ! European options on one expiry by the Lewis formula
    !   call = df (F - sqrt(F K)/pi int_0^inf Re[exp(i u k) phi(u - i/2)]/(u^2 + 1/4) du),
    ! k = ln(F/K), puts by parity. phi is evaluated once per node for all
    ! strikes. The u integral uses exp-sinh, u = U exp(pi/2 sinh t), with U set by
    ! the expected variance; levels halve the step until every strike changes by
    ! less than tolerance (default 1e-9) of the larger discounted forward or strike.
    pure subroutine three_halves_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, &
            evaluations, tolerance)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(three_halves_parameters), intent(in) :: model
        type(three_halves_result), intent(out) :: out(:)
        integer, intent(out) :: evaluations
        real(dp), intent(in), optional :: tolerance
        real(dp), allocatable :: logk(:), total(:), previous(:), scale(:)
        logical, allocatable :: use(:)
        real(dp) :: tol, fwd, df, uscale, h, tlo, thi, nan, cut, bound1, bound2
        integer :: n, j, level, i, imin, imax, status
        logical :: failed

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = three_halves_result(nan, nan, qf_invalid, 0)
        evaluations = 0
        n = size(strike)
        if (size(side) /= n .or. size(out) /= n) return
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol) .or. tol < 1.0e-13_dp .or. tol > 1.0e-3_dp) return
        if (.not. three_halves_valid(model)) return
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
        ! Inputs are valid from here on: a failed CF evaluation is no convergence.
        where (use) out%status = qf_no_convergence
        allocate(logk(n), total(n), previous(n), scale(n))
        logk = 0
        where (use) logk = log(fwd/strike)
        scale = 0
        where (use) scale = sqrt(fwd*strike)/pi
        ! Width of ln(S_T/F): the larger of the current and long-run variance.
        uscale = 1/sqrt(maturity*max(model%v0, model%theta, 1.0e-6_dp))
        cut = 1.0e-3_dp*tol

        ! Truncate the exp-sinh range where |phi| u-weight is negligible.
        tlo = -4
        thi = 0
        failed = .false.
        do
            thi = thi + 0.5_dp
            if (thi > 4) exit
            call weight_bound(thi, bound1, evaluations, failed)
            if (failed) return
            if (bound1 < cut) then
                ! A failure at the confirming probe, far out where |phi| has
                ! underflowed, counts as negligible: the tail is already below cut.
                call weight_bound(thi + 0.5_dp, bound2, evaluations, failed)
                if (failed) then
                    failed = .false.
                    exit
                end if
                if (bound2 < cut) exit
            end if
        end do
        if (failed) return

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
            real(dp) :: u, err
            integer :: st

            u = uscale*exp(0.5_dp*pi*sinh(tt))
            bound = 0
            if (u > 1.0e8_dp) return
            call three_halves_cf(cmplx(u, -0.5_dp, dp), model, maturity, phi, err, st)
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
            real(dp) :: u, jac, err
            integer :: st

            u = uscale*exp(0.5_dp*pi*sinh(tt))
            jac = u*0.5_dp*pi*cosh(tt)
            if (jac == 0 .or. u > 1.0e8_dp) return
            call three_halves_cf(cmplx(u, -0.5_dp, dp), model, maturity, phi, err, st)
            calls = calls + 1
            if (st /= qf_ok) then
                fail = .true.
                return
            end if
            where (use) acc = acc + jac*real(exp(ci*u*logk)*phi)/(u*u + 0.25_dp)
        end subroutine add
    end subroutine three_halves_price_strip

    ! ---------------------------------------------------------------- VIX ---
    ! Without jumps VIX_T^2 = 1e4/tau E[int_T^{T+tau} v_s ds | v_T], a function
    ! of v_T alone. E[v_s | v] = E[1/X_s] with X_s = c_s chi'^2(d, lambda):
    !   c_s = epsilon^2 (1 - exp(-kappa theta s))/(4 kappa theta),
    !   d = 4 (kappa + epsilon^2)/epsilon^2 > 4,  lambda = exp(-kappa theta s)/(v c_s),
    !   E[1/chi'^2(d, lambda)] = int_0^1 t^n exp(-mu (1 - t)) dt / 2,
    ! n = d/2 - 2 = 2 kappa/epsilon^2 and mu = lambda/2.

    ! E[v_s | v_0 = variance] for horizon s >= 0.
    pure elemental real(dp) function three_halves_expected_variance(model, variance, horizon) result(e)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: variance, horizon
        real(dp) :: c, mu, kt

        e = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. three_halves_valid(model)) return
        if (.not. (variance > 0 .and. variance < huge(1.0_dp) .and. horizon >= 0 .and. horizon < 1.0e4_dp)) return
        if (horizon == 0) then
            e = variance
            return
        end if
        kt = model%kappa*model%theta
        c = cir_scale(model, horizon)
        mu = exp(-kt*horizon)/(variance*2*c)
        e = chi2_reciprocal_integral(2*model%kappa/model%epsilon**2, mu)/(2*c)
    end function three_halves_expected_variance

    ! VIX_T^2 (points^2) given v_T = variance; horizon defaults to 30 days.
    pure elemental real(dp) function three_halves_vix_squared(model, variance, horizon) result(g)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: variance
        real(dp), intent(in), optional :: horizon
        real(dp) :: tau, err
        integer :: status

        g = ieee_value(0.0_dp, ieee_quiet_nan)
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. three_halves_valid(model)) return
        if (.not. (variance > 0 .and. variance < 1.0e8_dp .and. tau > 0 .and. tau <= 10)) return
        call integrated_variance(model, variance, 0.0_dp, tau, g, err, status)
        if (status /= qf_ok) then
            g = ieee_value(0.0_dp, ieee_quiet_nan)
            return
        end if
        g = 1.0e4_dp*g/tau
    end function three_halves_vix_squared

    ! VIX futures price E[VIX_T]: VIX_T as a function of X_T = 1/v_T integrated
    ! against the noncentral chi-square law of X_T by nested tanh-sinh. The
    ! expected square comes from the tower property, 1e4/tau times
    ! int_T^{T+tau} E[v_s] ds, independently of that integral.
    pure function three_halves_vix_future(model, maturity, horizon) result(out)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(three_halves_vix_future_result) :: out
        type(vix_table) :: table
        real(dp) :: tau

        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        call future_with_table(model, maturity, tau, out, table)
    end function three_halves_vix_future

    ! The futures price, and the VIX table for this expiry for reuse by options.
    pure subroutine future_with_table(model, maturity, tau, out, table)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, tau
        type(three_halves_vix_future_result), intent(out) :: out
        type(vix_table), intent(out) :: table
        real(dp) :: nan, c, half_d, mu, mean, total, previous, h, err, sq
        integer :: level, i, imax, status
        logical :: fail

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = three_halves_vix_future_result(nan, nan, nan, nan, qf_invalid)
        table%tau = tau
        if (.not. three_halves_valid(model)) return
        if (.not. (maturity >= 0 .and. maturity <= 100 .and. tau > 0 .and. tau <= 10)) return
        call integrated_variance(model, model%v0, maturity, maturity + tau, sq, err, status)
        if (status /= qf_ok) then
            out%status = status
            return
        end if
        out%expected_square = 1.0e4_dp*sq/tau
        if (maturity == 0) then
            out%price = sqrt(out%expected_square)
            out%vix_variance = 0
            out%estimated_error = 0
            out%status = qf_ok
            return
        end if
        call chi_law(model, maturity, c, half_d, mu)
        mean = 2*half_d + 2*mu
        call build_table(model, tau, c, half_d, mu, table)
        fail = .false.
        h = 0.5_dp
        imax = ceiling(4/h)
        total = 0
        do i = -imax, imax
            total = total + node(i*h)
        end do
        total = h*total
        previous = total
        out%status = qf_no_convergence
        do level = 2, 9
            if (fail) exit
            previous = total
            h = 0.5_dp*h
            imax = ceiling(4/h)
            total = 0
            do i = -imax, imax
                if (mod(i, 2) == 0) cycle
                total = total + node(i*h)
            end do
            total = 0.5_dp*previous + h*total
            fail = .not. ieee_is_finite(total)
            if (level >= 3 .and. abs(total - previous) <= 1.0e-12_dp*abs(total)) then
                out%status = qf_ok
                exit
            end if
        end do
        if (fail .or. .not. ieee_is_finite(total)) then
            out%status = qf_no_convergence
            return
        end if
        out%price = total
        out%vix_variance = out%expected_square - total**2
        out%estimated_error = abs(total - previous)
    contains
        pure real(dp) function node(k)
            real(dp), intent(in) :: k
            real(dp) :: s, lo, hi, wt, z, g

            node = 0
            s = 0.5_dp*pi*sinh(k)
            lo = 1/(1 + exp(-2*s))
            hi = 1/(1 + exp(2*s))
            wt = pi*cosh(k)*lo*hi
            if (wt <= 0 .or. hi <= 0) return
            z = mean*lo/hi
            if (.not. (z > 0 .and. z < huge(1.0_dp))) return
            g = wt*mean/(hi*hi)*noncentral_chi2_density(z, half_d, mu)
            ! VIX is below 1e4 points wherever the law has mass, so a node this
            ! small cannot matter; skipping it avoids direct quadrature far out.
            if (g <= 1.0e-19_dp) return
            node = g*vix_fast(table, model, 1/(c*z))
        end function node
    end subroutine future_with_table

    pure elemental function three_halves_vix_option(side, model, strike, maturity, rate, horizon) result(out)
        integer, intent(in) :: side
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: strike, maturity, rate
        real(dp), intent(in), optional :: horizon
        type(three_halves_vix_option_result) :: out
        type(three_halves_vix_option_result) :: strip(1)

        if (present(horizon)) then
            call three_halves_vix_option_strip([side], model, [strike], maturity, rate, strip, horizon)
        else
            call three_halves_vix_option_strip([side], model, [strike], maturity, rate, strip)
        end if
        out = strip(1)
    end function three_halves_vix_option

    ! European VIX options on one expiry (present values, index points). VIX_T
    ! falls as X_T = 1/v_T rises, so a strike K splits X at x* where
    ! VIX(1/(c x*)) = K (bisection in ln x): calls integrate over (0, x*), puts
    ! over (x*, inf). A strike below the VIX floor 100 sqrt(VIX^2(0+)) is priced
    ! from the futures price.
    pure subroutine three_halves_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(three_halves_vix_option_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        type(three_halves_vix_future_result) :: fut
        real(dp) :: tau, nan, c, half_d, mu, mean, df, zs, zlo, zhi, k, total, previous, h, vz
        integer :: j, level, i, imax, it
        logical :: fail, below
        type(vix_table) :: table

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = three_halves_vix_option_result(nan, nan, nan, qf_invalid)
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. (ieee_is_finite(rate) .and. abs(rate*maturity) <= 40)) return
        call future_with_table(model, maturity, tau, fut, table)
        if (fut%status /= qf_ok) then
            if (fut%status /= qf_invalid) out%status = fut%status
            return
        end if
        df = exp(-rate*maturity)
        if (maturity > 0) then
            call chi_law(model, maturity, c, half_d, mu)
            mean = 2*half_d + 2*mu
        end if
        do j = 1, size(strike)
            if (side(j) /= qf_call .and. side(j) /= qf_put) cycle
            if (.not. (strike(j) > 0 .and. strike(j) < 1.0e6_dp)) cycle
            k = strike(j)
            out(j)%futures = fut%price
            if (maturity == 0) then
                out(j)%price = max(side(j)*(fut%price - k), 0.0_dp)
                out(j)%estimated_error = 0
                out(j)%status = qf_ok
                cycle
            end if
            fail = .false.
            ! Bracket x*: VIX is decreasing in x.
            zlo = mean
            zhi = mean
            below = .false.
            vz = vix_fast(table, model, 1/(c*zlo))
            fail = .not. ieee_is_finite(vz)
            if (vz > k) then
                do it = 1, 200
                    zhi = 4*zhi
                    vz = vix_fast(table, model, 1/(c*zhi))
                    fail = .not. ieee_is_finite(vz)
                    if (vz <= k .or. fail) exit
                    if (zhi > 1.0e290_dp .or. 1/(c*zhi) < 1.0e-300_dp) then
                        below = .true.
                        exit
                    end if
                end do
            else
                do it = 1, 200
                    zlo = 0.25_dp*zlo
                    vz = vix_fast(table, model, 1/(c*zlo))
                    fail = .not. ieee_is_finite(vz)
                    if (vz > k .or. fail) exit
                end do
            end if
            if (fail) then
                out(j)%status = qf_no_convergence
                cycle
            end if
            if (below) then             ! K under the VIX floor: the call is a forward
                out(j)%price = merge(df*(fut%price - k), 0.0_dp, side(j) == qf_call)
                out(j)%estimated_error = df*fut%estimated_error
                out(j)%status = qf_ok
                cycle
            end if
            do it = 1, 100
                zs = sqrt(zlo*zhi)
                vz = vix_fast(table, model, 1/(c*zs))
                fail = .not. ieee_is_finite(vz)
                if (vz > k) then
                    zlo = zs
                else
                    zhi = zs
                end if
                if (zhi - zlo <= 1.0e-14_dp*zhi .or. fail) exit
            end do
            zs = sqrt(zlo*zhi)
            h = 0.5_dp
            imax = ceiling(4/h)
            total = 0
            do i = -imax, imax
                total = total + node(i*h, side(j))
            end do
            total = h*total
            previous = total
            out(j)%status = qf_no_convergence
            do level = 2, 9
                if (fail) exit
                previous = total
                h = 0.5_dp*h
                imax = ceiling(4/h)
                total = 0
                do i = -imax, imax
                    if (mod(i, 2) == 0) cycle
                    total = total + node(i*h, side(j))
                end do
                total = 0.5_dp*previous + h*total
                fail = .not. ieee_is_finite(total)
                if (level >= 3 .and. abs(total - previous) <= 1.0e-12_dp*max(abs(total), 1.0e-6_dp*fut%price)) then
                    out(j)%status = qf_ok
                    exit
                end if
            end do
            if (fail) then
                out(j)%status = qf_no_convergence
                cycle
            end if
            out(j)%price = df*total
            out(j)%estimated_error = df*abs(total - previous)
        end do
    contains
        pure real(dp) function node(kk, sd)
            real(dp), intent(in) :: kk
            integer, intent(in) :: sd
            real(dp) :: s, lo, hi, wt, z, dz, g

            node = 0
            s = 0.5_dp*pi*sinh(kk)
            lo = 1/(1 + exp(-2*s))
            hi = 1/(1 + exp(2*s))
            wt = pi*cosh(kk)*lo*hi
            if (wt <= 0) return
            if (sd == qf_call) then         ! (0, x*)
                z = zs*lo
                dz = zs
            else                            ! (x*, inf)
                if (hi <= 0) return
                z = zs + mean*lo/hi
                dz = mean/(hi*hi)
            end if
            if (.not. (z > 0 .and. z < huge(1.0_dp))) return
            g = wt*dz*noncentral_chi2_density(z, half_d, mu)
            if (g <= 1.0e-19_dp*max(1.0_dp, k)) return
            node = g*max(sd*(vix_fast(table, model, 1/(c*z)) - k), 0.0_dp)
        end function node
    end subroutine three_halves_vix_option_strip

    ! Chebyshev interpolant of ln VIX^2 against ln v over the v_T values that
    ! carry the law of X_T (mean -/+ 12 standard deviations of X_T, clipped).
    ! Chebyshev-Lobatto points nest, so doubling the degree from 16 reuses every
    ! earlier value; it stops when the interpolant agrees with direct quadrature
    ! to 1e-12 at points between the nodes. Past degree 256, or if the
    ! quadrature fails, the table is left empty and vix_fast evaluates directly.
    pure subroutine build_table(model, tau, c, half_d, mu, table)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: tau, c, half_d, mu
        type(vix_table), intent(out) :: table
        real(dp) :: f(0:256), mean, sd, zlo, zhi, x, err, g, worst
        integer :: n, j, i, status
        logical :: ok

        table%tau = tau
        mean = 2*half_d + 2*mu
        sd = sqrt(4*half_d + 16*mu)
        zlo = max(1.0e-4_dp*mean, mean - 12*sd)
        zhi = mean + 12*sd + 40
        table%xa = log(1/(c*zhi))
        table%xb = log(1/(c*zlo))
        n = 16
        do j = 0, n
            call sample(256/n*j, f(256/n*j), ok)
            if (.not. ok) then
                table%n = 0
                return
            end if
        end do
        do
            ! f(256/n * j) holds the value at Lobatto point j of degree n.
            table%n = n + 1
            if (allocated(table%coef)) deallocate(table%coef)
            allocate(table%coef(n + 1))
            do i = 0, n
                table%coef(i + 1) = (0.5_dp*(f(0) + f(256)*(-1)**i) &
                    + sum([(f(256/n*j)*cos(pi*i*j/real(n, dp)), j = 1, n - 1)]))*2/n
            end do
            table%coef(1) = 0.5_dp*table%coef(1)
            table%coef(n + 1) = 0.5_dp*table%coef(n + 1)
            worst = 0
            do j = 1, 7
                x = table%xa + (table%xb - table%xa)*(j - 0.5_dp*sin(1.0_dp*j))/8
                call integrated_variance(model, exp(x), 0.0_dp, tau, g, err, status)
                if (status /= qf_ok .or. .not. (g > 0)) then
                    table%n = 0
                    return
                end if
                worst = max(worst, abs(clenshaw(table, x) - log(1.0e4_dp*g/tau)))
            end do
            if (worst <= 1.0e-12_dp) return
            if (2*n > 256) then
                table%n = 0
                return
            end if
            do j = 1, 2*n - 1, 2
                call sample(128/n*j, f(128/n*j), ok)
                if (.not. ok) then
                    table%n = 0
                    return
                end if
            end do
            n = 2*n
        end do
    contains
        ! ln VIX^2 at Lobatto point m of degree 256: x = mid + half cos(pi m/256).
        pure subroutine sample(m, value, good)
            integer, intent(in) :: m
            real(dp), intent(out) :: value
            logical, intent(out) :: good
            real(dp) :: xm, gm, em
            integer :: st

            xm = 0.5_dp*(table%xa + table%xb) + 0.5_dp*(table%xb - table%xa)*cos(pi*m/256.0_dp)
            call integrated_variance(model, exp(xm), 0.0_dp, tau, gm, em, st)
            good = st == qf_ok .and. gm > 0
            value = 0
            if (good) value = log(1.0e4_dp*gm/tau)
        end subroutine sample
    end subroutine build_table

    pure real(dp) function clenshaw(table, x)
        type(vix_table), intent(in) :: table
        real(dp), intent(in) :: x
        real(dp) :: y, b0, b1, b2
        integer :: i

        y = (2*x - table%xa - table%xb)/(table%xb - table%xa)
        b1 = 0
        b2 = 0
        do i = table%n, 2, -1
            b0 = table%coef(i) + 2*y*b1 - b2
            b2 = b1
            b1 = b0
        end do
        clenshaw = table%coef(1) + y*b1 - b2
    end function clenshaw

    ! VIX (points) at v_T = variance: the interpolant inside its range,
    ! direct quadrature outside it.
    pure real(dp) function vix_fast(table, model, variance)
        type(vix_table), intent(in) :: table
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: variance
        real(dp) :: x

        vix_fast = 0
        if (.not. (variance > 0)) return
        x = log(variance)
        if (table%n > 0 .and. x >= table%xa .and. x <= table%xb) then
            vix_fast = exp(0.5_dp*clenshaw(table, x))
        else
            vix_fast = vix_at(model, variance, table%tau)
        end if
    end function vix_fast

    ! VIX (points) given v_T = variance; NaN if the inner quadrature fails.
    pure real(dp) function vix_at(model, variance, tau)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: variance, tau
        real(dp) :: g, err
        integer :: status

        vix_at = 0
        if (.not. (variance > 0)) return
        call integrated_variance(model, min(variance, 1.0e12_dp), 0.0_dp, tau, g, err, status)
        if (status /= qf_ok) then
            vix_at = ieee_value(0.0_dp, ieee_quiet_nan)
            return
        end if
        vix_at = 100*sqrt(g/tau)
    end function vix_at

    ! X_T = c chi'^2(2 half_d, 2 mu) for X = 1/v started at 1/v0.
    pure subroutine chi_law(model, maturity, c, half_d, mu)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(out) :: c, half_d, mu

        c = cir_scale(model, maturity)
        half_d = 2*(model%kappa + model%epsilon**2)/model%epsilon**2
        mu = exp(-model%kappa*model%theta*maturity)/(model%v0*2*c)
    end subroutine chi_law

    pure real(dp) function cir_scale(model, s) result(c)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: s
        real(dp) :: kt

        kt = model%kappa*model%theta
        if (kt*s < 1.0e-8_dp) then
            c = 0.25_dp*model%epsilon**2*s*(1 - 0.5_dp*kt*s)
        else
            c = -0.25_dp*model%epsilon**2*expm1_(-kt*s)/kt
        end if
    end function cir_scale

    ! int_{t0}^{t1} E[v_s | v_{t0'} ...]: the integral of E[v_s | v_0 = v] over
    ! s in (t0, t1), by nested tanh-sinh in r with s = t0 + expm1(r)/A,
    ! A = epsilon^2 v + kappa theta + 1/(t1 - t0), which resolves the layer of
    ! width 1/(epsilon^2 v) near s = 0 when variance is high.
    pure subroutine integrated_variance(model, v, t0, t1, value, estimated_error, status)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: v, t0, t1
        real(dp), intent(out) :: value, estimated_error
        integer, intent(out) :: status
        real(dp) :: a, r, h, total, previous
        integer :: level, i, imax

        a = model%epsilon**2*v + model%kappa*model%theta + 1/(t1 - t0)
        r = log(1 + a*(t1 - t0))
        h = 0.5_dp
        imax = ceiling(4/h)
        total = 0
        do i = -imax, imax
            total = total + node(i*h)
        end do
        total = h*total
        previous = total
        status = qf_no_convergence
        do level = 2, 9
            previous = total
            h = 0.5_dp*h
            imax = ceiling(4/h)
            total = 0
            do i = -imax, imax
                if (mod(i, 2) == 0) cycle
                total = total + node(i*h)
            end do
            total = 0.5_dp*previous + h*total
            if (level >= 3 .and. abs(total - previous) <= 1.0e-13_dp*abs(total)) then
                status = qf_ok
                exit
            end if
        end do
        value = r*total
        estimated_error = r*abs(total - previous)
        if (.not. ieee_is_finite(value)) status = qf_no_convergence
    contains
        pure real(dp) function node(k)
            real(dp), intent(in) :: k
            real(dp) :: s, lo, wt, rr

            node = 0
            s = 0.5_dp*pi*sinh(k)
            lo = 1/(1 + exp(-2*s))
            wt = pi*cosh(k)*lo/(1 + exp(2*s))
            rr = r*lo
            if (wt <= 0 .or. rr <= 0) return
            node = wt*exp(rr)/a*three_halves_expected_variance(model, v, t0 + expm1_(rr)/a)
        end function node
    end subroutine integrated_variance

    ! int_0^1 t^n exp(-mu (1 - t)) dt for n > -1, mu >= 0; E[1/Y] = half of it
    ! for Y noncentral chi-square with 2n + 4 degrees of freedom and
    ! noncentrality 2 mu. For mu >= n + 40 the
    ! expansion (1/mu) sum_k (-n)_k / mu^k (from (1 - s/mu)^n, s = mu (1 - t))
    ! has decreasing terms and an exp(-mu) remainder; otherwise the Poisson(mu)
    ! mixture sum_j P(j) / (n + 1 + j) is summed outward from its mode.
    pure real(dp) function chi2_reciprocal_integral(n, mu) result(j_value)
        real(dp), intent(in) :: n, mu
        real(dp) :: t, s, w0, w, term
        integer :: k, jm, j

        ! The asymptotic series diverges: its smallest term, near k = mu - n, is
        ! about exp(-(mu - max(n, 0))). Past mu = max(n, 0) + 60 that is far below
        ! rounding; the sum also stops if the terms start to grow.
        if (mu >= max(n, 0.0_dp) + 60) then
            t = 1
            s = 1
            k = 0
            do
                term = t*(k - n)/mu
                if (k > n .and. abs(term) > abs(t)) exit
                t = term
                k = k + 1
                s = s + t
                if (abs(t) <= 1.0e-17_dp*abs(s) .and. k > n) exit
                if (k > 100000) exit
            end do
            j_value = s/mu
            return
        end if
        if (mu == 0) then
            j_value = 1/(n + 1)
            return
        end if
        jm = floor(mu)
        w0 = exp(-mu + jm*log(mu) - log_gamma(jm + 1.0_dp))
        s = w0/(n + 1 + jm)
        w = w0
        j = jm
        do
            w = w*mu/(j + 1)
            j = j + 1
            term = w/(n + 1 + j)
            s = s + term
            if (term <= 1.0e-18_dp*s) exit
        end do
        w = w0
        do j = jm - 1, 0, -1
            w = w*(j + 1)/mu
            term = w/(n + 1 + j)
            s = s + term
            if (term <= 1.0e-18_dp*s) exit
        end do
        j_value = s
    end function chi2_reciprocal_integral

    pure real(dp) function log1p_(x)
        real(dp), intent(in) :: x
        real(dp) :: u

        u = 1 + x
        if (u == 1) then
            log1p_ = x
        else
            log1p_ = log(u)*x/(u - 1)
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
end module qf_three_halves

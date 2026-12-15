! The 4/2 stochastic volatility model (Grasselli 2017):
!   dS/S = (r - q) dt + (a sqrt(v) + b/sqrt(v)) dW1,
!   dv = kappa (theta - v) dt + sigma sqrt(v) dW2,   d<W1, W2> = rho dt.
! b = 0 is Heston for the variance a^2 v; a = 0 is the 3/2 model for b^2/v.
! Instantaneous variance a^2 v + 2 a b + b^2/v.
!
! SPX options. Given the W2 path, ln(S_T/F_T) is Gaussian; Ito's formula for v
! and ln v turns int sqrt(v) dW2 and int dW2/sqrt(v) into v_T, ln v_T, int v
! and int 1/v, so
!   phi(u) = exp(L0) E[exp(c1 v_T + c2 ln v_T - mu int v - nu int 1/v)],
!   g = (i u + u^2 (1 - rho^2))/2, c1 = i u rho a/sigma, c2 = i u rho b/sigma,
!   mu = g a^2 - i u rho a kappa/sigma, nu = g b^2 + i u rho b (kappa theta - sigma^2/2)/sigma.
! A Bessel-index change (n = 2 kappa theta/sigma^2 - 1 -> j = sqrt(n^2 + 8 nu/sigma^2))
! removes int 1/v, a Girsanov change (kappa -> A = sqrt(kappa^2 + 2 mu sigma^2))
! removes int v, and what is left is a noncentral chi-square moment, a
! confluent hypergeometric function. After Kummer's transformation it is the
! 3/2 model's kernel (kummer_integral in qf_three_halves) with a complex
! argument. With b = 0, j = n, the moment is 1 and the transform is Heston's.
!
! VIX. VIX_T^2 = 1e4/tau int_T^{T+tau} E[a^2 v_s + 2 a b + b^2/v_s | v_T] ds,
! with E[1/v_s | v] a noncentral chi-square reciprocal moment. VIX is U-shaped
! in v_T when a, b > 0 (the b^2/v term falls, the a^2 v term rises), so a
! strike can cut it twice. b = 0 is delegated to the Heston VIX pricers.
module qf_four_two
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_expired, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_heston, only: heston_parameters
    use qf_vix_futures, only: noncentral_chi2_density, heston_vix_future_result, heston_vix_future, &
        heston_vix_option_result, heston_vix_option_strip
    use qf_three_halves, only: kummer_integral, complex_log_gamma, chi2_reciprocal_integral, three_halves_parameters
    implicit none
    private
    real(dp), parameter :: pi = acos(-1.0_dp)
    complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)

    type, public :: four_two_parameters
        real(dp) :: v0, kappa, theta, sigma, rho, a, b
    end type four_two_parameters

    type, public :: four_two_result
        real(dp) :: price, estimated_error
        integer :: status, evaluations
    end type four_two_result

    type, public :: four_two_vix_future_result
        real(dp) :: price            ! E[VIX_T], index points
        real(dp) :: expected_square  ! E[VIX_T^2], points^2
        real(dp) :: vix_variance     ! expected_square - price^2
        real(dp) :: estimated_error  ! quadrature error estimate, points
        integer :: status
    end type four_two_vix_future_result

    type, public :: four_two_vix_option_result
        real(dp) :: price            ! present value, index points
        real(dp) :: futures          ! E[VIX_T] for the same expiry, index points
        real(dp) :: estimated_error  ! quadrature error estimate of price
        integer :: status
    end type four_two_vix_option_result

    ! Chebyshev interpolant of ln VIX^2 in ln v on [xa, xb], built per call.
    type :: vix_table
        real(dp) :: xa = 0, xb = 0, tau = 0
        integer :: n = 0
        real(dp), allocatable :: coef(:)
    end type vix_table

    public :: four_two_valid, four_two_cf, four_two_price, four_two_price_strip
    public :: four_two_expected_variance, four_two_vix_squared, four_two_vix_future
    public :: four_two_vix_option, four_two_vix_option_strip, four_two_from_three_halves
contains
    ! v0, kappa, theta, sigma > 0, |rho| <= 1, a, b >= 0, a + b > 0. With b > 0,
    ! also 2 kappa theta > sigma^2 (v stays positive and E[1/v] is finite) and
    ! 2 (kappa theta + rho sigma b) > sigma^2 (the same under the share measure,
    ! which makes the forward a true martingale).
    pure elemental logical function four_two_valid(model) result(ok)
        type(four_two_parameters), intent(in) :: model

        ok = all(ieee_is_finite([model%v0, model%kappa, model%theta, model%sigma, model%rho, model%a, model%b]))
        if (.not. ok) return
        ok = model%v0 > 0 .and. model%v0 <= 100 .and. model%kappa > 0 .and. model%kappa <= 1.0e4_dp .and. &
            model%theta > 0 .and. model%theta <= 100 .and. model%sigma > 0 .and. model%sigma <= 100 .and. &
            abs(model%rho) <= 1 .and. model%a >= 0 .and. model%a <= 100 .and. model%b >= 0 .and. &
            model%b <= 100 .and. model%a + model%b > 0
        if (ok .and. model%b > 0) ok = 2*model%kappa*model%theta > model%sigma**2 .and. &
            2*(model%kappa*model%theta + model%rho*model%sigma*model%b) > model%sigma**2
    end function four_two_valid

    ! E[exp(i u ln(S_T/F_T))] for complex u with Im u in [-1, 0]. estimated_error
    ! is the change at the last quadrature refinement (0 when b = 0).
    pure elemental subroutine four_two_cf(u, model, maturity, value, estimated_error, status)
        complex(dp), intent(in) :: u
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        complex(dp), intent(out) :: value
        real(dp), intent(out) :: estimated_error
        integer, intent(out) :: status
        complex(dp) :: g, c1, c2, mu, nu, j, aa, lam, dd, e, ome, den, z, s, alpha, ck, logp
        real(dp) :: x, n, t, kap, kt, sg, rho

        value = cmplx(ieee_value(0.0_dp, ieee_quiet_nan), 0.0_dp, dp)
        estimated_error = real(value)
        status = qf_invalid
        if (.not. four_two_valid(model)) return
        if (.not. (ieee_is_finite(real(u)) .and. ieee_is_finite(aimag(u)))) return
        if (aimag(u) > 0 .or. aimag(u) < -1 .or. abs(real(u)) > 1.0e8_dp) return
        if (.not. ieee_is_finite(maturity) .or. maturity < 0 .or. maturity > 1.0e3_dp) return
        status = qf_ok
        estimated_error = 0
        if (maturity == 0) then
            value = 1
            return
        end if
        t = maturity
        kap = model%kappa
        kt = model%kappa*model%theta
        sg = model%sigma
        rho = model%rho
        x = 4*model%v0/sg**2
        n = 2*kt/sg**2 - 1
        g = 0.5_dp*(ci*u + u*u*(1 - rho**2))
        c1 = ci*u*rho*model%a/sg
        c2 = ci*u*rho*model%b/sg
        mu = g*model%a**2 - ci*u*rho*model%a*kap/sg
        nu = g*model%b**2 + ci*u*rho*(model%b/sg)*(kt - 0.5_dp*sg**2)
        if (model%b > 0) then
            j = sqrt(n*n + 8*nu/sg**2)
        else
            j = n
        end if
        aa = sqrt(kap**2 + 2*mu*sg**2)
        lam = -0.25_dp*c1*sg**2
        dd = 0.25_dp*(aa - kap)
        e = exp(-aa*t)
        ome = 2*exp(-0.5_dp*aa*t)*sinh(0.5_dp*aa*t)           ! 1 - e without cancellation
        den = 0.5_dp*((aa + kap) + (aa - kap)*e) + 2*lam*ome
        s = 0.5_dp*(n - j) + c2
        ! Terms in v0, then in T, then the powers. The v0 terms combine
        ! (lam - D) x - c1 v0 ... into one cancellation-free product.
        logp = x*(lam - dd)*ome*(0.5_dp*(aa + kap) + 2*lam)/den &
            - c1*kt*t + c2*kap*t - 2*model%a*model%b*g*t + 0.5_dp*(n - j)*kap*t - dd*(2*j + 2)*t &
            + s*(log(2*ome) - log(den) - log(x)) + (j + 1)*(log(aa) - log(den))
        if (model%b == 0) then
            value = exp(logp)
            if (.not. (ieee_is_finite(real(value)) .and. ieee_is_finite(aimag(value)))) status = qf_no_convergence
            return
        end if
        ! Gamma(j+1+s)/Gamma(j+1) M(j+1+s, j+1, z) = exp(z) K(-s, j+s, z), with
        ! K(alpha, c, w) = Gamma(c+1)/Gamma(alpha+c+1) M(alpha, alpha+c+1, -w).
        z = x*e*aa**2/(2*ome*den)
        alpha = -s
        ck = j + s
        if (real(alpha) <= -1 .or. real(ck) <= 0) then
            status = qf_invalid
            return
        end if
        ! logp already holds exp(z) (in the v0 term), so the rest is K.
        call kummer_integral(alpha, ck, z, logp - complex_log_gamma(alpha + 1), value, estimated_error, status)
    end subroutine four_two_cf

    pure elemental function four_two_price(side, spot, strike, maturity, rate, dividend_yield, model, &
            tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot, strike, maturity, rate, dividend_yield
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        type(four_two_result) :: out
        type(four_two_result) :: strip(1)
        integer :: evaluations

        if (present(tolerance)) then
            call four_two_price_strip([side], spot, [strike], maturity, rate, dividend_yield, model, strip, &
                evaluations, tolerance)
        else
            call four_two_price_strip([side], spot, [strike], maturity, rate, dividend_yield, model, strip, &
                evaluations)
        end if
        out = strip(1)
    end function four_two_price

    ! European options on one expiry by the Lewis formula
    !   call = df (F - sqrt(F K)/pi int_0^inf Re[exp(i u k) phi(u - i/2)]/(u^2 + 1/4) du),
    ! k = ln(F/K), puts by parity, with the exp-sinh quadrature of
    ! three_halves_price_strip; U is set by the larger of the current and
    ! long-run instantaneous variance.
    pure subroutine four_two_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, &
            evaluations, tolerance)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(four_two_parameters), intent(in) :: model
        type(four_two_result), intent(out) :: out(:)
        integer, intent(out) :: evaluations
        real(dp), intent(in), optional :: tolerance
        real(dp), allocatable :: logk(:), total(:), previous(:), scale(:)
        logical, allocatable :: use(:)
        real(dp) :: tol, fwd, df, uscale, h, tlo, thi, nan, cut, bound1, bound2, var0, varl
        integer :: n, j, level, i, imin, imax, status
        logical :: failed

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = four_two_result(nan, nan, qf_invalid, 0)
        evaluations = 0
        n = size(strike)
        if (size(side) /= n .or. size(out) /= n) return
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol) .or. tol < 1.0e-13_dp .or. tol > 1.0e-3_dp) return
        if (.not. four_two_valid(model)) return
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
        var0 = model%a**2*model%v0 + 2*model%a*model%b + model%b**2/model%v0
        varl = model%a**2*model%theta + 2*model%a*model%b + model%b**2/model%theta
        uscale = 1/sqrt(maturity*max(var0, varl, 1.0e-6_dp))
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
                ! The confirming probe lies far out, where |phi| has underflowed
                ! and the Kummer integral can fail (u ~ 3e4 near the Feller
                ! boundary). With the tail already below cut, a failure there
                ! counts as negligible.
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
            call four_two_cf(cmplx(u, -0.5_dp, dp), model, maturity, phi, err, st)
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
            call four_two_cf(cmplx(u, -0.5_dp, dp), model, maturity, phi, err, st)
            calls = calls + 1
            if (st /= qf_ok) then
                fail = .true.
                return
            end if
            where (use) acc = acc + jac*real(exp(ci*u*logk)*phi)/(u*u + 0.25_dp)
        end subroutine add
    end subroutine four_two_price_strip

    ! ---------------------------------------------------------------- VIX ---
    ! E[a^2 v_s + 2 a b + b^2/v_s | v_0 = variance], the expected instantaneous
    ! variance at horizon s >= 0. E[1/v_s | v] = J/(2 c_s) with
    ! c_s = sigma^2 (1 - exp(-kappa s))/(4 kappa), J = int_0^1 t^m exp(-mu (1-t)) dt,
    ! m = 2 kappa theta/sigma^2 - 2 > -1, mu = v exp(-kappa s)/(2 c_s).
    pure elemental real(dp) function four_two_expected_variance(model, variance, horizon) result(e)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: variance, horizon

        e = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. four_two_valid(model)) return
        if (.not. (variance > 0 .and. variance < 1.0e12_dp .and. horizon >= 0 .and. horizon < 1.0e4_dp)) return
        e = model%a**2*(model%theta + (variance - model%theta)*exp(-model%kappa*horizon)) + 2*model%a*model%b
        if (model%b > 0) e = e + model%b**2*inverse_moment(model, variance, horizon)
    end function four_two_expected_variance

    ! VIX_T^2 (points^2) given v_T = variance; horizon defaults to 30 days.
    pure elemental real(dp) function four_two_vix_squared(model, variance, horizon) result(g)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: variance
        real(dp), intent(in), optional :: horizon
        real(dp) :: tau, err
        integer :: status

        g = ieee_value(0.0_dp, ieee_quiet_nan)
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. four_two_valid(model)) return
        if (.not. (variance > 0 .and. variance < 1.0e8_dp .and. tau > 0 .and. tau <= 10)) return
        call integrated_variance(model, variance, 0.0_dp, tau, g, err, status)
        if (status /= qf_ok) then
            g = ieee_value(0.0_dp, ieee_quiet_nan)
            return
        end if
        g = 1.0e4_dp*g/tau
    end function four_two_vix_squared

    ! VIX futures price E[VIX_T]: VIX_T as a function of v_T integrated against
    ! the noncentral chi-square law of v_T by nested tanh-sinh. The expected
    ! square comes from the tower property, independently of that integral.
    pure function four_two_vix_future(model, maturity, horizon) result(out)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(four_two_vix_future_result) :: out
        type(vix_table) :: table
        real(dp) :: tau

        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        call future_with_table(model, maturity, tau, out, table)
    end function four_two_vix_future

    pure subroutine future_with_table(model, maturity, tau, out, table)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, tau
        type(four_two_vix_future_result), intent(out) :: out
        type(vix_table), intent(out) :: table
        type(heston_vix_future_result) :: hf
        real(dp) :: nan, c, half_d, mu, mean, total, previous, h, err, sq
        integer :: level, i, imax, status
        logical :: fail

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = four_two_vix_future_result(nan, nan, nan, nan, qf_invalid)
        table%tau = tau
        if (.not. four_two_valid(model)) return
        if (.not. (maturity >= 0 .and. maturity <= 100 .and. tau > 0 .and. tau <= 10)) return
        if (model%b == 0) then
            hf = heston_vix_future(heston_equivalent(model), maturity, tau)
            out = four_two_vix_future_result(hf%price, hf%expected_square, hf%vix_variance, hf%estimated_error, &
                hf%status)
            return
        end if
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
            real(dp) :: s, lo, hi, wt, zz, g

            node = 0
            s = 0.5_dp*pi*sinh(k)
            lo = 1/(1 + exp(-2*s))
            hi = 1/(1 + exp(2*s))
            wt = pi*cosh(k)*lo*hi
            if (wt <= 0 .or. hi <= 0) return
            zz = mean*lo/hi
            if (.not. (zz > 0 .and. zz < huge(1.0_dp))) return
            g = wt*mean/(hi*hi)*noncentral_chi2_density(zz, half_d, mu)
            if (g <= 1.0e-19_dp) return
            node = g*vix_fast(table, model, c*zz)
        end function node
    end subroutine future_with_table

    pure elemental function four_two_vix_option(side, model, strike, maturity, rate, horizon) result(out)
        integer, intent(in) :: side
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: strike, maturity, rate
        real(dp), intent(in), optional :: horizon
        type(four_two_vix_option_result) :: out
        type(four_two_vix_option_result) :: strip(1)

        if (present(horizon)) then
            call four_two_vix_option_strip([side], model, [strike], maturity, rate, strip, horizon)
        else
            call four_two_vix_option_strip([side], model, [strike], maturity, rate, strip)
        end if
        out = strip(1)
    end function four_two_vix_option

    ! European VIX options on one expiry (present values, index points). With
    ! z = v_T/c, VIX(z) falls then rises (or only falls when a = 0). Its minimum
    ! z_min is found by golden section in ln z. A strike at or below the minimum
    ! makes the call a forward; otherwise it cuts VIX at z1 < z_min < z2 (z2
    ! infinite when VIX never climbs back), found by bisection. Puts integrate
    ! over (z1, z2), calls over (0, z1) and (z2, inf). All searches stay inside
    ! the VIX table's range (the law of z, mean -/+ 12 standard deviations,
    ! clipped below where ~1e-16 of the mass is left). A crossing beyond it is
    ! not located: the put then runs to 0 or infinity on that side and the
    ! call's piece starts at the edge. The payoffs are max(., 0), so the kink
    ! left inside the domain sits where the law has almost no mass.
    pure subroutine four_two_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(four_two_vix_option_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        type(four_two_vix_future_result) :: fut
        type(heston_vix_option_result), allocatable :: ho(:)
        real(dp) :: tau, nan, c, half_d, mu, mean, df, k, zmin, vmin, z1, z2, lo, hi, total, err, zlo, zhi
        integer :: j, status
        logical :: fail, upper, edge1, edge2
        type(vix_table) :: table

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = four_two_vix_option_result(nan, nan, nan, qf_invalid)
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. (ieee_is_finite(rate) .and. abs(rate*maturity) <= 40)) return
        if (.not. four_two_valid(model)) return
        if (model%b == 0) then
            allocate(ho(size(strike)))
            call heston_vix_option_strip(side, heston_equivalent(model), strike, maturity, rate, ho, tau)
            out%price = ho%price
            out%futures = ho%futures
            out%estimated_error = ho%estimated_error
            out%status = ho%status
            return
        end if
        call future_with_table(model, maturity, tau, fut, table)
        if (fut%status /= qf_ok) then
            if (fut%status /= qf_invalid) out%status = fut%status
            return
        end if
        df = exp(-rate*maturity)
        vmin = 0
        zmin = 1
        upper = .false.
        if (maturity > 0) then
            call chi_law(model, maturity, c, half_d, mu)
            mean = 2*half_d + 2*mu
            zlo = exp(table%xa)/c
            zhi = exp(table%xb)/c
            call vix_minimum(zmin, vmin, upper, fail)
            if (fail) then
                out%status = qf_no_convergence
                return
            end if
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
            if (k <= vmin) then                 ! VIX_T >= K always: the call is a forward
                out(j)%price = merge(df*(fut%price - k), 0.0_dp, side(j) == qf_call)
                out(j)%estimated_error = df*fut%estimated_error
                out(j)%status = qf_ok
                cycle
            end if
            ! z1 below the minimum, where VIX falls through K.
            call crossing(k, zmin, -1, z1, edge1, fail)
            z2 = huge(1.0_dp)
            edge2 = .true.
            if (.not. fail .and. upper) call crossing(k, zmin, 1, z2, edge2, fail)
            if (fail) then
                out(j)%status = qf_no_convergence
                cycle
            end if
            out(j)%status = qf_ok
            out(j)%estimated_error = 0
            if (side(j) == qf_put) then
                call piece(k, qf_put, merge(0.0_dp, z1, edge1), merge(huge(1.0_dp), z2, edge2), total, err, status)
                out(j)%price = df*total
                out(j)%estimated_error = df*err
                out(j)%status = status
            else
                call piece(k, qf_call, 0.0_dp, z1, lo, err, status)
                out(j)%estimated_error = df*err
                out(j)%status = status
                hi = 0
                if (z2 < huge(1.0_dp)) then
                    call piece(k, qf_call, z2, huge(1.0_dp), hi, err, status)
                    out(j)%estimated_error = out(j)%estimated_error + df*err
                    if (status /= qf_ok) out(j)%status = status
                end if
                out(j)%price = df*(lo + hi)
            end if
        end do
    contains
        ! Minimum of VIX over z by golden section in ln z, after a coarse scan.
        ! upper is false when the minimum sits at the right end of the scan
        ! (VIX keeps falling: a = 0), so there is no crossing above it.
        pure subroutine vix_minimum(zm, vm, has_upper, bad)
            real(dp), intent(out) :: zm, vm
            logical, intent(out) :: has_upper, bad
            real(dp), parameter :: gr = 0.5_dp*(sqrt(5.0_dp) - 1)
            real(dp) :: xs(41), vs(41), xa, xb, x1, x2, f1, f2
            integer :: i, im, it

            bad = .false.
            do i = 1, 41
                xs(i) = log(zlo) + (log(zhi) - log(zlo))*(i - 1)/40.0_dp
                vs(i) = vix_fast(table, model, c*exp(xs(i)))
                if (.not. ieee_is_finite(vs(i))) then
                    bad = .true.
                    return
                end if
            end do
            im = minloc(vs, 1)
            has_upper = im < 41
            if (.not. has_upper) then
                zm = exp(xs(41))
                vm = vs(41)
                return
            end if
            if (im == 1) then               ! still falling at the left end: VIX is above every strike there
                zm = exp(xs(1))
                vm = vs(1)
                return
            end if
            xa = xs(im - 1)
            xb = xs(im + 1)
            x1 = xb - gr*(xb - xa)
            x2 = xa + gr*(xb - xa)
            f1 = vix_fast(table, model, c*exp(x1))
            f2 = vix_fast(table, model, c*exp(x2))
            do it = 1, 80
                if (f1 < f2) then
                    xb = x2
                    x2 = x1
                    f2 = f1
                    x1 = xb - gr*(xb - xa)
                    f1 = vix_fast(table, model, c*exp(x1))
                else
                    xa = x1
                    x1 = x2
                    f1 = f2
                    x2 = xa + gr*(xb - xa)
                    f2 = vix_fast(table, model, c*exp(x2))
                end if
                if (xb - xa <= 1.0e-10_dp) exit
            end do
            zm = exp(0.5_dp*(xa + xb))
            vm = min(f1, f2, vix_fast(table, model, c*zm))
            bad = .not. ieee_is_finite(vm)
        end subroutine vix_minimum

        ! The z where VIX = kk, below (dir = -1) or above (dir = 1) zm; the range
        ! edge, with at_edge set, if VIX stays below kk up to it.
        pure subroutine crossing(kk, zm, dir, zc, at_edge, bad)
            real(dp), intent(in) :: kk, zm
            integer, intent(in) :: dir
            real(dp), intent(out) :: zc
            logical, intent(out) :: at_edge, bad
            real(dp) :: za, zb, zs, vz
            integer :: it

            bad = .false.
            at_edge = .false.
            za = zm
            zb = zm
            do it = 1, 400
                if (dir < 0) then
                    zb = max(0.25_dp*zb, zlo)
                else
                    zb = min(4*zb, zhi)
                end if
                vz = vix_fast(table, model, c*zb)
                if (.not. ieee_is_finite(vz)) then
                    bad = .true.
                    return
                end if
                if (vz > kk) exit
                if (zb == zlo .or. zb == zhi) then
                    zc = zb
                    at_edge = .true.
                    return
                end if
                za = zb
            end do
            ! VIX(za) <= kk < VIX(zb)
            do it = 1, 200
                zs = sqrt(za*zb)
                vz = vix_fast(table, model, c*zs)
                if (.not. ieee_is_finite(vz)) then
                    bad = .true.
                    return
                end if
                if (vz > kk) then
                    zb = zs
                else
                    za = zs
                end if
                if (abs(zb - za) <= 1.0e-14_dp*max(za, zb)) exit
            end do
            zc = sqrt(za*zb)
        end subroutine crossing

        ! int over (za, zb) of max(sd (VIX - kk), 0) times the density, by
        ! tanh-sinh; zb = huge means (za, inf).
        pure subroutine piece(kk, sd, za, zb, value, error, st)
            real(dp), intent(in) :: kk, za, zb
            integer, intent(in) :: sd
            real(dp), intent(out) :: value, error
            integer, intent(out) :: st
            real(dp) :: hh, tot, prev
            integer :: lev, ii, im
            logical :: bad

            bad = .false.
            hh = 0.5_dp
            im = ceiling(4/hh)
            tot = 0
            do ii = -im, im
                tot = tot + pnode(ii*hh, kk, sd, za, zb)
            end do
            tot = hh*tot
            prev = tot
            st = qf_no_convergence
            do lev = 2, 9
                prev = tot
                hh = 0.5_dp*hh
                im = ceiling(4/hh)
                tot = 0
                do ii = -im, im
                    if (mod(ii, 2) == 0) cycle
                    tot = tot + pnode(ii*hh, kk, sd, za, zb)
                end do
                tot = 0.5_dp*prev + hh*tot
                bad = .not. ieee_is_finite(tot)
                if (bad) exit
                ! Absolute floor 1e-14 of the future: a crossing below the table's
                ! range leaves the payoff's kink inside the piece (0, z_lo), worth
                ! ~1e-9 points, where tanh-sinh converges only algebraically.
                if (lev >= 3 .and. abs(tot - prev) <= 1.0e-12_dp*max(abs(tot), 1.0e-2_dp*fut%price)) then
                    st = qf_ok
                    exit
                end if
            end do
            value = tot
            error = abs(tot - prev)
        end subroutine piece

        ! One tanh-sinh node of piece, both abscissae folded in.
        pure real(dp) function pnode(kk2, kk, sd, za, zb)
            real(dp), intent(in) :: kk2, kk, za, zb
            integer, intent(in) :: sd
            real(dp) :: s, lo2, hi2, wt, zz, dz, g, sc

            pnode = 0
            s = 0.5_dp*pi*sinh(kk2)
            lo2 = 1/(1 + exp(-2*s))
            hi2 = 1/(1 + exp(2*s))
            wt = pi*cosh(kk2)*lo2*hi2
            if (wt <= 0) return
            if (zb >= huge(1.0_dp)) then
                if (hi2 <= 0) return
                ! Length scale of (za, inf): the mean when za is below it; past it,
                ! the tail's decay length var/(za - mean), at least 2 (the chi-square
                ! tail is ~exp(-z/2)). With the mean as scale, a crossing far in the
                ! tail left all the mass in a layer the nodes did not resolve.
                sc = mean
                if (za > mean) sc = max(2.0_dp, min(mean, (4*half_d + 8*mu)/(za - mean)))
                zz = za + sc*lo2/hi2
                dz = sc/(hi2*hi2)
            else
                zz = za + (zb - za)*lo2
                dz = zb - za
            end if
            if (.not. (zz > 0 .and. zz < huge(1.0_dp))) return
            g = wt*dz*noncentral_chi2_density(zz, half_d, mu)
            if (g <= 1.0e-19_dp*max(1.0_dp, kk)) return
            pnode = g*max(sd*(vix_fast(table, model, c*zz) - kk), 0.0_dp)
        end function pnode
    end subroutine four_two_vix_option_strip

    ! Heston parameters for the variance a^2 v (b = 0).
    ! The 4/2 model whose b^2/v part is the given 3/2 model (exact when a = 0):
    ! v0 = b^2/v0', kappa = kappa' theta', theta = b^2 (kappa' + eps^2)/(kappa' theta'),
    ! sigma = eps b, rho = -rho'. A start for the 4/2 fit in the 3/2 basin, where
    ! rho > 0 gives the 3/2 term negative leverage.
    pure elemental type(four_two_parameters) function four_two_from_three_halves(model, b, a) result(m)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: b
        real(dp), intent(in), optional :: a
        real(dp) :: aa

        aa = 0
        if (present(a)) aa = a
        m = four_two_parameters(b**2/model%v0, model%kappa*model%theta, &
            b**2*(model%kappa + model%epsilon**2)/(model%kappa*model%theta), model%epsilon*b, -model%rho, aa, b)
    end function four_two_from_three_halves

    pure type(heston_parameters) function heston_equivalent(model) result(h)
        type(four_two_parameters), intent(in) :: model

        h = heston_parameters(model%a**2*model%v0, model%kappa, model%a**2*model%theta, model%a*model%sigma, &
            model%rho)
    end function heston_equivalent

    ! v_T = c chi'^2(2 half_d, 2 mu) for v started at v0.
    pure subroutine chi_law(model, maturity, c, half_d, mu)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(out) :: c, half_d, mu

        c = cir_scale(model, maturity)
        half_d = 2*model%kappa*model%theta/model%sigma**2
        mu = model%v0*exp(-model%kappa*maturity)/(2*c)
    end subroutine chi_law

    pure real(dp) function cir_scale(model, s) result(c)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: s

        c = -0.25_dp*model%sigma**2*expm1_(-model%kappa*s)/model%kappa
    end function cir_scale

    ! E[1/v_s | v_0 = v], s >= 0.
    pure real(dp) function inverse_moment(model, v, s) result(e)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: v, s
        real(dp) :: c

        if (s <= 0) then
            e = 1/v
            return
        end if
        c = cir_scale(model, s)
        e = chi2_reciprocal_integral(2*model%kappa*model%theta/model%sigma**2 - 2, &
            v*exp(-model%kappa*s)/(2*c))/(2*c)
    end function inverse_moment

    ! int_{t0}^{t1} E[a^2 v_s + 2 a b + b^2/v_s | v_0 = v] ds. The v and constant
    ! terms are closed form; the 1/v term is nested tanh-sinh in r with
    ! s = t0 + expm1(r)/A, A = sigma^2/v + kappa + 1/(t1 - t0), which resolves the
    ! layer of width v/sigma^2 near s = 0 when variance is low.
    pure subroutine integrated_variance(model, v, t0, t1, value, estimated_error, status)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: v, t0, t1
        real(dp), intent(out) :: value, estimated_error
        integer, intent(out) :: status
        real(dp) :: aa, r, h, total, previous, lin
        integer :: level, i, imax

        lin = model%a**2*(model%theta*(t1 - t0) + (v - model%theta)*exp(-model%kappa*t0)* &
            (-expm1_(-model%kappa*(t1 - t0)))/model%kappa) + 2*model%a*model%b*(t1 - t0)
        value = lin
        estimated_error = 0
        status = qf_ok
        if (model%b == 0) return
        aa = model%sigma**2/v + model%kappa + 1/(t1 - t0)
        r = log(1 + aa*(t1 - t0))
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
        value = lin + model%b**2*r*total
        estimated_error = model%b**2*r*abs(total - previous)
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
            node = wt*exp(rr)/aa*inverse_moment(model, v, t0 + expm1_(rr)/aa)
        end function node
    end subroutine integrated_variance

    ! Chebyshev interpolant of ln VIX^2 against ln v over the v_T values that
    ! carry the law of v_T (mean -/+ 12 standard deviations of v_T/c, clipped),
    ! as in qf_three_halves: Lobatto points of degree 16 doubling to 256, accepted
    ! at 1e-12 against direct quadrature between the nodes.
    pure subroutine build_table(model, tau, c, half_d, mu, table)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: tau, c, half_d, mu
        type(vix_table), intent(out) :: table
        real(dp) :: f(0:256), mean, sd, zlo, zhi, x, err, g, worst
        integer :: n, j, i, status
        logical :: ok

        table%tau = tau
        mean = 2*half_d + 2*mu
        sd = sqrt(4*half_d + 16*mu)
        ! Near z = 0 the law has P(z < eps mean) ~ eps^half_d. Near the Feller
        ! boundary half_d -> 1 and 1e-4 of the mean leaves ~1e-4 of the mass
        ! below the table; exp(-37/half_d) leaves ~1e-16.
        zlo = max(min(1.0e-4_dp, exp(-37/half_d))*mean, mean - 12*sd)
        zhi = mean + 12*sd + 40
        table%xa = log(c*zlo)
        table%xb = log(c*zhi)
        n = 16
        do j = 0, n
            call sample(256/n*j, f(256/n*j), ok)
            if (.not. ok) then
                table%n = 0
                return
            end if
        end do
        do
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
    ! direct quadrature outside it (NaN if that fails).
    pure real(dp) function vix_fast(table, model, variance)
        type(vix_table), intent(in) :: table
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: variance
        real(dp) :: x, g, err
        integer :: status

        vix_fast = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. (variance > 0 .and. variance < 1.0e12_dp)) return
        x = log(variance)
        if (table%n > 0 .and. x >= table%xa .and. x <= table%xb) then
            vix_fast = exp(0.5_dp*clenshaw(table, x))
        else
            call integrated_variance(model, variance, 0.0_dp, table%tau, g, err, status)
            if (status == qf_ok .and. g > 0) vix_fast = 100*sqrt(g/table%tau)
        end if
    end function vix_fast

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
end module qf_four_two

! VIX futures: model-free replication from the SPX forward variance and VIX
! options (Carr-Wu; Hulsbusch-Kraftschik, Theorem 1), the classical Jensen upper
! bound, and the Heston price E[sqrt(a v_T + b)] by Laplace-transform quadrature.
module qf_vix_futures
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_outside_bounds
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

    public :: vix_forward_variance, vix_futures_replication
    public :: heston_vix_future, cir_expected_sqrt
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
        real(dp) :: tau, a, b, x, mean_v, es, err
        integer :: status

        out = heston_vix_future_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. all(ieee_is_finite([tau, model%kappa, model%theta]))) return
        if (tau <= 0.0_dp .or. tau > 1.0e3_dp .or. model%kappa < 0.0_dp .or. model%theta < 0.0_dp) return
        x = model%kappa*tau
        if (x < 1.0e-8_dp) then
            a = 1.0_dp - 0.5_dp*x
        else
            a = -expm1_(-x)/x
        end if
        b = model%theta*(1.0_dp - a)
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
        real(dp) :: m, c, decay, ez, u0, h, total, previous, k, sh, ch, e, x, xc, w, f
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
        u0 = 1.0_dp/sqrt(ez)
        h = 0.5_dp
        previous = huge(1.0_dp)
        total = 0.0_dp
        do level = 1, 10
            total = 0.0_dp
            jmax = ceiling(4.0_dp/h)
            do j = -jmax, jmax
                k = j*h
                sh = sinh(k)
                ch = cosh(k)
                e = exp(-pi*abs(sh))
                if (sh >= 0.0_dp) then
                    xc = e/(1.0_dp + e)
                    x = 1.0_dp/(1.0_dp + e)
                else
                    x = e/(1.0_dp + e)
                    xc = 1.0_dp/(1.0_dp + e)
                end if
                if (x <= 0.0_dp .or. xc <= 0.0_dp) cycle
                w = h*pi*ch*x*xc            ! dx/dk
                f = integrand(x, xc)
                total = total + w*f
            end do
            if (level > 2 .and. abs(total - previous) <= 1.0e-13_dp*abs(total)) exit
            previous = total
            h = 0.5_dp*h
        end do
        value = total/sqrt(pi)
        estimated_error = abs(total - previous)/sqrt(pi)
    contains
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

! Schobel-Zhu (Stein-Stein with correlation): Ornstein-Uhlenbeck volatility
!   dS/S = (r - q) dt + sigma_t dW1,  d sigma = kappa (theta - sigma) dt + nu dW2,
!   d<W1, W2> = rho dt.
! The variance is sigma^2, so sigma may change sign; only sigma^2 matters.
!
! SPX: x = ln(S_T/F) has E[e^{i u x}] = exp(A + B sigma0 + C sigma0^2 / 2),
! with, for beta = kappa - rho nu i u, d = sqrt(beta^2 + nu^2 (u^2 + i u)),
! g = (beta - d)/(beta + d),
!   C = (beta - d)/nu^2 (1 - e^{-2 d T})/(1 - g e^{-2 d T}),
!   B = kappa theta (beta - d)/(d nu^2) (1 - e^{-d T})^2/(1 - g e^{-2 d T}),
!   A = int_0^T [kappa theta B + nu^2 (B^2 + C)/2] ds,
! where int C has the Heston-like closed form and int B, int B^2 are
! integrated by Gauss-Legendre on a grid graded toward s = 0 (the boundary
! layer has width 1/Re d). Options use the Lewis formula (qf_lewis).
!
! VIX: with tau = 30 days, VIX_T^2 / 1e4 = (1/tau) int_T^{T+tau} E[sigma_s^2 | sigma_T] ds
!   = a2 sigma_T^2 + a1 sigma_T + a0,
! a2 = e2, a1 = 2 theta (e1 - e2), a0 = theta^2 (1 - 2 e1 + e2) + nu^2 (1 - e2)/(2 kappa),
! e1 = (1 - e^{-kappa tau})/(kappa tau), e2 = (1 - e^{-2 kappa tau})/(2 kappa tau),
! and sigma_T is Gaussian with mean theta + (sigma0 - theta) e^{-kappa T} and
! variance nu^2 (1 - e^{-2 kappa T})/(2 kappa). Futures and options are
! one-dimensional Gaussian integrals, split at the strike's roots of the
! quadratic and done by Gauss-Legendre on [-12, 12] standard deviations.
! rho does not enter VIX prices.
module qf_schobel_zhu
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put, qf_expired
    use qf_vix, only: vix_term_30d
    use qf_lewis, only: lewis_strip
    implicit none
    private
    integer, parameter :: ngl = 16
    real(dp), parameter :: pi = acos(-1.0_dp), zmax = 12

    type, public :: sz_parameters
        real(dp) :: sigma0, kappa, theta, nu, rho
    end type sz_parameters

    type, public :: sz_result
        real(dp) :: price, estimated_error
        integer :: status
    end type sz_result

    type, public :: sz_vix_result
        real(dp) :: price          ! option present value, or the future
        real(dp) :: future         ! E[VIX_T]
        real(dp) :: expected_square  ! E[VIX_T^2]
        integer :: status
    end type sz_vix_result

    public :: sz_valid, sz_cf, sz_price_strip, sz_vix_future, sz_vix_option_strip
contains
    pure elemental logical function sz_valid(m)
        type(sz_parameters), intent(in) :: m

        sz_valid = all(ieee_is_finite([m%sigma0, m%kappa, m%theta, m%nu, m%rho]))
        if (sz_valid) sz_valid = abs(m%sigma0) < 10 .and. m%kappa > 1.0e-8_dp .and. m%kappa < 1.0e3_dp .and. &
            abs(m%theta) < 10 .and. m%nu > 1.0e-8_dp .and. m%nu < 50 .and. abs(m%rho) <= 1
    end function sz_valid

    ! E[e^{i u ln(S_T/F)}] at complex u.
    pure subroutine sz_cf(u, model, maturity, value, status)
        complex(dp), intent(in) :: u
        type(sz_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        complex(dp), intent(out) :: value
        integer, intent(out) :: status
        complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)
        complex(dp) :: beta, d, g, cc, bb, intc, intb, intb2, a, bs, r
        real(dp) :: x(ngl), w(ngl), lo, hi, layer, s
        real(dp) :: kt, nu2
        integer :: piece, i

        value = 0
        status = qf_invalid
        if (.not. sz_valid(model) .or. .not. ieee_is_finite(maturity) .or. maturity < 0) return
        if (.not. (ieee_is_finite(real(u)) .and. ieee_is_finite(aimag(u)))) return
        if (maturity == 0) then
            value = 1
            status = qf_ok
            return
        end if
        nu2 = model%nu**2
        kt = model%kappa*model%theta
        beta = model%kappa - model%rho*model%nu*ci*u
        d = sqrt(beta*beta + nu2*(u*u + ci*u))
        if (real(d) < 0) d = -d
        ! r = (beta - d)/nu^2 without cancellation when nu is small.
        r = -(u*u + ci*u)/(beta + d)
        g = r*nu2/(beta + d)
        cc = c_of(maturity)
        bb = b_of(maturity)
        intc = r*maturity - (log1p_c(-g*exp(-2*d*maturity)) - log1p_c(-g))/nu2
        ! int B and int B^2 on pieces [0, layer/16], then geometric x4.
        call gauss_legendre(x, w)
        layer = 1/max(real(d), 1.0e-12_dp)
        intb = 0
        intb2 = 0
        lo = 0
        hi = min(maturity, layer/16)
        do piece = 1, 60
            do i = 1, ngl
                s = 0.5_dp*(hi + lo) + 0.5_dp*(hi - lo)*x(i)
                bs = b_of(s)
                intb = intb + 0.5_dp*(hi - lo)*w(i)*bs
                intb2 = intb2 + 0.5_dp*(hi - lo)*w(i)*bs*bs
            end do
            if (hi >= maturity) exit
            lo = hi
            hi = min(maturity, 4*hi)
        end do
        a = kt*intb + 0.5_dp*nu2*(intb2 + intc)
        value = exp(a + bb*model%sigma0 + 0.5_dp*cc*model%sigma0**2)
        status = qf_ok
    contains
        pure complex(dp) function c_of(t)
            real(dp), intent(in) :: t

            c_of = r*(1 - exp(-2*d*t))/(1 - g*exp(-2*d*t))
        end function c_of

        pure complex(dp) function b_of(t)
            real(dp), intent(in) :: t

            b_of = kt*r/d*(1 - exp(-d*t))**2/(1 - g*exp(-2*d*t))
        end function b_of
    end subroutine sz_cf

    pure subroutine sz_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, evaluations, &
            tolerance)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(sz_parameters), intent(in) :: model
        type(sz_result), intent(out) :: out(:)
        integer, intent(out) :: evaluations
        real(dp), intent(in), optional :: tolerance
        real(dp) :: tol, fwd, var, prices(size(strike)), errs(size(strike))
        integer :: st(size(strike)), j

        out = sz_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        evaluations = 0
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) return
        if (.not. sz_valid(model) .or. .not. all(ieee_is_finite([spot, maturity, rate, dividend_yield]))) return
        if (spot <= 0 .or. maturity < 0 .or. maturity > 1.0e3_dp .or. abs(rate) > 1 .or. abs(dividend_yield) > 1) return
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        fwd = spot*exp((rate - dividend_yield)*maturity)
        if (maturity == 0) then
            do j = 1, size(strike)
                if ((side(j) /= qf_call .and. side(j) /= qf_put) .or. .not. (strike(j) > 0)) cycle
                out(j) = sz_result(max(side(j)*(spot - strike(j)), 0.0_dp), 0.0_dp, qf_expired)
            end do
            return
        end if
        var = max(model%sigma0**2, model%theta**2 + model%nu**2/(2*model%kappa), 1.0e-6_dp)
        call lewis_strip(cf, side, fwd, exp(-rate*maturity), strike, 1/sqrt(maturity*var), tol, prices, errs, st, &
            evaluations)
        out%price = prices
        out%estimated_error = errs
        out%status = st
    contains
        pure subroutine cf(u, phi, status)
            complex(dp), intent(in) :: u
            complex(dp), intent(out) :: phi
            integer, intent(out) :: status

            call sz_cf(u, model, maturity, phi, status)
        end subroutine cf
    end subroutine sz_price_strip

    ! log(1 + z) for complex z, accurate for small z.
    pure elemental complex(dp) function log1p_c(z)
        complex(dp), intent(in) :: z

        if (abs(z) < 1.0e-4_dp) then
            log1p_c = z*(1 - z*(0.5_dp - z*(1.0_dp/3 - 0.25_dp*z)))
        else
            log1p_c = log(1 + z)
        end if
    end function log1p_c

    ! Coefficients of VIX^2/1e4 = q2 z^2 + q1 z + q0 in the standard normal z.
    pure subroutine vix_quadratic(model, maturity, tau, q2, q1, q0)
        type(sz_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity, tau
        real(dp), intent(out) :: q2, q1, q0
        real(dp) :: e1, e2, a2, a1, a0, mu, s

        e1 = rel1(model%kappa*tau)
        e2 = rel1(2*model%kappa*tau)
        a2 = e2
        a1 = 2*model%theta*(e1 - e2)
        a0 = model%theta**2*(1 - 2*e1 + e2) + model%nu**2*(1 - e2)/(2*model%kappa)
        mu = model%theta + (model%sigma0 - model%theta)*exp(-model%kappa*maturity)
        s = model%nu*sqrt(maturity*rel1(2*model%kappa*maturity))
        q2 = a2*s*s
        q1 = s*(2*a2*mu + a1)
        q0 = a2*mu*mu + a1*mu + a0
    end subroutine vix_quadratic

    ! (1 - e^{-x})/x, 1 at x = 0.
    pure elemental real(dp) function rel1(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-6_dp) then
            rel1 = 1 - x*(0.5_dp - x/6)
        else
            rel1 = -expm1(-x)/x
        end if
    end function rel1

    pure elemental real(dp) function expm1(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            expm1 = x*(1 + x*(0.5_dp + x/6))
        else
            expm1 = exp(x) - 1
        end if
    end function expm1

    pure function sz_vix_future(model, maturity, horizon) result(out)
        type(sz_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(sz_vix_result) :: out
        real(dp) :: tau, q2, q1, q0

        out = sz_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. sz_valid(model) .or. .not. all(ieee_is_finite([maturity, tau]))) return
        if (maturity < 0 .or. tau <= 0) return
        call vix_quadratic(model, maturity, tau, q2, q1, q0)
        out%future = 100*gauss_integral(q2, q1, q0, 0.0_dp, 0)
        out%price = out%future
        out%expected_square = 1.0e4_dp*(q2 + q0)
        out%status = qf_ok
    end function sz_vix_future

    pure subroutine sz_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(sz_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(sz_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        type(sz_vix_result) :: f
        real(dp) :: tau, q2, q1, q0, df
        integer :: j

        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        f = sz_vix_future(model, maturity, tau)
        out = f
        out%price = ieee_value(0.0_dp, ieee_quiet_nan)
        out%status = qf_invalid
        if (f%status /= qf_ok .or. size(side) /= size(strike) .or. size(out) /= size(strike)) return
        if (.not. ieee_is_finite(rate) .or. abs(rate*maturity) > 50) return
        call vix_quadratic(model, maturity, tau, q2, q1, q0)
        df = exp(-rate*maturity)
        do j = 1, size(strike)
            if ((side(j) /= qf_call .and. side(j) /= qf_put) .or. .not. (strike(j) > 0)) cycle
            if (.not. ieee_is_finite(strike(j))) cycle
            out(j)%price = df*100*gauss_integral(q2, q1, q0, strike(j)/100, side(j))
            out(j)%status = qf_ok
        end do
    end subroutine sz_vix_option_strip

    ! E[g(Z)] for Z standard normal, with g = sqrt(Q) (side 0) or
    ! max(side (sqrt(Q) - k), 0), Q(z) = q2 z^2 + q1 z + q0 > 0. The range
    ! [-zmax, zmax] is cut into pieces of width at most 0.5, also at the roots
    ! of Q = k^2, so the integrand is smooth on each; Gauss-Legendre on each.
    pure real(dp) function gauss_integral(q2, q1, q0, k, side) result(total)
        real(dp), intent(in) :: q2, q1, q0, k
        integer, intent(in) :: side
        real(dp) :: x(ngl), w(ngl), cuts(52), disc, r1, r2, a, b, z, v, mid
        integer :: nc, i, j

        call gauss_legendre(x, w)
        nc = 0
        do i = 0, 48
            nc = nc + 1
            cuts(nc) = -zmax + 0.5_dp*i
        end do
        if (side /= 0) then
            if (q2 > 0) then
                disc = q1*q1 - 4*q2*(q0 - k*k)
                if (disc > 0) then
                    r1 = (-q1 - sqrt(disc))/(2*q2)
                    r2 = (-q1 + sqrt(disc))/(2*q2)
                    if (abs(r1) < zmax) then
                        nc = nc + 1
                        cuts(nc) = r1
                    end if
                    if (abs(r2) < zmax) then
                        nc = nc + 1
                        cuts(nc) = r2
                    end if
                end if
            else if (q1 /= 0) then
                r1 = (k*k - q0)/q1
                if (abs(r1) < zmax) then
                    nc = nc + 1
                    cuts(nc) = r1
                end if
            end if
        end if
        call sort(cuts(:nc))
        total = 0
        do i = 1, nc - 1
            a = cuts(i)
            b = cuts(i+1)
            if (b - a <= 0) cycle
            if (side /= 0) then
                mid = 0.5_dp*(a + b)
                if (side*(sqrt(max(q2*mid*mid + q1*mid + q0, 0.0_dp)) - k) <= 0) cycle
            end if
            do j = 1, ngl
                z = 0.5_dp*(a + b) + 0.5_dp*(b - a)*x(j)
                v = sqrt(max(q2*z*z + q1*z + q0, 0.0_dp))
                if (side /= 0) v = max(side*(v - k), 0.0_dp)
                total = total + 0.5_dp*(b - a)*w(j)*v*exp(-0.5_dp*z*z)
            end do
        end do
        total = total/sqrt(2*pi)
    contains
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

    ! 16-point Gauss-Legendre nodes and weights on [-1, 1] (Newton on P_n).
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
end module qf_schobel_zhu

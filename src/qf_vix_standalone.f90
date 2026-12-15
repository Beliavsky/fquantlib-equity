! Standalone VIX models: VIX itself is the state, with no SPX side. The
! parameters are risk-neutral (any market price of risk is absorbed into
! kappa and theta), so the VIX future is E[VIX_T].
!
! Grunbichler and Longstaff (1996): VIX follows a square-root process
!   dV = kappa (theta - V) dt + sigma sqrt(V) dW,
! so V_T = c X with X noncentral chi-square, c = sigma^2 (1 - e^{-kappa T}) /
! (4 kappa), d = 4 kappa theta / sigma^2 degrees of freedom and noncentrality
! lambda = v0 e^{-kappa T} / c. With Q(nu) = P(chi'^2(nu, lambda) > K/c),
!   E[(V_T - K)^+] = c (d Q(d + 2) + lambda Q(d + 4)) - K Q(d),
! and Q is a Poisson(lambda/2) mixture of regularized upper incomplete gammas.
!
! Log-OU with upward jumps (a Mencia-Sentana style model): x = ln VIX,
!   dx = kappa (theta - x) dt + sigma dW + J dN,
! N Poisson with intensity lambda, J exponential with mean eta. x_T is
! Gaussian plus a jump part, with characteristic function
!   E[e^{i u x_T}] = exp(i u m - u^2 s^2 / 2) ((1 - i u eta e^{-kappa T}) / (1 - i u eta))^(lambda/kappa),
! m = x0 e^{-kappa T} + theta (1 - e^{-kappa T}), s^2 = sigma^2 (1 - e^{-2 kappa T}) / (2 kappa).
! The future is its value at u = -i (needs eta < 1); options use the Lewis
! formula (qf_lewis). lambda = 0 gives a lognormal VIX, Black-76 on the future.
module qf_vix_standalone
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_gamma_probability, only: gamma_pair
    use qf_lewis, only: lewis_strip
    implicit none
    private

    type, public :: gl_vix_parameters
        real(dp) :: v0, kappa, theta, sigma     ! VIX in index points
    end type gl_vix_parameters

    type, public :: log_ou_vix_parameters
        real(dp) :: v0, kappa, theta, sigma     ! theta: long-run mean of ln VIX
        real(dp) :: lambda = 0, eta = 0         ! jump intensity and mean log-jump
    end type log_ou_vix_parameters

    type, public :: vix_model_result
        real(dp) :: price          ! option present value (or the future)
        real(dp) :: future         ! E[VIX_T]
        real(dp) :: estimated_error
        integer :: status
    end type vix_model_result

    public :: gl_vix_valid, gl_vix_future, gl_vix_option
    public :: log_ou_vix_valid, log_ou_vix_cf, log_ou_vix_future, log_ou_vix_option_strip
contains
    pure elemental logical function gl_vix_valid(m)
        type(gl_vix_parameters), intent(in) :: m

        gl_vix_valid = all(ieee_is_finite([m%v0, m%kappa, m%theta, m%sigma]))
        if (gl_vix_valid) gl_vix_valid = m%v0 > 0 .and. m%kappa > 1.0e-10_dp .and. m%kappa < 1.0e3_dp .and. &
            m%theta > 0 .and. m%sigma > 1.0e-10_dp .and. m%sigma < 1.0e3_dp
    end function gl_vix_valid

    pure elemental function gl_vix_future(model, maturity) result(out)
        type(gl_vix_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        type(vix_model_result) :: out

        out = vix_model_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), 0, qf_invalid)
        if (.not. gl_vix_valid(model) .or. .not. ieee_is_finite(maturity) .or. maturity < 0) return
        out%future = model%theta + (model%v0 - model%theta)*exp(-model%kappa*maturity)
        out%price = out%future
        out%status = qf_ok
    end function gl_vix_future

    pure elemental function gl_vix_option(side, model, strike, maturity, rate) result(out)
        integer, intent(in) :: side
        type(gl_vix_parameters), intent(in) :: model
        real(dp), intent(in) :: strike, maturity, rate
        type(vix_model_result) :: out
        real(dp) :: c, d, lam, k, df, call

        out = gl_vix_future(model, maturity)
        out%price = ieee_value(0.0_dp, ieee_quiet_nan)
        if (out%status /= qf_ok) return
        out%status = qf_invalid
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([strike, rate])) .or. strike <= 0 .or. abs(rate*maturity) > 50) return
        df = exp(-rate*maturity)
        if (maturity == 0) then
            out%price = max(side*(model%v0 - strike), 0.0_dp)
            out%status = qf_ok
            return
        end if
        c = model%sigma**2*(-expm1_(-model%kappa*maturity))/(4*model%kappa)
        d = 4*model%kappa*model%theta/model%sigma**2
        lam = model%v0*exp(-model%kappa*maturity)/c
        k = strike/c
        call = c*(d*ncx2_upper(d + 2, lam, k) + lam*ncx2_upper(d + 4, lam, k)) - strike*ncx2_upper(d, lam, k)
        call = max(call, max(out%future - strike, 0.0_dp))
        if (side == qf_call) then
            out%price = df*call
        else
            out%price = max(df*(call - (out%future - strike)), 0.0_dp)
        end if
        out%estimated_error = 1.0e-13_dp*max(out%future, strike)
        out%status = qf_ok
    end function gl_vix_option

    ! P(chi'^2(nu, lam) > x): Poisson(lam/2) weights times Q(nu/2 + j, x/2),
    ! summed outward from the modal j until the weights are negligible.
    pure real(dp) function ncx2_upper(nu, lam, x) result(q)
        real(dp), intent(in) :: nu, lam, x
        real(dp) :: mu, w, p, qj
        integer :: j0, j

        q = 1
        if (x <= 0) return
        mu = 0.5_dp*lam
        if (mu <= 0) then
            call gamma_pair(0.5_dp*nu, 0.5_dp*x, p, q)
            return
        end if
        j0 = int(mu)
        q = 0
        do j = j0, j0 + 100000
            w = poisson(j)
            call gamma_pair(0.5_dp*nu + j, 0.5_dp*x, p, qj)
            q = q + w*qj
            if (j > j0 .and. w < 1.0e-17_dp) exit
        end do
        do j = j0 - 1, 0, -1
            w = poisson(j)
            call gamma_pair(0.5_dp*nu + j, 0.5_dp*x, p, qj)
            q = q + w*qj
            if (w < 1.0e-17_dp) exit
        end do
        q = min(max(q, 0.0_dp), 1.0_dp)
    contains
        pure real(dp) function poisson(jj)
            integer, intent(in) :: jj

            poisson = exp(-mu + jj*log(mu) - log_gamma(jj + 1.0_dp))
        end function poisson
    end function ncx2_upper

    pure elemental logical function log_ou_vix_valid(m)
        type(log_ou_vix_parameters), intent(in) :: m

        log_ou_vix_valid = all(ieee_is_finite([m%v0, m%kappa, m%theta, m%sigma, m%lambda, m%eta]))
        if (log_ou_vix_valid) log_ou_vix_valid = m%v0 > 0 .and. m%kappa > 1.0e-10_dp .and. m%kappa < 1.0e3_dp &
            .and. m%sigma > 0 .and. m%sigma < 50 .and. abs(m%theta) < 50 .and. m%lambda >= 0 .and. &
            m%lambda < 1.0e3_dp .and. m%eta >= 0 .and. m%eta < 1
    end function log_ou_vix_valid

    ! E[e^{i u ln VIX_T}] at complex u; needs Im(u) > -1/eta when lambda > 0.
    pure subroutine log_ou_vix_cf(u, model, maturity, value, status)
        complex(dp), intent(in) :: u
        type(log_ou_vix_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        complex(dp), intent(out) :: value
        integer, intent(out) :: status
        complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)
        real(dp) :: e, m, s2
        complex(dp) :: z

        value = 0
        status = qf_invalid
        if (.not. log_ou_vix_valid(model) .or. .not. ieee_is_finite(maturity) .or. maturity < 0) return
        e = exp(-model%kappa*maturity)
        m = log(model%v0)*e + model%theta*(1 - e)
        s2 = model%sigma**2*(-expm1_(-2*model%kappa*maturity))/(2*model%kappa)
        z = ci*u*m - 0.5_dp*u*u*s2
        if (model%lambda > 0 .and. model%eta > 0) then
            if (real(1 - ci*u*model%eta) <= 0) return
            z = z + (model%lambda/model%kappa)*(log(1 - ci*u*model%eta*e) - log(1 - ci*u*model%eta))
        end if
        value = exp(z)
        status = qf_ok
    end subroutine log_ou_vix_cf

    pure elemental function log_ou_vix_future(model, maturity) result(out)
        type(log_ou_vix_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        type(vix_model_result) :: out
        complex(dp) :: v
        integer :: st

        out = vix_model_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), 0, qf_invalid)
        call log_ou_vix_cf((0.0_dp, -1.0_dp), model, maturity, v, st)
        if (st /= qf_ok) return
        out%future = real(v)
        out%price = out%future
        out%status = qf_ok
    end function log_ou_vix_future

    ! VIX options on one expiry. tolerance: Lewis refinement, relative to
    ! max(F, K) (default 1e-10).
    pure subroutine log_ou_vix_option_strip(side, model, strike, maturity, rate, out, tolerance)
        integer, intent(in) :: side(:)
        type(log_ou_vix_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(vix_model_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: tolerance
        type(vix_model_result) :: f
        real(dp) :: tol, sd, prices(size(strike)), errs(size(strike)), lnf
        integer :: st(size(strike)), ev, j

        f = log_ou_vix_future(model, maturity)
        out = vix_model_result(ieee_value(0.0_dp, ieee_quiet_nan), f%future, 0, qf_invalid)
        if (f%status /= qf_ok .or. size(side) /= size(strike) .or. size(out) /= size(strike)) return
        if (.not. ieee_is_finite(rate) .or. abs(rate*maturity) > 50) return
        tol = 1.0e-10_dp
        if (present(tolerance)) tol = tolerance
        if (maturity == 0) then
            do j = 1, size(strike)
                if ((side(j) /= qf_call .and. side(j) /= qf_put) .or. .not. (strike(j) > 0)) cycle
                out(j)%price = max(side(j)*(model%v0 - strike(j)), 0.0_dp)
                out(j)%estimated_error = 0
                out(j)%status = qf_ok
            end do
            return
        end if
        lnf = log(f%future)
        sd = sqrt(model%sigma**2*(-expm1_(-2*model%kappa*maturity))/(2*model%kappa) + &
            model%lambda*maturity*2*model%eta**2)
        call lewis_strip(cf, side, f%future, exp(-rate*maturity), strike, 1/max(sd, 1.0e-4_dp), tol, prices, &
            errs, st, ev)
        out%price = prices
        out%estimated_error = errs
        out%status = st
    contains
        ! Characteristic function of ln(VIX_T / F).
        pure subroutine cf(u, phi, status)
            complex(dp), intent(in) :: u
            complex(dp), intent(out) :: phi
            integer, intent(out) :: status
            complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)

            call log_ou_vix_cf(u, model, maturity, phi, status)
            phi = phi*exp(-ci*u*lnf)
        end subroutine cf
    end subroutine log_ou_vix_option_strip

    pure elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            expm1_ = x*(1 + x*(0.5_dp + x/6))
        else
            expm1_ = exp(x) - 1
        end if
    end function expm1_
end module qf_vix_standalone

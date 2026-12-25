! Gaussian maximum likelihood for GJR-GARCH(1,1), NAGARCH(1,1) and
! NAGARCH-range, from garch-bfgs (https://github.com/beliavsky/garch-bfgs,
! gjr.f90, nagarch.f90 and garch_fit.f90, MIT licence, Copyright (c) 2026
! Beliavsky). Benchmarks for the PDV history fit (qf_pdv_history), and the
! OHLC range study (garch_ohlc_fit).
!
! GJR-GARCH:
!   h_t = omega + (alpha + gamma I(y_{t-1} < 0)) y_{t-1}^2 + beta h_{t-1},
!   h_1 = omega/(1 - alpha - gamma/2 - beta),
! omega > 0, alpha > 0, gamma >= 0, beta > 0, alpha + gamma/2 + beta < 1.
! The fit runs BFGS with the analytic gradient on unconstrained p:
! omega = e^{p1}, and (alpha, gamma/2, beta) = (e^{p2}, e^{p3}, e^{p4})/S with
! S = 1 + e^{p2} + e^{p3} + e^{p4}, which keeps the process stationary. The best
! of four starts is returned.
!
! NAGARCH (Engle and Ng 1993):
!   h_t = omega + alpha (y_{t-1} - theta sqrt(h_{t-1}))^2 + beta h_{t-1},
!   h_1 = omega/(1 - alpha (1 + theta^2) - beta),
! omega, alpha, beta > 0, theta free (theta > 0: falls raise variance more),
! alpha (1 + theta^2) + beta < 1. Coordinates: omega = e^{p1},
! (alpha (1 + theta^2), beta) = (e^{p2}, e^{p3})/(1 + e^{p2} + e^{p3}),
! theta = p4; BFGS with the analytic gradient, best of four starts.
!
! NAGARCH-range (garch-bfgs garch_fit.f90, fit_nagarch_range): NAGARCH with
! the previous day's range-based variance x (ohlc_variance) in the recursion,
!   h_t = omega + alpha (y_{t-1} - theta sqrt(h_{t-1}))^2 + gamma x_{t-1} + beta h_{t-1},
!   h_1 = (omega + gamma mean(x))/(1 - alpha (1 + theta^2) - beta),
! with (alpha (1 + theta^2), gamma, beta) = (e^{p2}, e^{p3}, e^{p4})/S,
! S = 1 + e^{p2} + e^{p3} + e^{p4}, omega = e^{p1}, theta = p5; gamma = 0 is
! NAGARCH. When mean(x) = mean(y^2), alpha (1 + theta^2) + gamma + beta < 1
! is the persistence.
!
! y are returns (here daily log returns, in decimals); h is the daily
! variance.
module qf_garch_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence
    use qf_bfgs, only: bfgs_minimize
    implicit none
    private

    real(dp), parameter :: log_sqrt_2pi = 0.91893853320467274178_dp

    type, public :: gjr_garch_fit_result
        real(dp) :: omega, alpha, gamma, beta
        real(dp) :: loglik                  ! Gaussian log-likelihood, sum over y
        integer :: iterations, status
    end type gjr_garch_fit_result

    type, public :: nagarch_fit_result
        real(dp) :: omega, alpha, beta, theta
        real(dp) :: loglik                  ! Gaussian log-likelihood, sum over y
        integer :: iterations, status
    end type nagarch_fit_result

    type, public :: nagarch_range_fit_result
        real(dp) :: omega, alpha, gamma, beta, theta
        real(dp) :: loglik                  ! Gaussian log-likelihood, sum over y
        integer :: iterations, status
    end type nagarch_range_fit_result

    public :: gjr_garch_fit, gjr_garch_nll, nagarch_fit, nagarch_nll
    public :: nagarch_range_fit, nagarch_range_path, ohlc_variance
contains
    ! Mean negative log-likelihood per observation.
    pure real(dp) function gjr_garch_nll(y, omega, alpha, gamma, beta) result(f)
        real(dp), intent(in) :: y(:), omega, alpha, gamma, beta
        real(dp) :: h
        integer :: t

        f = ieee_value(0.0_dp, ieee_quiet_nan)
        if (size(y) < 1 .or. .not. (omega > 0 .and. alpha >= 0 .and. gamma >= 0 .and. beta >= 0 .and. &
            alpha + 0.5_dp*gamma + beta < 1)) return
        h = omega/(1 - alpha - 0.5_dp*gamma - beta)
        f = 0
        do t = 1, size(y)
            f = f + log_sqrt_2pi + 0.5_dp*(log(h) + y(t)**2/h)
            h = omega + (alpha + merge(gamma, 0.0_dp, y(t) < 0))*y(t)**2 + beta*h
        end do
        f = f/size(y)
    end function gjr_garch_nll

    function gjr_garch_fit(y, max_iter, gtol) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: gtol
        type(gjr_garch_fit_result) :: out
        real(dp), parameter :: starts(4,4) = reshape([1.0e-6_dp, 0.04_dp, 0.04_dp, 0.90_dp, &
            1.0e-6_dp, 0.04_dp, 0.10_dp, 0.88_dp, 1.0e-6_dp, 0.06_dp, 0.15_dp, 0.84_dp, &
            5.0e-6_dp, 0.08_dp, 0.08_dp, 0.82_dp], [4, 4])
        real(dp) :: p(4), p_best(4), f_try, f_best, tol
        integer :: k, limit, iters, iters_best
        logical :: conv, conv_best

        out = gjr_garch_fit_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), 0, qf_invalid)
        if (size(y) < 10 .or. .not. all(ieee_is_finite(y))) return
        limit = 500
        if (present(max_iter)) limit = max_iter
        tol = 1.0e-7_dp
        if (present(gtol)) tol = gtol
        f_best = huge(1.0_dp)
        p_best = 0
        iters_best = 0
        conv_best = .false.
        do k = 1, 4
            p = inverse_transform(starts(:,k))
            call bfgs_minimize(objective, p, limit, tol, f_try, iters, conv)
            if (f_try < f_best) then
                f_best = f_try
                p_best = p
                iters_best = iters
                conv_best = conv
            end if
        end do
        call transform(p_best, out%omega, out%alpha, out%gamma, out%beta)
        out%loglik = -size(y)*f_best
        out%iterations = iters_best
        out%status = merge(qf_ok, qf_no_convergence, conv_best)
    contains
        ! Mean NLL and its gradient in p (recurrences for dh/dtheta, then the
        ! chain rule through the softmax).
        subroutine objective(pp, f, g)
            real(dp), intent(in) :: pp(:)
            real(dp), intent(out) :: f, g(:)
            real(dp) :: omega, alpha, gamma, beta, h, ind, d, h_unc, g2, dh(4), grad(4), factor
            integer :: t

            call transform(pp, omega, alpha, gamma, beta)
            g2 = 0.5_dp*gamma
            d = 1 - alpha - g2 - beta
            h_unc = omega/d
            h = h_unc
            dh = [1/d, h_unc/d, h_unc/(2*d), h_unc/d]
            f = size(y)*log_sqrt_2pi
            grad = 0
            do t = 1, size(y)
                factor = 1/h - y(t)**2/h**2
                f = f + 0.5_dp*(log(h) + y(t)**2/h)
                grad = grad + 0.5_dp*factor*dh
                ind = merge(1.0_dp, 0.0_dp, y(t) < 0)
                dh = [1.0_dp, y(t)**2, ind*y(t)**2, h] + beta*dh
                h = omega + (alpha + gamma*ind)*y(t)**2 + beta*h
            end do
            g(1) = grad(1)*omega
            g(2) = alpha*(grad(2)*(1 - alpha) - 2*grad(3)*g2 - grad(4)*beta)
            g(3) = g2*(-grad(2)*alpha + 2*grad(3)*(1 - g2) - grad(4)*beta)
            g(4) = beta*(-grad(2)*alpha - 2*grad(3)*g2 + grad(4)*(1 - beta))
            f = f/size(y)
            g = g/size(y)
        end subroutine objective
    end function gjr_garch_fit

    pure subroutine transform(p, omega, alpha, gamma, beta)
        real(dp), intent(in) :: p(:)
        real(dp), intent(out) :: omega, alpha, gamma, beta
        real(dp) :: s

        omega = exp(p(1))
        s = 1 + exp(p(2)) + exp(p(3)) + exp(p(4))
        alpha = exp(p(2))/s
        gamma = 2*exp(p(3))/s
        beta = exp(p(4))/s
    end subroutine transform

    pure function inverse_transform(theta) result(p)
        real(dp), intent(in) :: theta(4)          ! omega alpha gamma beta
        real(dp) :: p(4), slack

        slack = 1 - theta(2) - 0.5_dp*theta(3) - theta(4)
        p = [log(theta(1)), log(theta(2)/slack), log(0.5_dp*theta(3)/slack), log(theta(4)/slack)]
    end function inverse_transform

    ! Mean negative log-likelihood per observation.
    pure real(dp) function nagarch_nll(y, omega, alpha, beta, theta) result(f)
        real(dp), intent(in) :: y(:), omega, alpha, beta, theta
        real(dp) :: h
        integer :: t

        f = ieee_value(0.0_dp, ieee_quiet_nan)
        if (size(y) < 1 .or. .not. (omega > 0 .and. alpha >= 0 .and. beta >= 0 .and. &
            alpha*(1 + theta**2) + beta < 1) .or. .not. ieee_is_finite(theta)) return
        h = omega/(1 - alpha*(1 + theta**2) - beta)
        f = 0
        do t = 1, size(y)
            f = f + log_sqrt_2pi + 0.5_dp*(log(h) + y(t)**2/h)
            h = omega + alpha*(y(t) - theta*sqrt(h))**2 + beta*h
        end do
        f = f/size(y)
    end function nagarch_nll

    function nagarch_fit(y, max_iter, gtol) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: gtol
        type(nagarch_fit_result) :: out
        real(dp), parameter :: starts(4,4) = reshape([1.0e-5_dp, 0.04_dp, 0.90_dp, -0.50_dp, &
            1.0e-5_dp, 0.06_dp, 0.88_dp, 0.00_dp, 1.0e-5_dp, 0.06_dp, 0.88_dp, 0.50_dp, &
            5.0e-6_dp, 0.10_dp, 0.80_dp, 0.50_dp], [4, 4])          ! omega alpha beta theta
        real(dp) :: p(4), p_best(4), f_try, f_best, tol, aa, slack
        integer :: k, limit, iters, iters_best
        logical :: conv, conv_best

        out = nagarch_fit_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), 0, qf_invalid)
        if (size(y) < 10 .or. .not. all(ieee_is_finite(y))) return
        limit = 500
        if (present(max_iter)) limit = max_iter
        tol = 1.0e-7_dp
        if (present(gtol)) tol = gtol
        f_best = huge(1.0_dp)
        p_best = 0
        iters_best = 0
        conv_best = .false.
        do k = 1, 4
            aa = starts(2,k)*(1 + starts(4,k)**2)
            slack = 1 - aa - starts(3,k)
            p = [log(starts(1,k)), log(aa/slack), log(starts(3,k)/slack), starts(4,k)]
            call bfgs_minimize(objective, p, limit, tol, f_try, iters, conv)
            if (f_try < f_best) then
                f_best = f_try
                p_best = p
                iters_best = iters
                conv_best = conv
            end if
        end do
        call nagarch_transform(p_best, out%omega, out%alpha, out%beta, out%theta)
        out%loglik = -size(y)*f_best
        out%iterations = iters_best
        out%status = merge(qf_ok, qf_no_convergence, conv_best)
    contains
        ! Mean NLL and its gradient in p. With r = y - theta sqrt(h) and
        ! kappa = beta - alpha theta r/sqrt(h), each dh/dparameter follows
        ! dh' = forcing + kappa dh.
        subroutine objective(pp, f, g)
            real(dp), intent(in) :: pp(:)
            real(dp), intent(out) :: f, g(:)
            real(dp) :: omega, alpha, beta, theta, s2, d, h_unc, h, sqrth, r, kappa, aa, dh(4), grad(4), factor
            integer :: t

            call nagarch_transform(pp, omega, alpha, beta, theta)
            s2 = 1 + theta**2
            d = 1 - alpha*s2 - beta
            h_unc = omega/d
            h = h_unc
            dh = [1/d, h_unc*s2/d, h_unc/d, 2*alpha*theta*h_unc/d]     ! omega alpha beta theta
            f = size(y)*log_sqrt_2pi
            grad = 0
            do t = 1, size(y)
                factor = 1/h - y(t)**2/h**2
                f = f + 0.5_dp*(log(h) + y(t)**2/h)
                grad = grad + 0.5_dp*factor*dh
                sqrth = sqrt(h)
                r = y(t) - theta*sqrth
                kappa = beta - alpha*theta*r/sqrth
                dh = [1.0_dp, r**2, h, -2*alpha*r*sqrth] + kappa*dh
                h = omega + alpha*r**2 + beta*h
            end do
            aa = alpha*s2
            g(1) = grad(1)*omega
            g(2) = grad(2)*alpha*(1 - aa) - grad(3)*aa*beta
            g(3) = -grad(2)*alpha*beta + grad(3)*beta*(1 - beta)
            g(4) = -grad(2)*alpha*2*theta/s2 + grad(4)
            f = f/size(y)
            g = g/size(y)
        end subroutine objective
    end function nagarch_fit

    pure subroutine nagarch_transform(p, omega, alpha, beta, theta)
        real(dp), intent(in) :: p(:)
        real(dp), intent(out) :: omega, alpha, beta, theta
        real(dp) :: s

        omega = exp(p(1))
        theta = p(4)
        s = 1 + exp(p(2)) + exp(p(3))
        alpha = exp(p(2))/s/(1 + theta**2)
        beta = exp(p(3))/s
    end subroutine nagarch_transform

    ! Range-based variance of a day with open o, high h, low l, close c and
    ! previous close cp (all on the same dividend basis): est 1 Parkinson
    ! ln(H/L)^2/(4 ln 2), 2 Garman-Klass 0.5 ln(H/L)^2 - (2 ln 2 - 1) ln(C/O)^2,
    ! 3 Rogers-Satchell u (u - c) + d (d - c) (u, d, c the logs of H, L, C over
    ! O), with H and L widened to cover O and C; plus ln(O/cp)^2 when
    ! overnight. NaN without a usable bar (a non-positive or non-finite price,
    ! or H = L).
    elemental real(dp) function ohlc_variance(o, h, l, c, cp, est, overnight) result(q)
        real(dp), intent(in) :: o, h, l, c, cp
        integer, intent(in) :: est
        logical, intent(in) :: overnight
        real(dp) :: hh, ll, u, dn, cc, hl
        real(dp), parameter :: ln2 = 0.6931471805599453_dp

        q = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. (ieee_is_finite(o) .and. ieee_is_finite(h) .and. ieee_is_finite(l) .and. ieee_is_finite(c) &
            .and. ieee_is_finite(cp))) return
        if (o <= 0 .or. l <= 0 .or. c <= 0 .or. cp <= 0) return
        hh = max(h, o, c)
        ll = min(l, o, c)
        if (hh <= ll) return
        hl = log(hh/ll)
        u = log(hh/o)
        dn = log(ll/o)
        cc = log(c/o)
        select case (est)
        case (1)
            q = hl**2/(4*ln2)
        case (3)
            q = u*(u - cc) + dn*(dn - cc)
        case default
            q = 0.5_dp*hl**2 - (2*ln2 - 1)*cc**2
        end select
        q = max(q, 0.0_dp)
        if (overnight) q = q + log(o/cp)**2
    end function ohlc_variance

    ! Conditional variances h(1:n) of NAGARCH-range (gamma = 0: NAGARCH);
    ! h(t) is known at the close of day t - 1. h is NaN if the parameters are
    ! not stationary.
    pure subroutine nagarch_range_path(y, x, omega, alpha, gamma, beta, theta, h)
        real(dp), intent(in) :: y(:), x(:), omega, alpha, gamma, beta, theta
        real(dp), intent(out) :: h(:)
        real(dp) :: d, xbar
        integer :: t

        h = ieee_value(0.0_dp, ieee_quiet_nan)
        d = 1 - alpha*(1 + theta**2) - beta
        if (size(y) < 1 .or. d <= 0) return
        xbar = sum(x)/size(x)
        h(1) = (omega + gamma*xbar)/d
        do t = 1, size(y) - 1
            h(t + 1) = omega + alpha*(y(t) - theta*sqrt(h(t)))**2 + gamma*x(t) + beta*h(t)
        end do
    end subroutine nagarch_range_path

    ! Gaussian ML for NAGARCH-range, best of four starts (analytic gradient).
    function nagarch_range_fit(y, x, max_iter, gtol) result(out)
        real(dp), intent(in) :: y(:), x(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: gtol
        type(nagarch_range_fit_result) :: out
        real(dp), parameter :: starts(5,4) = reshape([1.0e-6_dp, 0.03_dp, 0.10_dp, 0.85_dp, 0.5_dp, &
            1.0e-6_dp, 0.05_dp, 0.05_dp, 0.88_dp, 0.0_dp, 1.0e-6_dp, 0.02_dp, 0.25_dp, 0.70_dp, 1.0_dp, &
            5.0e-6_dp, 0.08_dp, 0.02_dp, 0.85_dp, 0.5_dp], [5, 4])     ! omega alpha gamma beta theta
        real(dp) :: p(5), p_best(5), f_try, f_best, tol, aa, slack, xbar
        integer :: k, limit, iters, iters_best
        logical :: conv, conv_best

        out = nagarch_range_fit_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), 0, qf_invalid)
        if (size(y) < 10 .or. size(x) /= size(y)) return
        if (.not. (all(ieee_is_finite(y)) .and. all(ieee_is_finite(x)))) return
        if (any(x < 0)) return
        xbar = sum(x)/size(x)
        limit = 500
        if (present(max_iter)) limit = max_iter
        tol = 1.0e-7_dp
        if (present(gtol)) tol = gtol
        f_best = huge(1.0_dp)
        p_best = 0
        iters_best = 0
        conv_best = .false.
        do k = 1, 4
            aa = starts(2,k)*(1 + starts(5,k)**2)
            slack = 1 - aa - starts(3,k) - starts(4,k)
            p = [log(starts(1,k)), log(aa/slack), log(starts(3,k)/slack), log(starts(4,k)/slack), starts(5,k)]
            call bfgs_minimize(objective, p, limit, tol, f_try, iters, conv)
            if (f_try < f_best) then
                f_best = f_try
                p_best = p
                iters_best = iters
                conv_best = conv
            end if
        end do
        call nagarch_range_transform(p_best, out%omega, out%alpha, out%gamma, out%beta, out%theta)
        out%loglik = -size(y)*f_best
        out%iterations = iters_best
        out%status = merge(qf_ok, qf_no_convergence, conv_best)
    contains
        ! Mean NLL and its gradient in p: the NAGARCH recurrences plus
        ! dh_gamma' = x + kappa dh_gamma, then the chain rule through the
        ! softmax.
        subroutine objective(pp, f, g)
            real(dp), intent(in) :: pp(:)
            real(dp), intent(out) :: f, g(:)
            real(dp) :: omega, alpha, gamma, beta, theta, m, d, numer, h, sqrth, r, kappa, aa, dh(5), grad(5), &
                factor
            integer :: t

            call nagarch_range_transform(pp, omega, alpha, gamma, beta, theta)
            m = 1 + theta**2
            d = 1 - alpha*m - beta
            if (d <= 1.0e-10_dp) then
                f = huge(1.0_dp)
                g = 0
                return
            end if
            numer = omega + gamma*xbar
            h = numer/d
            dh = [1/d, numer*m/d**2, xbar/d, numer/d**2, numer*alpha*2*theta/d**2]   ! omega alpha gamma beta theta
            f = size(y)*log_sqrt_2pi
            grad = 0
            do t = 1, size(y)
                if (.not. (h > 0 .and. h < 1.0e100_dp)) then
                    f = huge(1.0_dp)
                    g = 0
                    return
                end if
                factor = 1/h - y(t)**2/h**2
                f = f + 0.5_dp*(log(h) + y(t)**2/h)
                grad = grad + 0.5_dp*factor*dh
                sqrth = sqrt(h)
                r = y(t) - theta*sqrth
                kappa = beta - alpha*theta*r/sqrth
                dh = [1.0_dp, r**2, x(t), h, -2*alpha*r*sqrth] + kappa*dh
                h = omega + alpha*r**2 + gamma*x(t) + beta*h
            end do
            aa = alpha*m
            g(1) = grad(1)*omega
            g(2) = grad(2)*alpha*(1 - aa) - grad(3)*gamma*aa - grad(4)*beta*aa
            g(3) = -grad(2)*alpha*gamma + grad(3)*gamma*(1 - gamma) - grad(4)*beta*gamma
            g(4) = -grad(2)*alpha*beta - grad(3)*gamma*beta + grad(4)*beta*(1 - beta)
            g(5) = -grad(2)*alpha*2*theta/m + grad(5)
            f = f/size(y)
            g = g/size(y)
        end subroutine objective
    end function nagarch_range_fit

    pure subroutine nagarch_range_transform(p, omega, alpha, gamma, beta, theta)
        real(dp), intent(in) :: p(:)
        real(dp), intent(out) :: omega, alpha, gamma, beta, theta
        real(dp) :: s

        omega = exp(p(1))
        theta = p(5)
        s = 1 + exp(p(2)) + exp(p(3)) + exp(p(4))
        alpha = exp(p(2))/s/(1 + theta**2)
        gamma = exp(p(3))/s
        beta = exp(p(4))/s
    end subroutine nagarch_range_transform
end module qf_garch_fit

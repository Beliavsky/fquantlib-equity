! Statistics of historical VIX futures prices, with no option data.
!
! Volatility by maturity (vx_maturity_buckets). Daily log returns of each
! contract, r = ln(F_t/F_{t-1}), grouped by calendar days to expiry at t-1:
!   close-to-close variance 252 mean(r^2) (no demeaning: the daily drift is
!   negligible), with its standard error from the sample variance of r^2;
!   range variance 252 mean((ln H/L)^2)/(4 ln 2) (Parkinson) on days with
!   trades.
! In a mean-reverting model the volatility of a future falls with its time to
! expiry tau (the Samuelson effect). vx_fit_maturity_vol fits
!   one factor:  sigma^2(tau) = A e^{-2 k1 tau}
!   two factors: sigma^2(tau) = A e^{-2 k1 tau} + B e^{-2 k2 tau} + C e^{-(k1+k2) tau},
!                C = 2 rho sqrt(A B),
! the variance of d ln F(t, T) in a model where ln VIX (or the forward
! variance) is driven by one or two Ornstein-Uhlenbeck factors (log-OU VIX,
! Bergomi's two-factor model), by weighted least squares on the bucket
! variances: a grid over k1 < k2 (log-spaced), and for each a linear least
! squares in (A, B, C) kept only if A, B >= 0 and |rho| <= 1.
!
! Heston futures curve (vx_fit_heston_curve). One day's futures F_i at tau_i
! and spot VIX, fitted with the Heston VIX future (qf_vix_futures) for
! (v0, kappa, theta), sigma fixed (futures carry little information on it):
! Levenberg-Marquardt in log parameters, residuals in VIX points, spot VIX
! = 100 sqrt(a v0 + b) the tau = 0 point.
module qf_vix_futures_history
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence
    use qf_heston, only: heston_parameters
    use qf_vix, only: vix_term_30d
    use qf_vix_futures, only: heston_vix_future, heston_vix_future_result
    implicit none
    private

    type, public :: vx_bucket
        real(dp) :: lo = 0, hi = 0              ! days to expiry, lo <= d < hi
        integer :: n = 0, n_range = 0
        real(dp) :: mean_days = 0
        real(dp) :: variance = 0, variance_se = 0   ! annualized close-to-close
        real(dp) :: range_variance = 0              ! annualized Parkinson
    end type vx_bucket

    type, public :: vx_maturity_fit
        integer :: factors = 0, status = qf_invalid
        real(dp) :: k1 = 0, k2 = 0, a = 0, b = 0, c = 0, rho = 0
        real(dp) :: chi2 = 0                         ! weighted sum of squares
    end type vx_maturity_fit

    type, public :: vx_heston_fit
        real(dp) :: v0 = 0, kappa = 0, theta = 0, sigma = 0
        real(dp) :: rmse = 0                         ! VIX points, futures and spot
        integer :: iterations = 0, status = qf_invalid
    end type vx_heston_fit

    public :: vx_maturity_buckets, vx_fit_maturity_vol, vx_maturity_variance, vx_fit_heston_curve
contains
    ! Bucket statistics. days(i) is the days to expiry at the start of return
    ! ret(i); range2(i) is (ln H/L)^2 of the same day, or negative if unusable.
    pure subroutine vx_maturity_buckets(days, ret, range2, edges, out)
        real(dp), intent(in) :: days(:), ret(:), range2(:), edges(:)
        type(vx_bucket), intent(out) :: out(:)
        integer :: j, i
        real(dp) :: s1, s2, sd, sr

        do j = 1, size(out)
            out(j)%lo = edges(j)
            out(j)%hi = edges(j+1)
            s1 = 0
            s2 = 0
            sd = 0
            sr = 0
            out(j)%n = 0
            out(j)%n_range = 0
            do i = 1, size(ret)
                if (days(i) < edges(j) .or. days(i) >= edges(j+1)) cycle
                out(j)%n = out(j)%n + 1
                s1 = s1 + ret(i)**2
                s2 = s2 + ret(i)**4
                sd = sd + days(i)
                if (range2(i) >= 0) then
                    out(j)%n_range = out(j)%n_range + 1
                    sr = sr + range2(i)
                end if
            end do
            if (out(j)%n > 1) then
                out(j)%mean_days = sd/out(j)%n
                out(j)%variance = 252*s1/out(j)%n
                out(j)%variance_se = 252*sqrt(max(s2/out(j)%n - (s1/out(j)%n)**2, 0.0_dp)/out(j)%n)
            end if
            if (out(j)%n_range > 0) out(j)%range_variance = 252*sr/(out(j)%n_range*4*log(2.0_dp))
        end do
    end subroutine vx_maturity_buckets

    pure real(dp) function vx_maturity_variance(fit, tau) result(v)
        type(vx_maturity_fit), intent(in) :: fit
        real(dp), intent(in) :: tau

        v = fit%a*exp(-2*fit%k1*tau)
        if (fit%factors == 2) v = v + fit%b*exp(-2*fit%k2*tau) + fit%c*exp(-(fit%k1 + fit%k2)*tau)
    end function vx_maturity_variance

    ! Weighted least squares of variances var(i) at tau(i) (years), weights
    ! w(i) (e.g. 1/se^2), with factors = 1 or 2. Grid: k from 0.05 to 200 per
    ! year, nk log-spaced points (default 241).
    pure subroutine vx_fit_maturity_vol(tau, var, w, factors, fit, nk)
        real(dp), intent(in) :: tau(:), var(:), w(:)
        integer, intent(in) :: factors
        type(vx_maturity_fit), intent(out) :: fit
        integer, intent(in), optional :: nk
        real(dp), allocatable :: kg(:)
        real(dp) :: x(size(tau), 3), coef(3), chi2
        integer :: n, i, j
        logical :: ok

        n = 241
        if (present(nk)) n = nk
        fit%factors = factors
        fit%chi2 = huge(1.0_dp)
        if (size(tau) < factors*2 + 1 .or. size(var) /= size(tau) .or. size(w) /= size(tau)) return
        if (factors /= 1 .and. factors /= 2) return
        kg = [(0.05_dp*(4000.0_dp)**((i - 1)/real(n - 1, dp)), i = 1, n)]
        do i = 1, n
            if (factors == 1) then
                x(:, 1) = exp(-2*kg(i)*tau)
                call wls(x(:, 1:1), var, w, coef(1:1), chi2, ok)
                if (.not. ok .or. coef(1) < 0 .or. chi2 >= fit%chi2) cycle
                fit%k1 = kg(i)
                fit%a = coef(1)
                fit%chi2 = chi2
                fit%status = qf_ok
                cycle
            end if
            do j = i + 1, n
                x(:, 1) = exp(-2*kg(i)*tau)
                x(:, 2) = exp(-2*kg(j)*tau)
                x(:, 3) = exp(-(kg(i) + kg(j))*tau)
                call wls(x, var, w, coef, chi2, ok)
                if (.not. ok .or. chi2 >= fit%chi2) cycle
                if (coef(1) < 0 .or. coef(2) < 0) cycle
                if (abs(coef(3)) > 2*sqrt(coef(1)*coef(2))) cycle
                fit%k1 = kg(i)
                fit%k2 = kg(j)
                fit%a = coef(1)
                fit%b = coef(2)
                fit%c = coef(3)
                fit%rho = 0
                if (coef(1)*coef(2) > 0) fit%rho = coef(3)/(2*sqrt(coef(1)*coef(2)))
                fit%chi2 = chi2
                fit%status = qf_ok
            end do
        end do
    end subroutine vx_fit_maturity_vol

    ! Weighted linear least squares by normal equations (at most 3 columns).
    pure subroutine wls(x, y, w, coef, chi2, ok)
        real(dp), intent(in) :: x(:,:), y(:), w(:)
        real(dp), intent(out) :: coef(:), chi2
        logical, intent(out) :: ok
        real(dp) :: a(size(x, 2), size(x, 2)), b(size(x, 2))
        integer :: p, i, j

        p = size(x, 2)
        do j = 1, p
            do i = 1, p
                a(i, j) = sum(w*x(:, i)*x(:, j))
            end do
            b(j) = sum(w*x(:, j)*y)
        end do
        call solve_small(a, b, coef, ok)
        chi2 = huge(1.0_dp)
        if (ok) chi2 = sum(w*(y - matmul(x, coef))**2)
    end subroutine wls

    ! Gaussian elimination with partial pivoting, n <= 3; ok false if singular.
    pure subroutine solve_small(a0, b0, x, ok)
        real(dp), intent(in) :: a0(:,:), b0(:)
        real(dp), intent(out) :: x(:)
        logical, intent(out) :: ok
        real(dp) :: a(size(b0), size(b0)), b(size(b0)), t(size(b0)), s, scale
        integer :: n, k, p, i

        n = size(b0)
        a = a0
        b = b0
        ok = .false.
        scale = maxval(abs(a))
        if (.not. scale > 0) return
        do k = 1, n
            p = k - 1 + maxloc(abs(a(k:, k)), 1)
            if (abs(a(p, k)) <= 1.0e-13_dp*scale) return
            if (p /= k) then
                t = a(k, :)
                a(k, :) = a(p, :)
                a(p, :) = t
                s = b(k)
                b(k) = b(p)
                b(p) = s
            end if
            do i = k + 1, n
                s = a(i, k)/a(k, k)
                a(i, k:) = a(i, k:) - s*a(k, k:)
                b(i) = b(i) - s*b(k)
            end do
        end do
        do i = n, 1, -1
            x(i) = (b(i) - sum(a(i, i+1:)*x(i+1:)))/a(i, i)
        end do
        ok = all(ieee_is_finite(x))
    end subroutine solve_small

    ! One day's Heston fit. tau(:) in years, fut(:) in points, spot VIX in
    ! points (skipped if not positive), sigma fixed; start = (v0, kappa,
    ! theta) or omitted for (spot^2, 3, mean futures^2) in variance units.
    pure subroutine vx_fit_heston_curve(spot, tau, fut, sigma, fit, start, max_iterations)
        real(dp), intent(in) :: spot, tau(:), fut(:), sigma
        type(vx_heston_fit), intent(out) :: fit
        real(dp), intent(in), optional :: start(3)
        integer, intent(in), optional :: max_iterations
        real(dp) :: p(3), pn(3), r(size(tau) + 1), rn(size(tau) + 1), jac(size(tau) + 1, 3), jtj(3, 3), g(3)
        real(dp) :: lam, s, sn, h, step(3), a(3, 3)
        integer :: maxit, it, k, m
        logical :: ok

        fit%sigma = sigma
        if (size(tau) < 2 .or. size(fut) /= size(tau) .or. .not. (sigma > 0)) return
        if (any(.not. tau > 0) .or. any(.not. fut > 0)) return
        maxit = 100
        if (present(max_iterations)) maxit = max_iterations
        if (present(start)) then
            p = log(start)
        else
            p = log([max(spot, 5.0_dp)**2/1.0e4_dp, 3.0_dp, (sum(fut)/size(fut))**2/1.0e4_dp])
        end if
        m = size(tau) + 1
        call residuals(p, r, ok)
        if (.not. ok) return
        s = sum(r**2)
        lam = 1.0e-3_dp
        fit%status = qf_no_convergence
        do it = 1, maxit
            fit%iterations = it
            do k = 1, 3
                h = 1.0e-6_dp
                pn = p
                pn(k) = pn(k) + h
                call residuals(pn, rn, ok)
                if (.not. ok) return
                jac(:, k) = (rn - r)/h
            end do
            jtj = matmul(transpose(jac), jac)
            g = matmul(transpose(jac), r)
            do
                a = jtj
                do k = 1, 3
                    a(k, k) = a(k, k)*(1 + lam) + 1.0e-12_dp
                end do
                call solve_small(a, -g, step, ok)
                if (ok) then
                    pn = p + max(-2.0_dp, min(2.0_dp, step))
                    pn = max(log([1.0e-5_dp, 1.0e-3_dp, 1.0e-5_dp]), min(log([4.0_dp, 200.0_dp, 4.0_dp]), pn))
                    call residuals(pn, rn, ok)
                end if
                if (ok) then
                    sn = sum(rn**2)
                    if (sn < s) exit
                end if
                lam = lam*10
                if (lam > 1.0e10_dp) exit
            end do
            if (lam > 1.0e10_dp) then
                fit%status = qf_ok
                exit
            end if
            if (s - sn < 1.0e-12_dp*max(s, 1.0e-12_dp)) then
                p = pn
                r = rn
                s = sn
                fit%status = qf_ok
                exit
            end if
            p = pn
            r = rn
            s = sn
            lam = max(lam/10, 1.0e-9_dp)
        end do
        fit%v0 = exp(p(1))
        fit%kappa = exp(p(2))
        fit%theta = exp(p(3))
        fit%rmse = sqrt(s/merge(m, m - 1, spot > 0))
    contains
        pure subroutine residuals(q, res, good)
            real(dp), intent(in) :: q(3)
            real(dp), intent(out) :: res(:)
            logical, intent(out) :: good
            type(heston_parameters) :: hm
            type(heston_vix_future_result) :: f
            real(dp) :: ka, aa
            integer :: i

            good = .false.
            hm = heston_parameters(exp(q(1)), exp(q(2)), exp(q(3)), sigma, 0.0_dp)
            do i = 1, size(tau)
                f = heston_vix_future(hm, tau(i))
                if (f%status /= qf_ok) return
                res(i) = f%price - fut(i)
            end do
            res(size(tau) + 1) = 0
            if (spot > 0) then
                ka = hm%kappa*vix_term_30d
                aa = (1 - exp(-ka))/ka
                res(size(tau) + 1) = 100*sqrt(aa*hm%v0 + hm%theta*(1 - aa)) - spot
            end if
            good = all(ieee_is_finite(res))
        end subroutine residuals
    end subroutine vx_fit_heston_curve
end module qf_vix_futures_history

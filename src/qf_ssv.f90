! Seasonal stochastic volatility for commodity futures: Arismendi, Back,
! Prokopczuk, Paschke and Rudolf, "Seasonal stochastic volatility:
! implications for the pricing of commodity options" (SSRN 1879109).
!
! Futures price and variance (physical measure, their eqs. 1-3):
!   dF/F = mu(t) dt + sqrt(V) dW_F
!   dV   = kappa (theta(t) - V) dt + sigma sqrt(V) dW_V,  dW_F dW_V = rho dt
!   theta(t) = theta exp(eta sin(2 pi (t + zeta)))  (t in years from 1 January)
! written here as theta exp(a sin 2 pi t + b cos 2 pi t), a = eta cos 2 pi zeta,
! b = eta sin 2 pi zeta (eta >= 0 and zeta in [0, 1) are recovered by
! ssv_eta_zeta). Under Q the drift of F is zero and that of V is
! kappa (theta(t) - V) - lambda V (eqs. 4-6).
!
! Options on futures (eqs. 8-12): the characteristic function of
! ln F(T)/F(t) is exp(A + B V) with Heston's B (the variance level does not
! enter its Riccati equation) and A(tau) = int_0^tau kappa theta(T - s) B(s) ds,
! integrated by Gauss-Legendre over half-month panels. The call is priced by
! Lewis's single integral,
!   C = D [F - sqrt(F K)/pi int_0^inf Re(e^{i u k} phi(u - i/2))/(u^2 + 1/4) du],
! k = ln(F/K); the put by parity.
!
! Estimation under the physical measure from daily log returns of one
! futures series (their eqs. 13-14, Euler with Delta = 1/252, drift
! mu(t) = mu + ms sin 2 pi t + mc cos 2 pi t): the paper uses MCMC; here the
! likelihood is computed exactly for the Euler model by a filter on a grid
! of variance values (uniform in sqrt(V), so the grid spacing follows the
! transition's s.d.), with cell probabilities of the conditional Gaussian
! transition of V given the day's return (200 points for volatility 2 to
! 220 percent, normal cdf from a table, transitions cut at 5 s.d.). The likelihood is smooth, so it
! is maximized by BFGS with sandwich standard errors. Optionally a daily
! realized variance enters as a noisy measurement,
!   ln RV(t) = ln(V(t-1) Delta) + c + e,  e ~ N(0, s^2),
! c absorbing the share of the day the intraday RV misses (overnight returns).
module qf_ssv
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    private

    real(dp), parameter :: pi = 3.141592653589793238_dp, twopi = 2*pi, log2pi = 1.8378770664093453_dp
    real(dp), parameter, public :: ssv_delta = 1.0_dp/252
    integer, parameter :: ngrid = 200, ntab = 8000
    real(dp), parameter :: zmax = 8, dz = zmax/ntab
    real(dp), parameter :: ylo = 0.02_dp, yhi = 2.2_dp      ! sqrt(V) grid: volatility 2 to 220 percent

    type, public :: ssv_params
        real(dp) :: kappa = 3, theta = 0.1_dp, a = 0, b = 0, sigma = 0.5_dp, rho = 0, lambda = 0
        real(dp) :: mu = 0, ms = 0, mc = 0
        real(dp) :: rvc = 0, rvs = 0.5_dp
    end type ssv_params

    type, public :: ssv_data
        integer :: n = 0
        real(dp), allocatable :: t(:), r(:), rv(:)
        logical :: have_rv = .false.
    end type ssv_data

    type, public :: ssv_result
        type(ssv_params) :: p
        real(dp) :: loglik = 0
        real(dp), allocatable :: value(:), se(:)
        character(len=8), allocatable :: names(:)
        integer :: iterations = 0
        logical :: converged = .false.
    end type ssv_result

    public :: ssv_theta, ssv_eta_zeta, ssv_cf, ssv_cf_constant, ssv_option, ssv_filter, ssv_loglik, ssv_fit
    public :: ssv_expected_variance

contains

    pure real(dp) function ssv_theta(p, t) result(th)
        type(ssv_params), intent(in) :: p
        real(dp), intent(in) :: t
        th = p%theta*exp(p%a*sin(twopi*t) + p%b*cos(twopi*t))
    end function ssv_theta

    ! eta >= 0 and zeta in [0, 1) of theta exp(eta sin(2 pi (t + zeta)))
    pure subroutine ssv_eta_zeta(p, eta, zeta)
        type(ssv_params), intent(in) :: p
        real(dp), intent(out) :: eta, zeta
        eta = hypot(p%a, p%b)
        zeta = 0
        if (eta > 0) zeta = modulo(atan2(p%b, p%a)/twopi, 1.0_dp)
    end subroutine ssv_eta_zeta

    ! Heston's B(s) for the characteristic function of ln F(T)/F(t) at u
    pure complex(dp) function bfun(p, u, s, beta, d, g) result(bb)
        type(ssv_params), intent(in) :: p
        complex(dp), intent(in) :: u, beta, d, g
        real(dp), intent(in) :: s
        complex(dp) :: e
        e = exp(-d*s)
        bb = (beta - d)/p%sigma**2*(1 - e)/(1 - g*e)
    end function bfun

    pure subroutine riccati(p, u, beta, d, g)
        type(ssv_params), intent(in) :: p
        complex(dp), intent(in) :: u
        complex(dp), intent(out) :: beta, d, g
        complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)
        beta = (p%kappa + p%lambda) - p%rho*p%sigma*ci*u
        d = sqrt(beta**2 + p%sigma**2*(u*u + ci*u))
        g = (beta - d)/(beta + d)
    end subroutine riccati

    ! E^Q[exp(i u ln F(t0 + tau)/F(t0)) | V(t0) = v0], seasonal theta
    pure complex(dp) function ssv_cf(p, u, v0, t0, tau) result(phi)
        type(ssv_params), intent(in) :: p
        complex(dp), intent(in) :: u
        real(dp), intent(in) :: v0, t0, tau
        complex(dp) :: beta, d, g, a
        real(dp) :: x(8), w(8), h, s, tm
        integer :: np, ip, i

        call riccati(p, u, beta, d, g)
        call gl8(x, w)
        tm = t0 + tau
        np = max(2, ceiling(tau*24))
        h = tau/np
        a = 0
        do ip = 1, np
            do i = 1, 8
                s = h*(ip - 1) + h*(x(i) + 1)/2
                a = a + w(i)*h/2*p%kappa*ssv_theta(p, tm - s)*bfun(p, u, s, beta, d, g)
            end do
        end do
        phi = exp(a + bfun(p, u, tau, beta, d, g)*v0)
    end function ssv_cf

    ! the same with constant theta in closed form (Heston), a check
    pure complex(dp) function ssv_cf_constant(p, u, v0, tau) result(phi)
        type(ssv_params), intent(in) :: p
        complex(dp), intent(in) :: u
        real(dp), intent(in) :: v0, tau
        complex(dp) :: beta, d, g, a

        call riccati(p, u, beta, d, g)
        a = p%kappa*p%theta/p%sigma**2*((beta - d)*tau - 2*log((1 - g*exp(-d*tau))/(1 - g)))
        phi = exp(a + bfun(p, u, tau, beta, d, g)*v0)
    end function ssv_cf_constant

    ! European call (side 1) or put (side -1) expiring at t0 + tau on the
    ! futures price f, discount factor disc, current variance v0
    pure real(dp) function ssv_option(p, side, f, k, disc, v0, t0, tau) result(c)
        type(ssv_params), intent(in) :: p
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, disc, v0, t0, tau
        complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)
        real(dp) :: x(8), w(8), lk, u, lo, wid, panel, tot
        integer :: ip, i

        call gl8(x, w)
        lk = log(f/k)
        tot = 0
        lo = 0
        do ip = 1, 4000
            wid = 0.5_dp + 0.1_dp*lo
            panel = 0
            do i = 1, 8
                u = lo + wid*(x(i) + 1)/2
                panel = panel + w(i)*wid/2*real(exp(ci*u*lk)*ssv_cf(p, cmplx(u, -0.5_dp, dp), v0, t0, tau), dp) &
                    /(u*u + 0.25_dp)
            end do
            tot = tot + panel
            lo = lo + wid
            if (lo > 20 .and. abs(panel) < 1.0e-14_dp*abs(tot)) exit
        end do
        c = disc*(f - sqrt(f*k)/pi*tot)
        if (side == -1) c = c - disc*(f - k)
    end function ssv_option

    ! E^Q[V(t0 + tau)] by Euler on a fine grid (for the term structure of
    ! expected variance)
    pure real(dp) function ssv_expected_variance(p, v0, t0, tau) result(v)
        type(ssv_params), intent(in) :: p
        real(dp), intent(in) :: v0, t0, tau
        integer :: i, n
        real(dp) :: h
        n = max(10, ceiling(tau*2000))
        h = tau/n
        v = v0
        do i = 1, n
            v = v + h*(p%kappa*ssv_theta(p, t0 + (i - 0.5_dp)*h) - (p%kappa + p%lambda)*v)
        end do
    end function ssv_expected_variance

    pure subroutine gl8(x, w)
        real(dp), intent(out) :: x(8), w(8)
        x = [-0.9602898564975363_dp, -0.7966664774136267_dp, -0.5255324099163290_dp, -0.1834346424956498_dp, &
            0.1834346424956498_dp, 0.5255324099163290_dp, 0.7966664774136267_dp, 0.9602898564975363_dp]
        w = [0.1012285362903763_dp, 0.2223810344533745_dp, 0.3137066458778873_dp, 0.3626837833783620_dp, &
            0.3626837833783620_dp, 0.3137066458778873_dp, 0.2223810344533745_dp, 0.1012285362903763_dp]
    end subroutine gl8

    ! ------------------------------------------------------------ filter

    ! log-likelihood of the returns (and realized variances if use_rv) with
    ! the per-date terms, and optionally the filtered mean of V(t) after
    ! each date. The first date only initializes (its term is zero).
    subroutine ssv_filter(p, dat, use_rv, ll, lldate, vmean)
        type(ssv_params), intent(in) :: p
        type(ssv_data), intent(in) :: dat
        logical, intent(in) :: use_rv
        real(dp), intent(out) :: ll
        real(dp), intent(out), optional :: lldate(:), vmean(:)
        real(dp) :: y(ngrid), v(ngrid), e(0:ngrid), w(ngrid), wn(ngrid), lik(ngrid), dy, m, s, z0, z1, pr(ngrid), &
            tot, sh, rt, th, dl, mu, cdf_lo, cdf_hi, lrv, thr, tab(-ntab:ntab)
        integer :: i, j, jlo, jhi, k

        ll = 0
        if (present(lldate)) lldate = 0
        do i = -ntab, ntab
            tab(i) = 0.5_dp*erfc(-i*dz/sqrt(2.0_dp))
        end do
        dl = ssv_delta
        dy = (yhi - ylo)/(ngrid - 1)
        y = [(ylo + (i - 1)*dy, i = 1, ngrid)]
        v = y*y
        e(0) = 0
        do i = 1, ngrid - 1
            e(i) = ((y(i) + y(i + 1))/2)**2
        end do
        e(ngrid) = huge(1.0_dp)
        ! start from the stationary gamma law of the CIR at theta(t1)
        th = ssv_theta(p, dat%t(1))
        sh = 2*p%kappa*th/p%sigma**2
        w = (sh - 1)*log(v) - 2*p%kappa/p%sigma**2*v + log(2*y*dy)
        w = exp(w - maxval(w))
        w = w/sum(w)
        if (present(vmean)) vmean(1) = sum(w*v)
        do k = 2, dat%n
            rt = dat%r(k)
            mu = p%mu + p%ms*sin(twopi*dat%t(k)) + p%mc*cos(twopi*dat%t(k))
            th = ssv_theta(p, dat%t(k - 1))
            lik = -0.5_dp*(log2pi + log(v*dl) + (rt - mu*dl)**2/(v*dl))
            if (use_rv .and. dat%rv(k) > 0) then
                lrv = log(dat%rv(k))
                lik = lik - 0.5_dp*(log2pi + 2*log(p%rvs) + ((lrv - log(v*dl) - p%rvc)/p%rvs)**2)
            end if
            sh = maxval(lik)
            lik = exp(lik - sh)
            wn = 0
            thr = 1.0e-13_dp*maxval(w*lik)
            do i = 1, ngrid
                if (w(i)*lik(i) <= thr) cycle
                m = v(i) + p%kappa*(th - v(i))*dl + p%sigma*p%rho*(rt - mu*dl)
                s = p%sigma*sqrt(max(v(i)*dl*(1 - p%rho**2), 1.0e-300_dp))
                jlo = max(1, int((sqrt(max(m - 5*s, v(1))) - ylo)/dy))
                jhi = min(ngrid, int((sqrt(max(m + 5*s, v(1))) - ylo)/dy) + 2)
                z0 = (e(jlo - 1) - m)/s
                cdf_lo = merge(0.0_dp, phi_tab(z0), jlo == 1)
                tot = 0
                do j = jlo, jhi
                    if (j == ngrid) then
                        cdf_hi = 1
                    else
                        z1 = (e(j) - m)/s
                        cdf_hi = phi_tab(z1)
                    end if
                    pr(j) = cdf_hi - cdf_lo
                    cdf_lo = cdf_hi
                    tot = tot + pr(j)
                end do
                if (tot <= 0) then
                    j = min(ngrid, max(1, nint((sqrt(max(m, v(1))) - ylo)/dy) + 1))
                    wn(j) = wn(j) + w(i)*lik(i)
                else
                    wn(jlo:jhi) = wn(jlo:jhi) + w(i)*lik(i)*pr(jlo:jhi)/tot
                end if
            end do
            tot = sum(wn)
            if (.not. (tot > 0)) then
                ll = -huge(1.0_dp)
                return
            end if
            ! log of sum_i w_i L_i (L_i was rescaled by exp(-sh))
            z0 = log(tot) + sh
            ll = ll + z0
            if (present(lldate)) lldate(k) = z0
            w = wn/tot
            if (present(vmean)) vmean(k) = sum(w*v)
        end do
    contains
        ! standard normal cdf by linear interpolation in a table (error < 2e-7)
        pure real(dp) function phi_tab(z) result(f)
            real(dp), intent(in) :: z
            real(dp) :: x
            integer :: i0
            if (z <= -zmax) then
                f = 0
            else if (z >= zmax) then
                f = 1
            else
                x = z/dz
                i0 = floor(x)
                f = tab(i0) + (x - i0)*(tab(i0 + 1) - tab(i0))
            end if
        end function phi_tab
    end subroutine ssv_filter

    real(dp) function ssv_loglik(p, dat, use_rv) result(ll)
        type(ssv_params), intent(in) :: p
        type(ssv_data), intent(in) :: dat
        logical, intent(in) :: use_rv
        call ssv_filter(p, dat, use_rv, ll)
    end function ssv_loglik

    ! ------------------------------------------------------------- fit

    pure function names_of(seasonal, use_rv) result(nm)
        logical, intent(in) :: seasonal, use_rv
        character(len=8), allocatable :: nm(:)
        nm = [character(len=8) :: 'kappa', 'theta', 'sigma', 'rho', 'mu', 'mu_sin', 'mu_cos']
        if (seasonal) nm = [character(len=8) :: nm, 'a_sin', 'b_cos']
        if (use_rv) nm = [character(len=8) :: nm, 'rv_c', 'rv_s']
    end function names_of

    pure function to_theta(p, seasonal, use_rv) result(x)
        type(ssv_params), intent(in) :: p
        logical, intent(in) :: seasonal, use_rv
        real(dp), allocatable :: x(:)
        x = [log(p%kappa), log(p%theta), log(p%sigma), atanh(p%rho/0.99_dp), p%mu, p%ms, p%mc]
        if (seasonal) x = [x, p%a, p%b]
        if (use_rv) x = [x, p%rvc, log(p%rvs)]
    end function to_theta

    pure function from_theta(tmpl, x, seasonal, use_rv) result(p)
        type(ssv_params), intent(in) :: tmpl
        real(dp), intent(in) :: x(:)
        logical, intent(in) :: seasonal, use_rv
        type(ssv_params) :: p
        integer :: i
        p = tmpl
        p%kappa = exp(min(x(1), 6.0_dp))
        p%theta = exp(min(x(2), 3.0_dp))
        p%sigma = exp(min(x(3), 2.0_dp))
        p%rho = 0.99_dp*tanh(x(4))
        p%mu = x(5)
        p%ms = x(6)
        p%mc = x(7)
        i = 7
        if (seasonal) then
            p%a = x(i + 1)
            p%b = x(i + 2)
            i = i + 2
        else
            p%a = 0
            p%b = 0
        end if
        if (use_rv) then
            p%rvc = x(i + 1)
            p%rvs = exp(x(i + 2))
        end if
    end function from_theta

    pure function natural(p, seasonal, use_rv) result(v)
        type(ssv_params), intent(in) :: p
        logical, intent(in) :: seasonal, use_rv
        real(dp), allocatable :: v(:)
        v = [p%kappa, p%theta, p%sigma, p%rho, p%mu, p%ms, p%mc]
        if (seasonal) v = [v, p%a, p%b]
        if (use_rv) v = [v, p%rvc, p%rvs]
    end function natural

    ! maximum likelihood from each start, keeping the best; seasonal frees
    ! a and b (else theta is constant), use_rv adds the RV measurement
    subroutine ssv_fit(dat, starts, seasonal, use_rv, res, no_se)
        type(ssv_data), intent(in) :: dat
        type(ssv_params), intent(in) :: starts(:)
        logical, intent(in) :: seasonal, use_rv
        type(ssv_result), intent(out) :: res
        logical, intent(in), optional :: no_se
        real(dp), allocatable :: x(:), xb(:)
        real(dp) :: f, fbest
        integer :: k, it
        logical :: conv
        type(ssv_params) :: tmpl

        fbest = huge(1.0_dp)
        do k = 1, size(starts)
            tmpl = starts(k)
            x = to_theta(tmpl, seasonal, use_rv)
            call bfgs_minimize_fd(objective, x, 500, 1.0e-6_dp, f, it, conv, h_fd=1.0e-5_dp)
            if (f < fbest) then
                fbest = f
                xb = x
                res%iterations = it
                res%converged = conv
                res%p = from_theta(tmpl, x, seasonal, use_rv)
            end if
        end do
        res%loglik = ssv_loglik(res%p, dat, use_rv)
        res%names = names_of(seasonal, use_rv)
        res%value = natural(res%p, seasonal, use_rv)
        allocate(res%se(size(res%value)))
        res%se = ieee_value(0.0_dp, ieee_quiet_nan)
        if (present(no_se)) then
            if (no_se) return
        end if
        call sandwich(xb)
    contains
        subroutine objective(xx, ff)
            real(dp), intent(in) :: xx(:)
            real(dp), intent(out) :: ff
            real(dp) :: l
            l = ssv_loglik(from_theta(tmpl, xx, seasonal, use_rv), dat, use_rv)
            ff = merge(huge(1.0_dp)/4, -l/dat%n, l <= -huge(1.0_dp) .or. l /= l)
        end subroutine objective

        ! sandwich covariance in the natural parameters: Hessian by central
        ! differences of the per-date scores' sum, outer product of scores
        subroutine sandwich(x0)
            real(dp), intent(in) :: x0(:)
            integer :: np, i, j
            real(dp), allocatable :: sc(:, :), lp(:), lm(:), hes(:, :), opg(:, :), hi(:, :), jac(:, :), cov(:, :), &
                xx(:), g(:, :)
            real(dp) :: h, l0
            logical :: ok

            np = size(x0)
            allocate(sc(dat%n, np), lp(dat%n), lm(dat%n), hes(np, np), opg(np, np), jac(np, np), g(np, 2))
            h = 1.0e-4_dp
            do i = 1, np
                xx = x0
                xx(i) = x0(i) + h
                call ssv_filter(from_theta(tmpl, xx, seasonal, use_rv), dat, use_rv, l0, lldate=lp)
                xx(i) = x0(i) - h
                call ssv_filter(from_theta(tmpl, xx, seasonal, use_rv), dat, use_rv, l0, lldate=lm)
                sc(:, i) = (lp - lm)/(2*h)
            end do
            opg = matmul(transpose(sc), sc)
            do i = 1, np
                do j = i, np
                    hes(i, j) = d2(x0, i, j, 2.0e-4_dp)
                    hes(j, i) = hes(i, j)
                end do
            end do
            call invert(-hes, hi, ok)
            if (.not. ok) return
            cov = matmul(hi, matmul(opg, hi))
            ! Jacobian of natural parameters in the optimizer coordinates
            do i = 1, np
                xx = x0
                xx(i) = x0(i) + 1.0e-6_dp
                g(:, 1) = natural(from_theta(tmpl, xx, seasonal, use_rv), seasonal, use_rv)
                xx(i) = x0(i) - 1.0e-6_dp
                g(:, 2) = natural(from_theta(tmpl, xx, seasonal, use_rv), seasonal, use_rv)
                jac(:, i) = (g(:, 1) - g(:, 2))/2.0e-6_dp
            end do
            cov = matmul(jac, matmul(cov, transpose(jac)))
            do i = 1, np
                res%se(i) = sqrt(max(cov(i, i), 0.0_dp))
            end do
        end subroutine sandwich

        real(dp) function d2(x0, i, j, h) result(v)
            real(dp), intent(in) :: x0(:), h
            integer, intent(in) :: i, j
            real(dp) :: xx(size(x0)), fpp, fpm, fmp, fmm
            xx = x0
            xx(i) = xx(i) + h
            xx(j) = xx(j) + h
            fpp = ssv_loglik(from_theta(tmpl, xx, seasonal, use_rv), dat, use_rv)
            xx = x0
            xx(i) = xx(i) + h
            xx(j) = xx(j) - h
            fpm = ssv_loglik(from_theta(tmpl, xx, seasonal, use_rv), dat, use_rv)
            xx = x0
            xx(i) = xx(i) - h
            xx(j) = xx(j) + h
            fmp = ssv_loglik(from_theta(tmpl, xx, seasonal, use_rv), dat, use_rv)
            xx = x0
            xx(i) = xx(i) - h
            xx(j) = xx(j) - h
            fmm = ssv_loglik(from_theta(tmpl, xx, seasonal, use_rv), dat, use_rv)
            v = (fpp - fpm - fmp + fmm)/(4*h*h)
        end function d2
    end subroutine ssv_fit

    pure subroutine invert(a, ainv, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), allocatable, intent(out) :: ainv(:, :)
        logical, intent(out) :: ok
        real(dp), allocatable :: m(:, :)
        real(dp) :: piv
        integer :: n, i, j, k
        n = size(a, 1)
        m = a
        allocate(ainv(n, n))
        ainv = 0
        do i = 1, n
            ainv(i, i) = 1
        end do
        ok = .false.
        do k = 1, n
            j = maxloc(abs(m(k:, k)), 1) + k - 1
            if (abs(m(j, k)) < 1.0e-300_dp) return
            if (j /= k) then
                m([k, j], :) = m([j, k], :)
                ainv([k, j], :) = ainv([j, k], :)
            end if
            piv = m(k, k)
            m(k, :) = m(k, :)/piv
            ainv(k, :) = ainv(k, :)/piv
            do i = 1, n
                if (i == k) cycle
                ainv(i, :) = ainv(i, :) - m(i, k)*ainv(k, :)
                m(i, :) = m(i, :) - m(i, k)*m(k, :)
            end do
        end do
        ok = .true.
    end subroutine invert


end module qf_ssv

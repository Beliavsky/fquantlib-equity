! Level-dependent volatility of commodity futures returns, with the
! Samuelson (maturity) effect and a calendar seasonal, without GARCH.
!
! Observations: daily log returns r of the same contract (roll days and the
! last days before expiry dropped) for several tenors j of a futures panel
! (qf_schwartz97's s97_panel from tools/futures_panel.py --daily), with
!   tau   years to the contract's last trade,
!   d     the deviation of the front contract's log price on the previous
!         day from its trailing mean over the previous W years (an expanding
!         window until W years of history exist): the long-run price level,
!   slope the annualized basis between the first and k-th columns on the
!         previous day, (ln F_1 - ln F_k)/(tau_k - tau_1): > 0 backwardation.
! Daily variance (per trading day), r = sqrt(h) e with e standardized
! Student-t (nu > 2) or Gaussian:
!   log form:        log h = c + s e^{-kappa tau} + L (1 + lam e^{-kappa tau}) + g slope + S(t)
!   components form: h = e^{S(t)} (e^c + e^{c_S} e^{-2 kappa tau} e^{L + g slope})
! with L = a d + b d^2 and S(t) = sum_h (u_h cos 2 pi h t + w_h sin 2 pi h t).
! b > 0 makes variance U-shaped in d, minimal at d* = -a/(2b); lam > 0
! concentrates the level effect at short maturities; in the components form
! the level effect acts only on the short-maturity (Samuelson) component.
! Estimation maximizes the composite log-likelihood (returns of different
! tenors on a date treated as independent; inference therefore clusters by
! date or resamples whole dates). Block bootstrap: circular blocks of
! consecutive dates, as date weights in the likelihood.
module qf_level_vol
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_schwartz97, only: s97_panel
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private

    real(dp), parameter :: twopi = 6.283185307179586477_dp, pi = 3.141592653589793238_dp

    type, public :: lv_data
        integer :: n = 0, ndates = 0
        real(dp), allocatable :: r(:), tau(:), d(:), slope(:), t(:)
        integer, allocatable :: date(:), tenor(:)     ! date index (1..ndates) and panel column
        real(dp), allocatable :: hc(:, :), hs(:, :)    ! cos, sin 2 pi h t (h = 1..3) by observation (lv_prepare)
        character(len=10), allocatable :: date_str(:)  ! by date index
    end type lv_data

    ! which terms the model has; the parameter vector holds the included ones
    ! in the order c, s (or c_S), log kappa, a, b, lam, g, u_1, w_1, ..., log(nu - 2)
    type, public :: lv_spec
        logical :: components = .false., level = .false., inter = .false., slope = .false.
        logical :: student = .true., fix_kappa = .false.
        integer :: nharm = 0
        real(dp) :: kappa = 2                          ! used when fix_kappa
    end type lv_spec

    type, public :: lv_fit
        type(lv_spec) :: spec
        real(dp), allocatable :: theta(:), se_hess(:), se_cluster(:)
        character(len=8), allocatable :: names(:)
        real(dp) :: loglik = 0
        integer :: iterations = 0
        logical :: converged = .false.
    end type lv_fit

    public :: lv_prepare, lv_build, lv_size, lv_names, lv_start, lv_loglik, lv_obs_loglik, lv_fit_model, lv_logh, &
        lv_bin_vol, lv_block_weights, lv_param, lv_nu

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    ! Build the observations from a daily panel: tenors cols(:), window W
    ! years, slope between column 1 and column kslope, sample from
    ! start_years after the first date, returns dropped when tau < tau_min.
    subroutine lv_build(panel, cols, window, kslope, start_years, tau_min, dat)
        type(s97_panel), intent(in) :: panel
        integer, intent(in) :: cols(:), kslope
        real(dp), intent(in) :: window, start_years, tau_min
        type(lv_data), intent(out) :: dat
        real(dp), allocatable :: dd(:), sl(:), csum(:)
        integer, allocatable :: ccnt(:), map(:)
        real(dp) :: t0
        integer :: i, j, k, lo, n, m, nd
        real(dp) :: rr(size(cols)*panel%n), tt(size(cols)*panel%n), dv(size(cols)*panel%n), &
            sv(size(cols)*panel%n), ti(size(cols)*panel%n)
        integer :: di(size(cols)*panel%n), tj(size(cols)*panel%n)

        n = panel%n
        ! trailing mean of the front log price by cumulative sums over finite values
        allocate(dd(n), sl(n), csum(0:n), ccnt(0:n), map(n))
        csum(0) = 0
        ccnt(0) = 0
        do i = 1, n
            csum(i) = csum(i - 1)
            ccnt(i) = ccnt(i - 1)
            if (.not. ieee_is_nan(panel%y(i, 1))) then
                csum(i) = csum(i) + panel%y(i, 1)
                ccnt(i) = ccnt(i) + 1
            end if
        end do
        lo = 1
        do i = 1, n
            do while (panel%t(lo) < panel%t(i) - window)
                lo = lo + 1
            end do
            dd(i) = nan()
            if (ccnt(i) - ccnt(lo - 1) > 0 .and. .not. ieee_is_nan(panel%y(i, 1))) &
                dd(i) = panel%y(i, 1) - (csum(i) - csum(lo - 1))/(ccnt(i) - ccnt(lo - 1))
            sl(i) = nan()
            if (.not. ieee_is_nan(panel%y(i, 1)) .and. .not. ieee_is_nan(panel%y(i, kslope))) then
                if (panel%tau(i, kslope) > panel%tau(i, 1) + 1.0e-6_dp) sl(i) = (panel%y(i, 1) - &
                    panel%y(i, kslope))/(panel%tau(i, kslope) - panel%tau(i, 1))
            end if
        end do
        t0 = panel%t(1) + start_years
        m = 0
        map = 0
        nd = 0
        do i = 2, n
            if (panel%t(i) < t0) cycle
            if (ieee_is_nan(dd(i - 1)) .or. ieee_is_nan(sl(i - 1))) cycle
            do k = 1, size(cols)
                j = cols(k)
                if (ieee_is_nan(panel%y(i, j)) .or. ieee_is_nan(panel%y(i - 1, j))) cycle
                if (abs(panel%tdel(i, j) - panel%tdel(i - 1, j)) > 1.0e-6_dp) cycle   ! roll
                if (panel%tau(i, j) < tau_min) cycle
                if (map(i) == 0) then
                    nd = nd + 1
                    map(i) = nd
                end if
                m = m + 1
                rr(m) = panel%y(i, j) - panel%y(i - 1, j)
                tt(m) = panel%tau(i, j)
                dv(m) = dd(i - 1)
                sv(m) = sl(i - 1)
                ti(m) = panel%t(i)
                di(m) = map(i)
                tj(m) = j
            end do
        end do
        dat%n = m
        dat%ndates = nd
        dat%r = rr(1:m)
        dat%tau = tt(1:m)
        dat%d = dv(1:m)
        dat%slope = sv(1:m)
        dat%t = ti(1:m)
        dat%date = di(1:m)
        dat%tenor = tj(1:m)
        allocate(dat%date_str(nd))
        do i = 1, n
            if (map(i) > 0) dat%date_str(map(i)) = panel%date(i)
        end do
        call lv_prepare(dat)
    end subroutine lv_build

    ! cache the calendar harmonics of each observation (call after filling t)
    pure subroutine lv_prepare(dat)
        type(lv_data), intent(inout) :: dat
        integer :: h

        if (allocated(dat%hc)) deallocate(dat%hc, dat%hs)
        allocate(dat%hc(3, dat%n), dat%hs(3, dat%n))
        do h = 1, 3
            dat%hc(h, :) = cos(twopi*h*dat%t)
            dat%hs(h, :) = sin(twopi*h*dat%t)
        end do
    end subroutine lv_prepare

    pure integer function lv_size(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = 2 + merge(0, 1, sp%fix_kappa) + merge(2, 0, sp%level) + merge(1, 0, sp%inter .and. sp%level .and. &
            .not. sp%components) + merge(1, 0, sp%slope) + 2*sp%nharm + merge(1, 0, sp%student)
    end function lv_size

    pure function lv_names(sp) result(nm)
        type(lv_spec), intent(in) :: sp
        character(len=8) :: nm(lv_size(sp))
        integer :: k, h

        nm(1) = 'c'
        nm(2) = merge('c_S     ', 's       ', sp%components)
        k = 2
        if (.not. sp%fix_kappa) then
            k = k + 1
            nm(k) = 'logkappa'
        end if
        if (sp%level) then
            nm(k + 1) = 'a'
            nm(k + 2) = 'b'
            k = k + 2
            if (sp%inter .and. .not. sp%components) then
                k = k + 1
                nm(k) = 'lam'
            end if
        end if
        if (sp%slope) then
            k = k + 1
            nm(k) = 'g_slope'
        end if
        do h = 1, sp%nharm
            write(nm(k + 1), '(a,i0)') 'cos', h
            write(nm(k + 2), '(a,i0)') 'sin', h
            k = k + 2
        end do
        if (sp%student) nm(k + 1) = 'lognu_2'
    end function lv_names

    ! value of a named parameter (NaN if absent): kappa and nu are returned
    ! on their natural scales
    pure real(dp) function lv_param(sp, th, name) result(v)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        character(len=*), intent(in) :: name
        character(len=8) :: nm(lv_size(sp))
        integer :: k

        v = nan()
        if (name == 'kappa' .and. sp%fix_kappa) then
            v = sp%kappa
            return
        end if
        nm = lv_names(sp)
        do k = 1, size(nm)
            if (name == 'kappa' .and. nm(k) == 'logkappa') v = exp(th(k))
            if (name == 'nu' .and. nm(k) == 'lognu_2') v = 2 + exp(th(k))
            if (trim(nm(k)) == name) v = th(k)
        end do
    end function lv_param

    pure real(dp) function lv_nu(sp, th) result(nu)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)

        nu = huge(1.0_dp)
        if (sp%student) nu = 2 + exp(th(size(th)))
    end function lv_nu

    ! starting values: c from the mean squared return
    pure function lv_start(sp, dat) result(th)
        type(lv_spec), intent(in) :: sp
        type(lv_data), intent(in) :: dat
        real(dp) :: th(lv_size(sp))
        real(dp) :: v

        v = sum(dat%r**2)/max(dat%n, 1)
        th = 0
        th(1) = log(v)
        if (sp%components) then
            th(1) = log(0.6_dp*v)
            th(2) = log(0.6_dp*v)
        else
            th(2) = 0.3_dp
        end if
        if (.not. sp%fix_kappa) th(3) = log(sp%kappa)
        if (sp%student) th(size(th)) = log(4.0_dp)
    end function lv_start

    ! log h of observation (tau, d, slope, t)
    pure real(dp) function lv_logh(sp, th, tau, d, slope, t) result(lh)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:), tau, d, slope, t
        real(dp) :: hc(3), hs(3)
        integer :: h

        do h = 1, 3
            hc(h) = cos(twopi*h*t)
            hs(h) = sin(twopi*h*t)
        end do
        lh = logh_core(sp, th, tau, d, slope, hc, hs)
    end function lv_logh

    ! log h given cos, sin 2 pi h t
    pure real(dp) function logh_core(sp, th, tau, d, slope, hc, hs) result(lh)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:), tau, d, slope, hc(3), hs(3)
        real(dp) :: kap, e, lev, seas
        integer :: k, h

        k = 2
        if (sp%fix_kappa) then
            kap = sp%kappa
        else
            k = 3
            kap = exp(th(3))
        end if
        e = exp(-kap*tau)
        lev = 0
        if (sp%level) then
            lev = th(k + 1)*d + th(k + 2)*d*d
            k = k + 2
            if (sp%inter .and. .not. sp%components) then
                k = k + 1
                lev = lev*(1 + th(k)*e)
            end if
        end if
        if (sp%slope) then
            k = k + 1
            lev = lev + th(k)*slope
        end if
        seas = 0
        do h = 1, sp%nharm
            seas = seas + th(k + 1)*hc(h) + th(k + 2)*hs(h)
            k = k + 2
        end do
        if (sp%components) then
            lh = seas + log(exp(th(1)) + exp(th(2) + lev)*e*e)
        else
            lh = th(1) + th(2)*e + lev + seas
        end if
    end function logh_core

    ! log-likelihood of each observation
    pure subroutine lv_obs_loglik(sp, th, dat, l)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        type(lv_data), intent(in) :: dat
        real(dp), intent(out) :: l(:)
        real(dp) :: nu, cst, lh, h
        integer :: i

        nu = lv_nu(sp, th)
        if (sp%student) cst = log_gamma(0.5_dp*(nu + 1)) - log_gamma(0.5_dp*nu) - 0.5_dp*log(pi*(nu - 2))
        do i = 1, dat%n
            lh = logh_core(sp, th, dat%tau(i), dat%d(i), dat%slope(i), dat%hc(:, i), dat%hs(:, i))
            h = exp(lh)
            if (sp%student) then
                l(i) = cst - 0.5_dp*lh - 0.5_dp*(nu + 1)*log(1 + dat%r(i)**2/((nu - 2)*h))
            else
                l(i) = -0.5_dp*(log(twopi) + lh + dat%r(i)**2/h)
            end if
        end do
    end subroutine lv_obs_loglik

    ! composite log-likelihood, optionally weighted by date (bootstrap)
    real(dp) function lv_loglik(sp, th, dat, wdate) result(ll)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        type(lv_data), intent(in) :: dat
        real(dp), intent(in), optional :: wdate(:)
        real(dp) :: l(dat%n)

        ll = -huge(1.0_dp)
        if (any(abs(th) > 50)) return
        call lv_obs_loglik(sp, th, dat, l)
        if (present(wdate)) then
            ll = sum(wdate(dat%date)*l)
        else
            ll = sum(l)
        end if
        if (ll /= ll) ll = -huge(1.0_dp)
    end function lv_loglik

    ! maximize from th0; with se, Hessian and date-clustered sandwich standard errors
    subroutine lv_fit_model(sp, dat, th0, res, wdate, se)
        type(lv_spec), intent(in) :: sp
        type(lv_data), intent(in) :: dat
        real(dp), intent(in) :: th0(:)
        type(lv_fit), intent(out) :: res
        real(dp), intent(in), optional :: wdate(:)
        logical, intent(in), optional :: se
        real(dp) :: v(size(th0)), f
        integer :: it
        logical :: conv

        v = th0
        call bfgs_minimize_fd(objective, v, 500, 1.0e-6_dp, f, it, conv, h_fd=1.0e-6_dp)
        res%spec = sp
        res%theta = v
        res%names = lv_names(sp)
        res%iterations = it
        res%converged = conv
        res%loglik = lv_loglik(sp, v, dat, wdate)
        if (present(se)) then
            if (se) call standard_errors(sp, dat, res)
        end if
    contains
        subroutine objective(x, fx)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: fx
            real(dp) :: l

            l = lv_loglik(sp, x, dat, wdate)
            fx = merge(huge(1.0_dp)/4, -l/dat%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine lv_fit_model

    subroutine standard_errors(sp, dat, res)
        type(lv_spec), intent(in) :: sp
        type(lv_data), intent(in) :: dat
        type(lv_fit), intent(inout) :: res
        integer :: np, i, j
        real(dp) :: th(size(res%theta)), hs(size(res%theta), size(res%theta)), hi(size(res%theta), size(res%theta)), &
            sc(dat%ndates, size(res%theta)), lp(dat%n), lm(dat%n), f0, fpp, fpm, fmp, fmm, b(size(res%theta), &
            size(res%theta))
        real(dp), parameter :: hh = 1.0e-3_dp
        logical :: ok

        np = size(res%theta)
        th = res%theta
        allocate(res%se_hess(np), res%se_cluster(np))
        res%se_hess = nan()
        res%se_cluster = nan()
        f0 = lv_loglik(sp, th, dat)
        do i = 1, np
            do j = i, np
                if (i == j) then
                    hs(i, i) = -(ll_shift(i, hh, i, 0.0_dp) - 2*f0 + ll_shift(i, -hh, i, 0.0_dp))/hh**2
                else
                    fpp = ll_shift(i, hh, j, hh)
                    fpm = ll_shift(i, hh, j, -hh)
                    fmp = ll_shift(i, -hh, j, hh)
                    fmm = ll_shift(i, -hh, j, -hh)
                    hs(i, j) = -(fpp - fpm - fmp + fmm)/(4*hh*hh)
                    hs(j, i) = hs(i, j)
                end if
            end do
            th(i) = res%theta(i) + 1.0e-4_dp
            call lv_obs_loglik(sp, th, dat, lp)
            th(i) = res%theta(i) - 1.0e-4_dp
            call lv_obs_loglik(sp, th, dat, lm)
            th(i) = res%theta(i)
            sc(:, i) = 0
            do j = 1, dat%n
                sc(dat%date(j), i) = sc(dat%date(j), i) + (lp(j) - lm(j))/2.0e-4_dp
            end do
        end do
        call invert(hs, hi, ok)
        if (.not. ok) return
        b = matmul(transpose(sc), sc)
        b = matmul(hi, matmul(b, hi))
        do i = 1, np
            res%se_hess(i) = sqrt(max(hi(i, i), 0.0_dp))
            res%se_cluster(i) = sqrt(max(b(i, i), 0.0_dp))
        end do
    contains
        real(dp) function ll_shift(i1, h1, i2, h2) result(l)
            integer, intent(in) :: i1, i2
            real(dp), intent(in) :: h1, h2
            real(dp) :: x(size(res%theta))

            x = res%theta
            x(i1) = x(i1) + h1
            x(i2) = x(i2) + h2
            l = lv_loglik(sp, x, dat)
        end function ll_shift
    end subroutine standard_errors

    pure subroutine invert(a, ainv, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ainv(:, :)
        logical, intent(out) :: ok
        real(dp) :: w(size(a, 1), 2*size(a, 1)), row(2*size(a, 1))
        integer :: n, i, j, p

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do i = 1, n
            w(i, n + i) = 1
        end do
        ok = .false.
        do i = 1, n
            p = maxloc(abs(w(i:n, i)), 1) + i - 1
            if (abs(w(p, i)) <= tiny(1.0_dp)) return
            if (p /= i) then
                row = w(i, :)
                w(i, :) = w(p, :)
                w(p, :) = row
            end if
            w(i, :) = w(i, :)/w(i, i)
            do j = 1, n
                if (j /= i) w(j, :) = w(j, :) - w(j, i)*w(i, :)
            end do
        end do
        ainv = w(:, n + 1:)
        ok = .true.
    end subroutine invert

    ! annualized volatility sqrt(252 mean r^2) of the observations with
    ! lo <= d < hi and taulo <= tau < tauhi, weighted by date (bootstrap);
    ! nobs is the (unweighted) number of observations, nyears the number of
    ! distinct calendar years among them
    subroutine lv_bin_vol(dat, lo, hi, taulo, tauhi, vol, nobs, nyears, wdate)
        type(lv_data), intent(in) :: dat
        real(dp), intent(in) :: lo, hi, taulo, tauhi
        real(dp), intent(out) :: vol
        integer, intent(out) :: nobs, nyears
        real(dp), intent(in), optional :: wdate(:)
        real(dp) :: s, w, wi
        logical :: seen(1900:2100)
        integer :: i, y

        s = 0
        w = 0
        nobs = 0
        seen = .false.
        do i = 1, dat%n
            if (dat%d(i) < lo .or. dat%d(i) >= hi .or. dat%tau(i) < taulo .or. dat%tau(i) >= tauhi) cycle
            wi = 1
            if (present(wdate)) wi = wdate(dat%date(i))
            s = s + wi*dat%r(i)**2
            w = w + wi
            nobs = nobs + 1
            y = min(2100, max(1900, int(dat%t(i))))
            seen(y) = .true.
        end do
        nyears = 0
        do y = 1900, 2100
            if (seen(y)) nyears = nyears + 1
        end do
        vol = nan()
        if (w > 0) vol = sqrt(252*s/w)
    end subroutine lv_bin_vol

    ! circular block bootstrap: how many times each date is drawn, in blocks
    ! of len consecutive dates, until ndates dates are drawn
    subroutine lv_block_weights(ndates, len, w)
        integer, intent(in) :: ndates, len
        real(dp), intent(out) :: w(:)
        real(dp) :: u
        integer :: drawn, s, k

        w = 0
        drawn = 0
        do while (drawn < ndates)
            call random_number(u)
            s = int(u*ndates)
            do k = 0, len - 1
                if (drawn >= ndates) exit
                w(modulo(s + k, ndates) + 1) = w(modulo(s + k, ndates) + 1) + 1
                drawn = drawn + 1
            end do
        end do
    end subroutine lv_block_weights
end module qf_level_vol

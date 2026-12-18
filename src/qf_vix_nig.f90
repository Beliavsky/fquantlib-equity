! VIX as a displaced Ornstein-Uhlenbeck process driven by a normal inverse
! Gaussian (NIG) Levy process:
!   VIX_t = c + exp(x_t),   dx = kappa (mu - x) dt + dL,
! L a NIG process with mean 0, variance sigma^2 per year and shape (alpha,
! beta): L_1 ~ NIG(alpha, beta, delta, m), delta = sigma^2 gamma^3/alpha^2,
! gamma = sqrt(alpha^2 - beta^2), m = -delta beta/gamma. Its cumulant per
! year is
!   psi(u) = m u + delta [gamma - sqrt(alpha^2 - (beta + u)^2)],
! finite for -alpha - beta < u < alpha - beta. NIG tails are semi-heavy,
! exp(-(alpha -+ beta)|x|) up to a power, so E[(VIX - c)^p] is finite for
! p < alpha - beta and the future needs no cap (a Student-t in its place
! would make E[VIX] infinite). alpha -> infinity with beta = 0 is the
! Gaussian displaced model (qf_vix_displaced). alpha and beta keep their
! values under time aggregation; delta scales with time, so the tails are
! heavier over short horizons than long ones.
!
! Pricing. x_tau = m_tau + Y, m_tau = mu + (x_0 - mu) e^{-kappa tau},
! Y = int_0^tau e^{-kappa(tau - s)} dL_s with cumulant
!   K(u) = int_0^tau psi(u e^{-kappa s}) ds
! (composite Gauss-Legendre, 8 panels of 16 nodes). Then
!   future  F = c + exp(m_tau + K(1))        (requires alpha - beta > 1),
!   put     (K - c) E[(1 - e^{Y + m_tau - ln(K - c)})^+] by COS on Y
!           (1024 terms, range +-12 sqrt(c2 + sqrt(c4)) from the cumulants),
!   call    by parity; for K <= c the put is 0 and the call F - K.
!
! Estimation (nig_fit). On a series at spacing dt, for each floor c on a
! grid (steps of 0.1 below the smallest level, searched coarse to fine): x = ln(VIX - c), the AR(1)
! x_{i+1} = a + b x_i + e_i by least squares, then the innovations fitted as
! NIG by maximum likelihood (Nelder-Mead; the innovation of the exact OU is
! not exactly NIG, but has the NIG's alpha and beta with delta scaled by
! h = (1 - b^2)/(2 kappa), its variance factor, which is exact as
! kappa dt -> 0). The profile log likelihood of the VIX series,
!   l(c) = sum ln f_NIG(e_i) - sum_{i>=2} ln(VIX_i - c),
! is maximized over the grid, with a likelihood-ratio 95% interval. This
! is a two-step (least squares, then NIG) quasi-likelihood; kappa = -ln b/dt,
! mu = a/(1 - b), alpha and beta from the innovations, sigma^2 = delta
! alpha^2/gamma^3 with delta = (innovation delta)/h.
module qf_vix_nig
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid
    use qf_vix_displaced, only: displaced_profile_loglik
    implicit none
    private

    real(dp), parameter :: pi = 3.14159265358979323846_dp
    integer, parameter :: ncos = 1024, npanel = 8, nnode = 16

    type, public :: nig_vix
        real(dp) :: c = 0              ! floor, VIX points
        real(dp) :: kappa = 0          ! mean reversion of ln(VIX - c), per year
        real(dp) :: mu = 0             ! long-run mean of ln(VIX - c)
        real(dp) :: sigma = 0          ! volatility of the driver, per sqrt(year)
        real(dp) :: alpha = 0          ! NIG tail parameter (per unit of ln(VIX - c))
        real(dp) :: beta = 0           ! NIG asymmetry, |beta| < alpha; > 0 for a heavier upper tail
    end type nig_vix

    type, public :: nig_fit_result
        real(dp) :: c, c_lo, c_hi                   ! floor, 95% likelihood-ratio interval
        real(dp) :: kappa, mu, sigma, alpha, beta
        real(dp) :: step_alpha_delta                ! alpha delta of one step's innovation: small = heavy tails
        real(dp) :: loglik                          ! NIG profile log likelihood at c
        real(dp) :: loglik_gauss                    ! Gaussian profile at the same c
        integer :: n, status
    end type nig_fit_result

    public :: nig_valid, nig_psi, nig_cumulant, nig_future, nig_call, nig_put, nig_fit, nig_innovation_loglik, &
        nig_log_density, nig_nelder_mead
contains
    pure logical function nig_valid(p)
        type(nig_vix), intent(in) :: p

        nig_valid = p%kappa >= 0 .and. p%sigma > 0 .and. p%alpha > 0 .and. abs(p%beta) < p%alpha .and. &
            ieee_is_finite(p%mu) .and. ieee_is_finite(p%c)
    end function nig_valid

    pure subroutine driver(p, gam, delta, m)
        type(nig_vix), intent(in) :: p
        real(dp), intent(out) :: gam, delta, m

        gam = sqrt(p%alpha**2 - p%beta**2)
        delta = p%sigma**2*gam**3/p%alpha**2
        m = -delta*p%beta/gam
    end subroutine driver

    ! Cumulant of L_1 at complex u.
    pure complex(dp) function nig_psi(p, u) result(v)
        type(nig_vix), intent(in) :: p
        complex(dp), intent(in) :: u
        real(dp) :: gam, delta, m

        call driver(p, gam, delta, m)
        v = m*u + delta*(gam - sqrt(p%alpha**2 - (p%beta + u)**2))
    end function nig_psi

    ! K(u) = int_0^tau psi(u e^{-kappa s}) ds.
    pure complex(dp) function nig_cumulant(p, tau, u) result(k)
        type(nig_vix), intent(in) :: p
        real(dp), intent(in) :: tau
        complex(dp), intent(in) :: u
        real(dp) :: x(nnode), w(nnode), h, s
        integer :: i, j

        k = 0
        if (tau <= 0) return
        call gauss_legendre(x, w)
        h = tau/npanel
        do i = 1, npanel
            do j = 1, nnode
                s = h*(i - 1) + 0.5_dp*h*(x(j) + 1)
                k = k + 0.5_dp*h*w(j)*nig_psi(p, u*exp(-p%kappa*s))
            end do
        end do
    end function nig_cumulant

    pure real(dp) function mean_log(p, vix0, tau) result(m)
        type(nig_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau

        m = p%mu + (log(vix0 - p%c) - p%mu)*exp(-p%kappa*tau)
    end function mean_log

    ! NaN unless alpha - beta > 1 (E[VIX] finite) and vix0 > c.
    pure elemental real(dp) function nig_future(p, vix0, tau) result(f)
        type(nig_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau

        f = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. nig_valid(p) .or. .not. (vix0 > p%c) .or. .not. (tau >= 0)) return
        if (.not. (p%alpha - p%beta > 1)) return
        f = p%c + exp(mean_log(p, vix0, tau) + real(nig_cumulant(p, tau, (1.0_dp, 0.0_dp))))
    end function nig_future

    ! Undiscounted put and call on VIX_tau, struck at k.
    pure elemental real(dp) function nig_put(p, vix0, tau, k) result(v)
        type(nig_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau, k
        complex(dp) :: cf(0:ncos-1)
        real(dp) :: c2, c4, a, b, gam, delta, m, f
        integer :: j

        v = ieee_value(0.0_dp, ieee_quiet_nan)
        f = nig_future(p, vix0, tau)
        if (.not. ieee_is_finite(f)) return
        if (k <= p%c) then
            v = 0
            return
        end if
        call driver(p, gam, delta, m)
        c2 = p%sigma**2*phi(2*p%kappa, tau)
        c4 = 3*delta*p%alpha**2*(p%alpha**2 + 4*p%beta**2)/gam**7*phi(4*p%kappa, tau)
        if (c2 < 1.0e-14_dp) then
            v = max(k - f, 0.0_dp)
            return
        end if
        a = -12*sqrt(c2 + sqrt(c4))
        b = -a
        do j = 0, ncos - 1
            cf(j) = exp(nig_cumulant(p, tau, cmplx(0.0_dp, j*pi/(b - a), dp)))
        end do
        v = (k - p%c)*cos_put(cf, a, b, mean_log(p, vix0, tau) - log(k - p%c))
    end function nig_put

    pure elemental real(dp) function nig_call(p, vix0, tau, k) result(v)
        type(nig_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau, k

        v = nig_put(p, vix0, tau, k) + nig_future(p, vix0, tau) - k
    end function nig_call

    ! (1 - e^{-r tau})/r, tau at r = 0.
    pure real(dp) function phi(r, tau)
        real(dp), intent(in) :: r, tau

        if (r*tau > 1.0e-8_dp) then
            phi = (1 - exp(-r*tau))/r
        else
            phi = tau
        end if
    end function phi

    ! E[(1 - e^{y + d})^+] by COS on [a, b]; cf(j) the characteristic function
    ! of y at u_j = j pi/(b - a).
    pure real(dp) function cos_put(cf, a, b, d) result(total)
        complex(dp), intent(in) :: cf(0:)
        real(dp), intent(in) :: a, b, d
        real(dp) :: m, u, chi, psi, vk, w
        integer :: j

        total = 0
        m = min(b, -d)
        if (m <= a) return
        do j = 0, size(cf) - 1
            u = j*pi/(b - a)
            chi = (cos(u*(m - a))*exp(m) - exp(a) + u*sin(u*(m - a))*exp(m))/(1 + u*u)
            if (j == 0) then
                psi = m - a
            else
                psi = sin(u*(m - a))/u
            end if
            vk = 2/(b - a)*(psi - exp(d)*chi)
            w = merge(0.5_dp, 1.0_dp, j == 0)
            total = total + w*real(cf(j)*exp(cmplx(0.0_dp, -u*a, dp)))*vk
        end do
    end function cos_put

    ! Gauss-Legendre nodes and weights on [-1, 1].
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
                z = z - p1/dp1
                if (abs(p1/dp1) < 1.0e-15_dp) exit
            end do
            p0 = 1
            p1 = z
            do j = 2, n
                p2 = ((2*j - 1)*z*p1 - (j - 1)*p0)/j
                p0 = p1
                p1 = p2
            end do
            dp1 = n*(z*p1 - p0)/(z*z - 1)
            x(i) = z
            w(i) = 2/((1 - z*z)*dp1*dp1)
        end do
    end subroutine gauss_legendre

    ! ln K1(x), x > 0 (polynomial approximations, relative error about 1e-7).
    pure elemental real(dp) function log_bessel_k1(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: y, t, i1

        if (x <= 2) then
            t = (x/3.75_dp)**2
            i1 = x*(0.5_dp + t*(0.87890594_dp + t*(0.51498869_dp + t*(0.15084934_dp + t*(0.2658733e-1_dp + &
                t*(0.301532e-2_dp + t*0.32411e-3_dp))))))
            y = x*x/4
            v = log(log(x/2)*i1 + (1/x)*(1 + y*(0.15443144_dp + y*(-0.67278579_dp + y*(-0.18156897_dp + &
                y*(-0.1919402e-1_dp + y*(-0.110404e-2_dp + y*(-0.4686e-4_dp))))))))
        else
            y = 2/x
            v = -x - 0.5_dp*log(x) + log(1.25331414_dp + y*(0.23498619_dp + y*(-0.3655620e-1_dp + &
                y*(0.1504268e-1_dp + y*(-0.780353e-2_dp + y*(0.325614e-2_dp + y*(-0.68245e-3_dp)))))))
        end if
    end function log_bessel_k1

    ! ln of the NIG(alpha, beta, delta, loc) density at x.
    pure elemental real(dp) function nig_log_density(x, alpha, beta, delta, loc) result(v)
        real(dp), intent(in) :: x, alpha, beta, delta, loc
        real(dp) :: q

        q = sqrt(delta*delta + (x - loc)**2)
        v = log(alpha*delta/pi) + log_bessel_k1(alpha*q) - log(q) + delta*sqrt(alpha**2 - beta**2) + beta*(x - loc)
    end function nig_log_density

    ! Maximum-likelihood NIG fit to innovations e (any scale); on return
    ! alpha, beta, delta and loc in the units of e, and the log likelihood.
    ! theta (on entry, if start) warm-starts the search in standardized units.
    subroutine nig_innovation_loglik(e, alpha, beta, delta, loc, ll, theta)
        real(dp), intent(in) :: e(:)
        real(dp), intent(out) :: alpha, beta, delta, loc, ll
        real(dp), intent(inout), optional :: theta(4)
        real(dp) :: s, z(size(e)), th(4)

        s = sqrt(sum((e - sum(e)/size(e))**2)/size(e))
        z = e/s
        th = [log(1.5_dp), 0.0_dp, log(1.5_dp), 0.0_dp]
        if (present(theta)) then
            if (all(ieee_is_finite(theta))) th = theta
        end if
        call nig_nelder_mead(objective, th, 0.3_dp, 3000)
        ll = -objective(th) - size(e)*log(s)
        alpha = exp(th(1))/s
        beta = alpha*tanh(th(2))
        delta = exp(th(3))*s
        loc = th(4)*s
        if (present(theta)) theta = th
    contains
        real(dp) function objective(t)
            real(dp), intent(in) :: t(:)
            real(dp) :: a, b, d

            a = exp(t(1))
            b = a*tanh(t(2))
            d = exp(t(3))
            if (.not. (a < 1.0e4_dp .and. d < 1.0e4_dp .and. d > 1.0e-6_dp)) then
                objective = huge(1.0_dp)
                return
            end if
            objective = -sum(nig_log_density(z, a, b, d, t(4)))
            if (.not. ieee_is_finite(objective)) objective = huge(1.0_dp)
        end function objective

    end subroutine nig_innovation_loglik

    ! Nelder-Mead minimization of f from x (step: initial simplex size); stops
    ! when the simplex spans less than 1e-5 in f and 1e-4 in x.
    subroutine nig_nelder_mead(f, x, step, maxit)
        interface
            real(dp) function f(t)
                import :: dp
                real(dp), intent(in) :: t(:)
            end function f
        end interface
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: step
        integer, intent(in) :: maxit
        real(dp) :: sx(size(x), size(x)+1), fv(size(x)+1), xc(size(x)), xr(size(x)), xe(size(x)), xk(size(x))
        real(dp) :: fr, fe, fk
        integer :: i, it, o(size(x)+1), d

        d = size(x)
        sx(:, 1) = x
        do i = 1, d
            sx(:, i+1) = x
            sx(i, i+1) = x(i) + step
        end do
        do i = 1, d + 1
            fv(i) = f(sx(:, i))
        end do
        do it = 1, maxit
            o = order(fv)
            sx = sx(:, o)
            fv = fv(o)
            if (abs(fv(d+1) - fv(1)) < 1.0e-5_dp .and. maxval(abs(sx(:, d+1) - sx(:, 1))) < 1.0e-4_dp) exit
            xc = sum(sx(:, 1:d), dim=2)/d
            xr = xc + (xc - sx(:, d+1))
            fr = f(xr)
            if (fr < fv(1)) then
                xe = xc + 2*(xc - sx(:, d+1))
                fe = f(xe)
                if (fe < fr) then
                    sx(:, d+1) = xe
                    fv(d+1) = fe
                else
                    sx(:, d+1) = xr
                    fv(d+1) = fr
                end if
            else if (fr < fv(d)) then
                sx(:, d+1) = xr
                fv(d+1) = fr
            else
                if (fr < fv(d+1)) then
                    xk = xc + 0.5_dp*(xr - xc)
                else
                    xk = xc + 0.5_dp*(sx(:, d+1) - xc)
                end if
                fk = f(xk)
                if (fk < min(fr, fv(d+1))) then
                    sx(:, d+1) = xk
                    fv(d+1) = fk
                else
                    do i = 2, d + 1
                        sx(:, i) = sx(:, 1) + 0.5_dp*(sx(:, i) - sx(:, 1))
                        fv(i) = f(sx(:, i))
                    end do
                end if
            end if
        end do
        o = order(fv)
        x = sx(:, o(1))
    contains
        function order(v) result(o)
            real(dp), intent(in) :: v(:)
            integer :: o(size(v)), i, j, t

            o = [(i, i = 1, size(v))]
            do i = 2, size(v)
                t = o(i)
                j = i - 1
                do while (j >= 1)
                    if (v(o(j)) <= v(t)) exit
                    o(j+1) = o(j)
                    j = j - 1
                end do
                o(j+1) = t
            end do
        end function order
    end subroutine nig_nelder_mead

    ! Fit to a positive series at spacing dt (years); the grid of c runs from
    ! c_min (default 0) to the smallest level less 0.1.
    function nig_fit(vix, dt, c_min) result(out)
        real(dp), intent(in) :: vix(:), dt
        real(dp), intent(in), optional :: c_min
        type(nig_fit_result) :: out
        real(dp), allocatable :: grid(:), ll(:), th(:, :)
        logical, allocatable :: done(:)
        real(dp) :: c0, c1, nan, theta(4), a, b, al, be, de, lo, h, gam, kap
        integer :: ng, i, best

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = nig_fit_result(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, size(vix) - 1, qf_invalid)
        if (size(vix) < 30 .or. .not. (dt > 0) .or. .not. all(vix > 0)) return
        c0 = 0
        if (present(c_min)) c0 = c_min
        c1 = minval(vix) - 0.1_dp
        if (.not. (c1 > c0)) return
        ! Coarse grid (steps of 0.5), then steps of 0.1 around its best point,
        ! walking outward until the profile is 1.92 below its maximum.
        ng = floor((c1 - c0)/0.1_dp + 1.0e-9_dp) + 1
        allocate(grid(ng), ll(ng), th(4, ng), done(ng))
        grid = [(c0 + 0.1_dp*(i - 1), i = 1, ng)]
        done = .false.
        theta = nan
        do i = 1, ng, 5
            call evaluate(i)
        end do
        best = maxloc(ll, dim=1, mask=done)
        do i = max(1, best - 4), min(ng, best + 4)
            call evaluate(i)
        end do
        best = maxloc(ll, dim=1, mask=done)
        i = best
        do while (i > 1)
            i = i - 1
            call evaluate(i)
            if (ll(i) < ll(best) - 1.920729_dp) exit
        end do
        i = best
        do while (i < ng)
            i = i + 1
            call evaluate(i)
            if (ll(i) < ll(best) - 1.920729_dp) exit
        end do
        best = maxloc(ll, dim=1, mask=done)
        out%c = grid(best)
        out%c_lo = grid(best)
        do i = best, 1, -1
            if (.not. done(i)) exit
            if (ll(i) < ll(best) - 1.920729_dp) exit
            out%c_lo = grid(i)
        end do
        out%c_hi = grid(best)
        do i = best, ng
            if (.not. done(i)) exit
            if (ll(i) < ll(best) - 1.920729_dp) exit
            out%c_hi = grid(i)
        end do
        theta = th(:, best)
        call profile(out%c, out%loglik, a, b, al, be, de, lo, theta)
        out%loglik_gauss = displaced_profile_loglik(vix, out%c)
        if (.not. (b > 0 .and. b < 1)) return
        kap = -log(b)/dt
        h = (1 - b*b)/(2*kap)
        out%kappa = kap
        out%mu = a/(1 - b)
        out%alpha = al
        out%beta = be
        gam = sqrt(al*al - be*be)
        out%sigma = sqrt(de/h*al*al/gam**3)
        out%step_alpha_delta = al*de
        out%status = qf_ok
    contains
        ! The profile at grid point j, warm-started from the nearest point done.
        subroutine evaluate(j)
            integer, intent(in) :: j
            integer :: k, near

            if (done(j)) return
            near = 0
            do k = 1, ng
                if (.not. done(k)) cycle
                if (near == 0) then
                    near = k
                else if (abs(k - j) < abs(near - j)) then
                    near = k
                end if
            end do
            if (near > 0) theta = th(:, near)
            call profile(grid(j), ll(j), a, b, al, be, de, lo, theta)
            th(:, j) = theta
            done(j) = .true.
        end subroutine evaluate

        subroutine profile(c, l, a, b, al, be, de, lo, theta)
            real(dp), intent(in) :: c
            real(dp), intent(out) :: l, a, b, al, be, de, lo
            real(dp), intent(inout) :: theta(4)
            real(dp) :: x(size(vix)), mx, my, sxx, sxy, lle
            integer :: n

            n = size(vix) - 1
            x = log(vix - c)
            mx = sum(x(:n))/n
            my = sum(x(2:))/n
            sxx = sum((x(:n) - mx)**2)
            sxy = sum((x(:n) - mx)*(x(2:) - my))
            b = sxy/sxx
            a = my - b*mx
            call nig_innovation_loglik(x(2:) - a - b*x(:n), al, be, de, lo, lle, theta)
            l = lle - sum(x(2:))
        end subroutine profile
    end function nig_fit
end module qf_vix_nig

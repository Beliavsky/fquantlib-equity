! Rough instantaneous squared VIX (RISVIX; Yang, Su and Horvath, arXiv
! 2611.07120), step 1: the VIX term structure. With kernel
! K(t) = t^(alpha-1)/Gamma(alpha), 1/2 < alpha <= 1 (H = alpha - 1/2),
!   V_t = V_0 + int K(t-s) [kappa (theta_s - V_s) ds + sigma_V sqrt(V_s) dB_1 + dJ],
!   d theta = sigma_theta sqrt(theta) dB_2,
! the squared VIX over horizon tau at the valuation date is
!   VIX^2(tau) = w(tau) V_0 + (1 - w(tau)) theta_0,   w(tau) = E_{alpha,2}(-kappa tau^alpha),
! so it depends on (alpha, kappa) and the date's states (V_0, theta_0) only.
! alpha = 1 is the Markovian ISVIX model of Luo, Zhang and Zhang (2019),
! w = (1 - e^{-kappa tau})/(kappa tau).
!
! risvix_term_fit fits common (alpha, kappa) and nonnegative per-date states
! to a panel of VIX indices (in index points) by least squares on VIX levels:
! for given (alpha, kappa) the states are fitted date by date (a nonnegative
! least-squares start on VIX^2, then projected Gauss-Newton on levels), and
! the profiled sum of squares is minimized over (alpha, log kappa) by a grid
! and Nelder-Mead. fix_alpha = 1 gives the Markovian benchmark.
!
! Mittag-Leffler E_{alpha,beta}(-x), x >= 0, 0 < alpha <= 1: power series for
! x <= 1, otherwise the Laplace inversion E = (1/2 pi i) int e^s s^(alpha-beta)/(s^alpha + x) ds
! on Weideman's optimized Talbot contour (40 nodes). For alpha < 1 the
! integrand has no poles on the principal sheet; for alpha = 1 its pole at
! -x is enclosed.
!
! Step 2, VIX futures and options (sigma_V, sigma_theta and exponential up-
! jumps in V with intensity lambda and mean mu; decimal variance units). With
! tau0 = 30/365, the squared VIX at expiry T is (the paper's eq. 11)
!   X = w V0 + (1 - w) theta_T + int_0^T a(T-s) [kappa (theta_s - V0) ds + sigma_V sqrt(V_s) dB1 + dJ],
!   a(s) = [E_{alpha,1}(-kappa s^alpha) - E_{alpha,1}(-kappa (s+tau0)^alpha)]/(kappa tau0),
! and E[e^{uX}] = exp(phi + chi1 V0 + psi2 theta0) with (eq. 15)
!   psi1(s) = u a(s) + sigma_V^2/(2 kappa) int_0^s R(s-v) psi1(v)^2 dv,  R(x) = kappa x^(alpha-1) E_{alpha,alpha}(-kappa x^alpha),
!   psi2' = kappa psi1 + sigma_theta^2/2 psi2^2,        psi2(0) = u (1 - w),
!   chi1  = u w + int (-kappa psi1 + sigma_V^2/2 psi1^2),
!   phi   = lambda int (1/(1 - mu psi1) - 1 - mu psi1).
! psi1 by product trapezoid integration on the graded grid s_i = T (i/n)^3
! (for large |u| psi1 has a fast transient at s = 0 and then behaves like
! 1/s): with
! F0(x) = int_0^x R = 1 - E_{alpha,1}(-kappa x^alpha) and
! F1(x) = int_0^x y R(y) dy = x (E_{alpha,2} - E_{alpha,1})(-kappa x^alpha), the
! weights of the piecewise-linear psi1^2 against the singular R are exact, and
! the implicit node is a quadratic solved in closed form; psi2 by the
! implicit trapezoid rule (also a quadratic), chi1 and phi by the trapezoid
! rule. Prices: a COS expansion of the density of X on [lo, hi] (mean +- 10
! standard deviations from the closed-form first two cumulants, plus a jump
! tail), from the transform on the imaginary axis only (terms past the first
! with |f| < 1e-12 dropped), integrated against the payoffs by Gauss-Legendre (the paper inverts a Laplace transform with
! the complex erfc instead).
module qf_risvix
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter, public :: risvix_alpha_min = 0.5_dp, risvix_kappa_min = 1.0e-3_dp, &
        risvix_kappa_max = 1.0e3_dp

    type, public :: risvix_term_fit_result
        real(dp) :: alpha = 0, kappa = 0
        real(dp) :: sse = 0                  ! VIX points squared, all dates and horizons
        real(dp) :: mse(3) = 0               ! level, slope, curvature (divided differences, tau in years)
        real(dp), allocatable :: v(:), theta(:)   ! per-date states, decimal variance units
        real(dp), allocatable :: fitted(:,:)      ! model VIX, index points
        integer :: status = qf_invalid, evaluations = 0
    end type risvix_term_fit_result

    real(dp), parameter, public :: risvix_tau0 = 30.0_dp/365
    integer, parameter, public :: risvix_default_terms = 256, risvix_default_steps = 365
    real(dp), parameter :: grade = 3       ! transform grid s_i = T (i/n)^grade

    type, public :: risvix_parameters
        real(dp) :: alpha = 1, kappa = 1
        real(dp) :: sigma_v = 0, sigma_theta = 0, lambda = 0, mu = 0.01_dp
    end type risvix_parameters

    type, public :: risvix_vix_result
        real(dp) :: price, future
        integer :: status
    end type risvix_vix_result

    type, public :: risvix_option_slice
        real(dp) :: maturity, rate
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)    ! VIX index points
    end type risvix_option_slice

    type, public :: risvix_option_fit_result
        type(risvix_parameters) :: model
        real(dp) :: rmse = 0                ! price points
        integer :: status = qf_invalid, evaluations = 0
    end type risvix_option_fit_result

    public :: risvix_ml, risvix_weight, risvix_vix, risvix_state_fit, risvix_term_fit, risvix_curve_mse
    public :: risvix_valid, risvix_transform, risvix_cumulants, risvix_vix_option_strip, risvix_vix_future, &
        risvix_option_fit
contains
    ! E_{alpha,beta}(-x).
    pure elemental real(dp) function risvix_ml(alpha, beta, x) result(e)
        real(dp), intent(in) :: alpha, beta, x
        integer, parameter :: m = 40
        real(dp), parameter :: a = 0.5017_dp, b = 0.6407_dp, c = 0.6122_dp, d = 0.2645_dp
        complex(dp) :: s, ds, acc
        real(dp) :: th, t
        integer :: k, n

        e = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. (alpha > 0 .and. alpha <= 1 .and. beta > 0 .and. x >= 0)) return
        if (.not. ieee_is_finite(x)) return
        if (x <= 1) then
            e = 0
            do n = 0, 400
                t = (-x)**n/gamma(alpha*n + beta)
                e = e + t
                if (n > 2 .and. abs(t) < 1.0e-18_dp*abs(e)) exit
            end do
            return
        end if
        acc = 0
        do k = 0, m - 1
            th = -pi + (k + 0.5_dp)*2*pi/m
            s = m*cmplx(a*th/tan(b*th) - c, d*th, dp)
            ds = m*cmplx(a/tan(b*th) - a*b*th/sin(b*th)**2, d, dp)
            acc = acc + exp(s)*s**(alpha - beta)/(s**alpha + x)*ds
        end do
        e = real(acc/cmplx(0.0_dp, real(m, dp), dp), dp)
    end function risvix_ml

    ! w(tau) = E_{alpha,2}(-kappa tau^alpha), the weight of V_0 in VIX^2(tau).
    pure elemental real(dp) function risvix_weight(alpha, kappa, tau) result(w)
        real(dp), intent(in) :: alpha, kappa, tau
        real(dp) :: x

        x = kappa*tau**alpha
        if (alpha == 1 .and. x > 1) then
            w = (1 - exp(-x))/x
        else
            w = risvix_ml(alpha, 2.0_dp, x)
        end if
    end function risvix_weight

    ! VIX (index points) over horizon tau (years) at states v0, theta0 (decimal variance).
    pure elemental real(dp) function risvix_vix(alpha, kappa, v0, theta0, tau) result(vix)
        real(dp), intent(in) :: alpha, kappa, v0, theta0, tau
        real(dp) :: w

        w = risvix_weight(alpha, kappa, tau)
        vix = 100*sqrt(max(w*v0 + (1 - w)*theta0, 0.0_dp))
    end function risvix_vix

    ! Nonnegative (v, theta) minimizing sum (y_j - 100 sqrt(w_j v + (1 - w_j) theta))^2,
    ! y in index points (non-finite y_j skipped); sse in points squared.
    pure subroutine risvix_state_fit(w, y, v, theta, sse)
        real(dp), intent(in) :: w(:), y(:)
        real(dp), intent(out) :: v, theta, sse
        real(dp) :: q(size(y)), u(size(y)), sw, su, swu, sq1, sq2, det, x(2), xn(2), r(size(y)), m(size(y))
        real(dp) :: jt(2, size(y)), g(2), h(2,2), h0(2,2), step(2), snew, lam
        logical :: ok(size(y))
        integer :: it, k

        ok = ieee_is_finite(y) .and. y > 0
        if (.not. any(ok)) then
            v = ieee_value(0.0_dp, ieee_quiet_nan)
            theta = v
            sse = 0
            return
        end if
        q = merge((y/100)**2, 0.0_dp, ok)
        u = merge(1 - w, 0.0_dp, ok)
        ! Linear least squares on VIX^2: q = w v + u theta.
        sw = sum(merge(w*w, 0.0_dp, ok))
        su = sum(u*u)
        swu = sum(merge(w, 0.0_dp, ok)*u)
        sq1 = sum(merge(w, 0.0_dp, ok)*q)
        sq2 = sum(u*q)
        det = sw*su - swu*swu
        x = -1
        if (det > 1.0e-14_dp*max(sw*su, tiny(1.0_dp))) x = [(su*sq1 - swu*sq2)/det, (sw*sq2 - swu*sq1)/det]
        if (any(x < 0)) then
            ! Best of the two faces.
            x = [max(sq1/max(sw, tiny(1.0_dp)), 0.0_dp), 0.0_dp]
            xn = [0.0_dp, max(sq2/max(su, tiny(1.0_dp)), 0.0_dp)]
            if (level_sse(xn) < level_sse(x)) x = xn
        end if
        x = max(x, 1.0e-10_dp)
        sse = level_sse(x)
        lam = 1.0e-6_dp
        do it = 1, 60
            m = sqrt(max(w*x(1) + (1 - w)*x(2), 1.0e-20_dp))
            r = merge(100*m - y, 0.0_dp, ok)
            jt(1,:) = merge(50*w/m, 0.0_dp, ok)
            jt(2,:) = merge(50*(1 - w)/m, 0.0_dp, ok)
            g = matmul(jt, r)
            h0 = matmul(jt, transpose(jt))
            ! Hold a variable at zero when the gradient pushes it below.
            do k = 1, 2
                if (x(k) <= 1.0e-12_dp .and. g(k) > 0) then
                    h0(k,:) = 0
                    h0(:,k) = 0
                    h0(k,k) = 1
                    g(k) = 0
                end if
            end do
            do
                h = h0
                h(1,1) = h(1,1)*(1 + lam)
                h(2,2) = h(2,2)*(1 + lam)
                det = h(1,1)*h(2,2) - h(1,2)*h(2,1)
                if (abs(det) < tiny(1.0_dp)) exit
                step = -[h(2,2)*g(1) - h(1,2)*g(2), h(1,1)*g(2) - h(2,1)*g(1)]/det
                xn = max(x + step, 0.0_dp)
                snew = level_sse(xn)
                if (snew <= sse) exit
                lam = lam*10
                if (lam > 1.0e8_dp) exit
            end do
            if (.not. (snew <= sse)) exit
            lam = max(lam/10, 1.0e-9_dp)
            if (sse - snew <= 1.0e-15_dp*(1 + sse) .and. maxval(abs(xn - x)) <= 1.0e-13_dp) then
                x = xn
                sse = snew
                exit
            end if
            x = xn
            sse = snew
        end do
        v = x(1)
        theta = x(2)
    contains
        pure real(dp) function level_sse(p)
            real(dp), intent(in) :: p(2)

            level_sse = sum(merge((100*sqrt(max(w*p(1) + (1 - w)*p(2), 0.0_dp)) - y)**2, 0.0_dp, ok))
        end function level_sse
    end subroutine risvix_state_fit

    ! Mean squared errors of levels, slopes and curvatures (divided
    ! differences in tau, as in the paper) over rows where all horizons are finite.
    pure function risvix_curve_mse(tau, obs, fit) result(mse)
        real(dp), intent(in) :: tau(:), obs(:,:), fit(:,:)
        real(dp) :: mse(3), so(size(tau)), sf(size(tau)), co, cf
        integer :: i, j, nh, cnt(3)

        nh = size(tau)
        mse = 0
        cnt = 0
        do i = 1, size(obs, 1)
            if (.not. all(ieee_is_finite(obs(i,:)))) cycle
            mse(1) = mse(1) + sum((obs(i,:) - fit(i,:))**2)
            cnt(1) = cnt(1) + nh
            do j = 1, nh - 1
                so(j) = (obs(i,j+1) - obs(i,j))/(tau(j+1) - tau(j))
                sf(j) = (fit(i,j+1) - fit(i,j))/(tau(j+1) - tau(j))
                mse(2) = mse(2) + (so(j) - sf(j))**2
                cnt(2) = cnt(2) + 1
            end do
            do j = 1, nh - 2
                co = 2*(so(j+1) - so(j))/(tau(j+2) - tau(j))
                cf = 2*(sf(j+1) - sf(j))/(tau(j+2) - tau(j))
                mse(3) = mse(3) + (co - cf)**2
                cnt(3) = cnt(3) + 1
            end do
        end do
        mse = mse/max(cnt, 1)
    end function risvix_curve_mse

    ! vix(date, horizon) in index points (NaN: missing), tau in years
    ! (increasing). fix_alpha holds alpha (1: Markovian benchmark).
    function risvix_term_fit(vix, tau, fix_alpha) result(out)
        real(dp), intent(in) :: vix(:,:), tau(:)
        real(dp), intent(in), optional :: fix_alpha
        type(risvix_term_fit_result) :: out
        real(dp), parameter :: lk_lo = log(risvix_kappa_min), lk_hi = log(risvix_kappa_max)
        real(dp) :: best, f, p(2), simplex(2,3), fs(3), pc(2), pr(2), pe(2), fr, fe, fc
        integer :: nd, nh, ia, ik, na, nk, it, i, j, order(3), nv
        logical :: free_alpha

        nd = size(vix, 1)
        nh = size(tau)
        if (size(vix, 2) /= nh .or. nd < 1 .or. nh < 2) return
        if (any(tau <= 0) .or. any(tau(2:) <= tau(:nh-1))) return
        free_alpha = .true.
        if (present(fix_alpha)) then
            if (.not. (fix_alpha > risvix_alpha_min .and. fix_alpha <= 1)) return
            free_alpha = .false.
        end if
        allocate(out%v(nd), out%theta(nd), out%fitted(nd, nh))
        out%evaluations = 0
        ! Grid.
        na = merge(26, 1, free_alpha)
        nk = 61
        best = huge(1.0_dp)
        do ia = 1, na
            do ik = 1, nk
                if (free_alpha) then
                    p(1) = risvix_alpha_min + 0.02_dp*ia
                else
                    p(1) = fix_alpha
                end if
                p(2) = lk_lo + (lk_hi - lk_lo)*(ik - 1)/real(nk - 1, dp)
                f = profile(p)
                if (f < best) then
                    best = f
                    pc = p
                end if
            end do
        end do
        ! Nelder-Mead on (alpha, log kappa), or on log kappa alone.
        nv = merge(3, 2, free_alpha)
        simplex(:,1) = pc
        simplex(:,2) = pc + [0.0_dp, 0.1_dp]
        simplex(:,3) = pc + [-0.01_dp, 0.0_dp]
        do i = 1, nv
            fs(i) = profile(simplex(:,i))
        end do
        do it = 1, 400
            order(1:nv) = sort_index(fs(1:nv))
            simplex(:,1:nv) = simplex(:,order(1:nv))
            fs(1:nv) = fs(order(1:nv))
            if (fs(nv) - fs(1) <= 1.0e-12_dp*(1 + abs(fs(1)))) exit
            pc = sum(simplex(:,1:nv-1), dim=2)/(nv - 1)
            pr = pc + (pc - simplex(:,nv))
            fr = profile(pr)
            if (fr < fs(1)) then
                pe = pc + 2*(pc - simplex(:,nv))
                fe = profile(pe)
                if (fe < fr) then
                    simplex(:,nv) = pe
                    fs(nv) = fe
                else
                    simplex(:,nv) = pr
                    fs(nv) = fr
                end if
            else if (fr < fs(nv-1)) then
                simplex(:,nv) = pr
                fs(nv) = fr
            else
                pe = pc + 0.5_dp*(simplex(:,nv) - pc)
                fc = profile(pe)
                if (fc < fs(nv)) then
                    simplex(:,nv) = pe
                    fs(nv) = fc
                else
                    do j = 2, nv
                        simplex(:,j) = simplex(:,1) + 0.5_dp*(simplex(:,j) - simplex(:,1))
                        fs(j) = profile(simplex(:,j))
                    end do
                end if
            end if
        end do
        i = minloc(fs(1:nv), dim=1)
        p = clamp(simplex(:,i))
        out%sse = profile(p)
        out%alpha = p(1)
        out%kappa = exp(p(2))
        do i = 1, nd
            out%fitted(i,:) = risvix_vix(out%alpha, out%kappa, out%v(i), out%theta(i), tau)
        end do
        out%mse = risvix_curve_mse(tau, vix, out%fitted)
        out%status = qf_ok
        if (.not. ieee_is_finite(out%sse)) out%status = qf_invalid
    contains
        pure function clamp(q) result(c)
            real(dp), intent(in) :: q(2)
            real(dp) :: c(2)

            c = [min(max(q(1), risvix_alpha_min + 1.0e-6_dp), 1.0_dp), min(max(q(2), lk_lo), lk_hi)]
            if (.not. free_alpha) c(1) = fix_alpha
        end function clamp

        ! Profiled sum of squares; leaves the states in out%v, out%theta.
        real(dp) function profile(q) result(s)
            real(dp), intent(in) :: q(2)
            real(dp) :: c(2), w(nh), e
            integer :: r

            c = clamp(q)
            w = risvix_weight(c(1), exp(c(2)), tau)
            s = 0
            do r = 1, nd
                call risvix_state_fit(w, vix(r,:), out%v(r), out%theta(r), e)
                s = s + e
            end do
            ! Penalize leaving the box, so Nelder-Mead stays inside.
            s = s*(1 + sum((q - c)**2))
            out%evaluations = out%evaluations + 1
        end function profile

        pure function sort_index(a) result(idx)
            real(dp), intent(in) :: a(:)
            integer :: idx(size(a)), k, l, t

            idx = [(k, k = 1, size(a))]
            do k = 2, size(a)
                l = k
                do while (l > 1)
                    if (a(idx(l-1)) <= a(idx(l))) exit
                    t = idx(l)
                    idx(l) = idx(l-1)
                    idx(l-1) = t
                    l = l - 1
                end do
            end do
        end function sort_index
    end function risvix_term_fit

    pure elemental logical function risvix_valid(m)
        type(risvix_parameters), intent(in) :: m

        risvix_valid = all(ieee_is_finite([m%alpha, m%kappa, m%sigma_v, m%sigma_theta, m%lambda, m%mu]))
        if (risvix_valid) risvix_valid = m%alpha > risvix_alpha_min .and. m%alpha <= 1 .and. m%kappa > 0 .and. &
            m%sigma_v >= 0 .and. m%sigma_theta >= 0 .and. m%lambda >= 0 .and. m%mu > 0
    end function risvix_valid

    ! Kernel quantities on the graded grid s(0:n): a(s_i), int_0^{s_i} a, and
    ! the product-integration weights wm(j, k) of psi1(s_k)^2 in the integral
    ! at node j (psi1^2 piecewise linear, R integrated exactly through F0, F1).
    pure subroutine kernel(m, sg, n, a, aint, wm)
        type(risvix_parameters), intent(in) :: m
        integer, intent(in) :: n
        real(dp), intent(in) :: sg(0:n)
        real(dp), intent(out) :: a(0:n), aint(0:n), wm(0:n, 0:n)
        real(dp) :: e1(0:n), e2(0:n), zt(0:n), f0(0:n), f1(0:n), x(0:n), z(0:n), hk
        integer :: j, k

        z = m%kappa*sg**m%alpha
        zt = m%kappa*(sg + risvix_tau0)**m%alpha
        e1 = risvix_ml(m%alpha, 1.0_dp, z)
        e2 = risvix_ml(m%alpha, 2.0_dp, z)
        a = (e1 - risvix_ml(m%alpha, 1.0_dp, zt))/(m%kappa*risvix_tau0)
        aint = (sg*e2 - (sg + risvix_tau0)*risvix_ml(m%alpha, 2.0_dp, zt) + &
            risvix_tau0*risvix_weight(m%alpha, m%kappa, risvix_tau0))/(m%kappa*risvix_tau0)
        wm = 0
        do j = 1, n
            ! F0, F1 at x = s_j - s_k, k = 0..j.
            x(0:j) = sg(j) - sg(0:j)
            z(0:j) = m%kappa*x(0:j)**m%alpha
            e1(0:j) = risvix_ml(m%alpha, 1.0_dp, z(0:j))
            e2(0:j) = risvix_ml(m%alpha, 2.0_dp, z(0:j))
            f0(0:j) = 1 - e1(0:j)
            f1(0:j) = x(0:j)*(e2(0:j) - e1(0:j))
            do k = 1, j
                ! Interval [s_{k-1}, s_k], x from x(k) to x(k-1).
                hk = sg(k) - sg(k-1)
                wm(j, k-1) = wm(j, k-1) + (f1(k-1) - f1(k) - x(k)*(f0(k-1) - f0(k)))/hk
                wm(j, k) = wm(j, k) + (x(k-1)*(f0(k-1) - f0(k)) - (f1(k-1) - f1(k)))/hk
            end do
        end do
    end subroutine kernel

    ! f(u) = E[exp(u VIX^2_{T,tau0})], VIX^2 in decimal units, for complex u
    ! with Re u small enough (any u on the imaginary axis).
    pure subroutine risvix_transform(m, v0, theta0, maturity, u, f, steps_per_year)
        type(risvix_parameters), intent(in) :: m
        real(dp), intent(in) :: v0, theta0, maturity
        complex(dp), intent(in) :: u(:)
        complex(dp), intent(out) :: f(:)
        integer, intent(in), optional :: steps_per_year
        real(dp), allocatable :: a(:), aint(:), wm(:,:), sg(:)
        complex(dp), allocatable :: p1(:), g(:)
        complex(dp) :: q, cc, p2, chi, phi, gprev, gnew, jprev, jnew, rprev, rnew
        real(dp) :: h, w, c, b, o0, o1
        integer :: n, j, k, spy

        f = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. risvix_valid(m) .or. .not. (maturity >= 0) .or. .not. (v0 >= 0 .and. theta0 >= 0)) return
        w = risvix_weight(m%alpha, m%kappa, risvix_tau0)
        if (maturity == 0) then
            f = exp(u*(w*v0 + (1 - w)*theta0))
            return
        end if
        spy = risvix_default_steps
        if (present(steps_per_year)) spy = steps_per_year
        n = max(64, ceiling(maturity*spy))
        allocate(a(0:n), aint(0:n), wm(0:n, 0:n), sg(0:n), p1(0:n), g(0:n))
        sg = maturity*([(j, j = 0, n)]/real(n, dp))**grade
        call kernel(m, sg, n, a, aint, wm)
        c = m%sigma_v**2/(2*m%kappa)
        b = m%sigma_theta**2/2
        do k = 1, size(u)
            p1(0) = u(k)*a(0)
            g(0) = p1(0)**2
            do j = 1, n
                q = u(k)*a(j) + c*sum(wm(j, 0:j-1)*g(0:j-1))
                p1(j) = 2*q/(1 + sqrt(1 - 4*c*wm(j, j)*q))
                g(j) = p1(j)**2
            end do
            ! The linear part u a(s) of psi1 is integrated exactly; the rest
            ! (r = psi1 - u a and the nonlinear terms, which behave like
            ! c0 + c1 s^alpha near 0) by the trapezoid rule, with weights on
            ! the first panel exact for that form.
            p2 = u(k)*(1 - w)
            chi = u(k)*w
            phi = 0
            rprev = 0
            gprev = m%sigma_v**2/2*g(0)
            jprev = jump(p1(0))
            do j = 1, n
                h = sg(j) - sg(j-1)
                if (j == 1) then
                    o1 = h/(1 + m%alpha)
                    o0 = h - o1
                else
                    o0 = h/2
                    o1 = h/2
                end if
                rnew = p1(j) - u(k)*a(j)
                cc = p2 + m%kappa*(u(k)*(aint(j) - aint(j-1)) + o0*rprev + o1*rnew) + h/2*b*p2**2
                p2 = 2*cc/(1 + sqrt(1 - 2*h*b*cc))
                gnew = m%sigma_v**2/2*g(j)
                jnew = jump(p1(j))
                chi = chi - m%kappa*(u(k)*(aint(j) - aint(j-1)) + o0*rprev + o1*rnew) + o0*gprev + o1*gnew
                phi = phi + o0*jprev + o1*jnew
                rprev = rnew
                gprev = gnew
                jprev = jnew
            end do
            f(k) = exp(m%lambda*phi + chi*v0 + p2*theta0)
        end do
    contains
        pure complex(dp) function jump(z)
            complex(dp), intent(in) :: z

            jump = 1/(1 - m%mu*z) - 1 - m%mu*z
        end function jump
    end subroutine risvix_transform

    ! Mean and variance of VIX^2_{T,tau0} (decimal), in closed form up to one
    ! quadrature: the mean from E[V_s] = theta0 + (V0 - theta0) E_{alpha,1}(-kappa s^alpha),
    ! the variance from the martingale parts of eq. 11,
    !   int_0^T a(x)^2 (sigma_V^2 E[V_{T-x}] + 2 lambda mu^2) dx + sigma_theta^2 theta0 int_0^T c(x)^2 dx,
    !   c(x) = 1 - w + kappa int_0^x a.
    pure function risvix_cumulants(m, v0, theta0, maturity) result(cum)
        type(risvix_parameters), intent(in) :: m
        real(dp), intent(in) :: v0, theta0, maturity
        real(dp) :: cum(2)
        real(dp), parameter :: gx(8) = [-0.9602898564975363_dp, -0.7966664774136267_dp, -0.5255324099163290_dp, &
            -0.1834346424956498_dp, 0.1834346424956498_dp, 0.5255324099163290_dp, 0.7966664774136267_dp, &
            0.9602898564975363_dp]
        real(dp), parameter :: gw(8) = [0.1012285362903763_dp, 0.2223810344533745_dp, 0.3137066458778873_dp, &
            0.3626837833783620_dp, 0.3626837833783620_dp, 0.3137066458778873_dp, 0.2223810344533745_dp, &
            0.1012285362903763_dp]
        integer, parameter :: panels = 40
        real(dp) :: t, q, w, y, x, dx, s
        integer :: half, i, k

        t = maturity
        w = risvix_weight(m%alpha, m%kappa, risvix_tau0)
        if (t <= 0) then
            cum = [w*v0 + (1 - w)*theta0, 0.0_dp]
            return
        end if
        cum(1) = theta0 + (v0 - theta0)*((t + risvix_tau0)*e2(t + risvix_tau0) - t*e2(t))/risvix_tau0
        ! Graded Gauss-Legendre at both ends (x^alpha behaviour at x = 0 and at x = T).
        q = 1/m%alpha
        s = 0
        do half = 1, 2
            do i = 1, panels
                do k = 1, 8
                    y = (i - 1 + (gx(k) + 1)/2)/panels
                    dx = (t/2)*q*y**(q - 1)*gw(k)/(2*panels)
                    if (half == 1) then
                        x = (t/2)*y**q
                    else
                        x = t - (t/2)*y**q
                    end if
                    s = s + dx*integrand(x)
                end do
            end do
        end do
        cum(2) = s
    contains
        pure real(dp) function e1(z)
            real(dp), intent(in) :: z

            e1 = risvix_ml(m%alpha, 1.0_dp, m%kappa*z**m%alpha)
        end function e1

        pure real(dp) function e2(z)
            real(dp), intent(in) :: z

            e2 = risvix_ml(m%alpha, 2.0_dp, m%kappa*z**m%alpha)
        end function e2

        pure real(dp) function integrand(z)
            real(dp), intent(in) :: z
            real(dp) :: ax, ix, ev

            ax = (e1(z) - e1(z + risvix_tau0))/(m%kappa*risvix_tau0)
            ix = (z*e2(z) - (z + risvix_tau0)*e2(z + risvix_tau0) + risvix_tau0*e2(risvix_tau0))/(m%kappa*risvix_tau0)
            ev = theta0 + (v0 - theta0)*e1(max(t - z, 0.0_dp))
            integrand = ax**2*(m%sigma_v**2*ev + 2*m%lambda*m%mu**2) + m%sigma_theta**2*theta0*(1 - w + m%kappa*ix)**2
        end function integrand
    end function risvix_cumulants

    ! VIX option present values (strikes and prices in index points) at expiry
    ! maturity; out%future is the model VIX future 100 E[sqrt(VIX^2_T)].
    pure subroutine risvix_vix_option_strip(side, m, v0, theta0, strike, maturity, rate, out, terms, steps_per_year)
        integer, intent(in) :: side(:)
        type(risvix_parameters), intent(in) :: m
        real(dp), intent(in) :: v0, theta0, strike(:), maturity, rate
        type(risvix_vix_result), intent(out) :: out(:)
        integer, intent(in), optional :: terms, steps_per_year
        real(dp), parameter :: gx(8) = [-0.9602898564975363_dp, -0.7966664774136267_dp, -0.5255324099163290_dp, &
            -0.1834346424956498_dp, 0.1834346424956498_dp, 0.5255324099163290_dp, 0.7966664774136267_dp, &
            0.9602898564975363_dp]
        real(dp), parameter :: gw(8) = [0.1012285362903763_dp, 0.2223810344533745_dp, 0.3137066458778873_dp, &
            0.3626837833783620_dp, 0.3626837833783620_dp, 0.3137066458778873_dp, 0.2223810344533745_dp, &
            0.1012285362903763_dp]
        real(dp), allocatable :: coef(:)
        complex(dp), allocatable :: u(:), f(:)
        real(dp) :: cum(2), lo, hi, len, df, fut, kd, e, x0, r
        integer :: nt, k, j

        out = risvix_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (.not. risvix_valid(m) .or. .not. (maturity >= 0) .or. .not. (v0 >= 0 .and. theta0 >= 0)) return
        nt = risvix_default_terms
        if (present(terms)) nt = terms
        if (nt < 16) return
        df = exp(-rate*maturity)
        cum = risvix_cumulants(m, v0, theta0, maturity)
        if (.not. (cum(2) > 1.0e-14_dp*max(cum(1), 1.0e-6_dp)**2)) then
            ! Deterministic VIX^2.
            fut = 100*sqrt(max(cum(1), 0.0_dp))
            do j = 1, size(strike)
                if (side(j) == qf_call .or. side(j) == qf_put) &
                    out(j) = risvix_vix_result(df*max(side(j)*(fut - strike(j)), 0.0_dp), fut, qf_ok)
            end do
            return
        end if
        lo = max(0.0_dp, cum(1) - 10*sqrt(cum(2)))
        hi = cum(1) + 10*sqrt(cum(2))
        if (m%lambda > 0) hi = hi + 30*m%mu*max(maxval(abs(kernel_a0())), 1.0_dp)
        len = hi - lo
        allocate(u(0:nt-1), f(0:nt-1), coef(0:nt-1))
        u = [(cmplx(0.0_dp, k*pi/len, dp), k = 0, nt - 1)]
        call risvix_transform(m, v0, theta0, maturity, u, f, steps_per_year)
        if (.not. all(ieee_is_finite(real(f)) .and. ieee_is_finite(aimag(f)))) return
        coef = 2/len*real(f*exp(-u*lo))
        coef(0) = coef(0)/2
        ! |f| <= 1 decays with frequency; past the first term where it is
        ! negligible (or where the transform's grid no longer resolves its
        ! fast transient, |f| > 1) the terms are dropped.
        do k = 8, nt - 1
            if (abs(f(k)) < 1.0e-12_dp .or. abs(f(k)) > 1 + 1.0e-9_dp) then
                coef(k:) = 0
                exit
            end if
        end do
        fut = 100*expect(lo, 0.0_dp)
        do j = 1, size(strike)
            if (side(j) /= qf_call .and. side(j) /= qf_put) cycle
            kd = strike(j)/100
            x0 = max(lo, kd*kd)
            e = 0
            if (x0 < hi) e = expect(x0, kd)
            r = df*100*max(e, 0.0_dp)                     ! call
            if (side(j) == qf_put) r = max(r - df*(fut - strike(j)), 0.0_dp)
            out(j) = risvix_vix_result(r, fut, qf_ok)
        end do
    contains
        pure function kernel_a0() result(a0)
            real(dp) :: a0(1)

            a0 = (1 - risvix_ml(m%alpha, 1.0_dp, m%kappa*risvix_tau0**m%alpha))/(m%kappa*risvix_tau0)
        end function kernel_a0

        ! int_{x0}^{hi} (sqrt(x) - kd) p(x) dx, p the COS density.
        pure real(dp) function expect(x0, kdd) result(v)
            real(dp), intent(in) :: x0, kdd
            integer :: panels, i, l, kk
            real(dp) :: width, x, dens, c1, s1, cr, sr, ck, sk, t

            panels = nt
            width = (hi - x0)/panels
            v = 0
            do i = 1, panels
                do l = 1, 8
                    x = x0 + width*(i - 1 + (gx(l) + 1)/2)
                    ! sum' coef_k cos(k t), t = pi (x - lo)/len, by rotation.
                    t = pi*(x - lo)/len
                    cr = cos(t)
                    sr = sin(t)
                    ck = 1
                    sk = 0
                    dens = 0
                    do kk = 0, nt - 1
                        dens = dens + coef(kk)*ck
                        c1 = ck*cr - sk*sr
                        s1 = sk*cr + ck*sr
                        ck = c1
                        sk = s1
                    end do
                    v = v + width/2*gw(l)*(sqrt(x) - kdd)*dens
                end do
            end do
        end function expect
    end subroutine risvix_vix_option_strip

    pure function risvix_vix_future(m, v0, theta0, maturity, terms, steps_per_year) result(out)
        type(risvix_parameters), intent(in) :: m
        real(dp), intent(in) :: v0, theta0, maturity
        integer, intent(in), optional :: terms, steps_per_year
        type(risvix_vix_result) :: out
        type(risvix_vix_result) :: o(1)

        call risvix_vix_option_strip([qf_call], m, v0, theta0, [0.0_dp], maturity, 0.0_dp, o, terms, steps_per_year)
        out = o(1)
        out%price = out%future
    end function risvix_vix_future

    ! Fit (sigma_V, sigma_theta, lambda, mu) to VIX option prices on one date,
    ! alpha and kappa from start (held), states (v0, theta0) given (say from
    ! risvix_term_fit). A parameter with lower = upper is held; the free ones
    ! move on a logistic scale inside their bounds, by Nelder-Mead on the RMSE
    ! of prices (points).
    function risvix_option_fit(slices, v0, theta0, start, lower, upper, terms, steps_per_year, max_evaluations) &
            result(out)
        type(risvix_option_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: v0, theta0
        type(risvix_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: terms, steps_per_year, max_evaluations
        type(risvix_option_fit_result) :: out
        real(dp) :: lo(4), hi(4), st(4), y0(4)
        real(dp), allocatable :: simplex(:,:), fs(:), pc(:), pr(:), pe(:)
        logical :: free(4)
        integer :: nf, nv, it, i, j, limit, order(5)
        real(dp) :: fr, fe

        out%model = start
        lo = [lower%sigma_v, lower%sigma_theta, lower%lambda, lower%mu]
        hi = [upper%sigma_v, upper%sigma_theta, upper%lambda, upper%mu]
        st = [start%sigma_v, start%sigma_theta, start%lambda, start%mu]
        if (.not. risvix_valid(start) .or. any(hi < lo) .or. any(st < lo) .or. any(st > hi) .or. lo(4) <= 0) return
        if (size(slices) < 1) return
        free = hi > lo
        nf = count(free)
        limit = 2000
        if (present(max_evaluations)) limit = max_evaluations
        out%evaluations = 0
        if (nf == 0) then
            out%rmse = objective([real(dp) ::])
            out%status = qf_ok
            return
        end if
        y0 = 0
        where (free) y0 = log(max(st - lo, 1.0e-12_dp*(hi - lo))/max(hi - st, 1.0e-12_dp*(hi - lo)))
        nv = nf + 1
        allocate(simplex(nf, nv), fs(nv), pc(nf), pr(nf), pe(nf))
        simplex(:,1) = pack(y0, free)
        do i = 2, nv
            simplex(:,i) = simplex(:,1)
            simplex(i-1,i) = simplex(i-1,i) + 0.6_dp
        end do
        do i = 1, nv
            fs(i) = objective(simplex(:,i))
        end do
        do it = 1, 100000
            order(1:nv) = sort_index(fs)
            simplex = simplex(:,order(1:nv))
            fs = fs(order(1:nv))
            if (fs(nv) - fs(1) <= 1.0e-12_dp + 1.0e-9_dp*fs(1) .or. out%evaluations >= limit) exit
            pc = sum(simplex(:,1:nv-1), dim=2)/nf
            pr = 2*pc - simplex(:,nv)
            fr = objective(pr)
            if (fr < fs(1)) then
                pe = 3*pc - 2*simplex(:,nv)
                fe = objective(pe)
                if (fe < fr) then
                    simplex(:,nv) = pe
                    fs(nv) = fe
                else
                    simplex(:,nv) = pr
                    fs(nv) = fr
                end if
            else if (fr < fs(nv-1)) then
                simplex(:,nv) = pr
                fs(nv) = fr
            else
                pe = (pc + simplex(:,nv))/2
                fe = objective(pe)
                if (fe < fs(nv)) then
                    simplex(:,nv) = pe
                    fs(nv) = fe
                else
                    do j = 2, nv
                        simplex(:,j) = (simplex(:,1) + simplex(:,j))/2
                        fs(j) = objective(simplex(:,j))
                    end do
                end if
            end if
        end do
        i = minloc(fs, dim=1)
        out%rmse = objective(simplex(:,i))
        out%status = qf_ok
        if (.not. ieee_is_finite(out%rmse)) out%status = qf_invalid
    contains
        ! RMSE (points) at free values y; leaves the model in out%model.
        real(dp) function objective(y) result(rmse)
            real(dp), intent(in) :: y(:)
            real(dp) :: p(4)
            type(risvix_vix_result), allocatable :: o(:)
            integer :: l, cnt

            p = merge(lo + (hi - lo)/(1 + exp(-y_full(y))), st, free)
            out%model%sigma_v = p(1)
            out%model%sigma_theta = p(2)
            out%model%lambda = p(3)
            out%model%mu = p(4)
            out%evaluations = out%evaluations + 1
            rmse = 0
            cnt = 0
            do l = 1, size(slices)
                allocate(o(size(slices(l)%strike)))
                call risvix_vix_option_strip(slices(l)%side, out%model, v0, theta0, slices(l)%strike, &
                    slices(l)%maturity, slices(l)%rate, o, terms, steps_per_year)
                if (any(o%status /= qf_ok)) then
                    rmse = huge(1.0_dp)
                    return
                end if
                rmse = rmse + sum((o%price - slices(l)%price)**2)
                cnt = cnt + size(o)
                deallocate(o)
            end do
            rmse = sqrt(rmse/max(cnt, 1))
        end function objective

        pure function y_full(y) result(z)
            real(dp), intent(in) :: y(:)
            real(dp) :: z(4)

            z = unpack(y, free, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        end function y_full

        pure function sort_index(a) result(idx)
            real(dp), intent(in) :: a(:)
            integer :: idx(size(a)), k, l, t

            idx = [(k, k = 1, size(a))]
            do k = 2, size(a)
                l = k
                do while (l > 1)
                    if (a(idx(l-1)) <= a(idx(l))) exit
                    t = idx(l)
                    idx(l) = idx(l-1)
                    idx(l-1) = t
                    l = l - 1
                end do
            end do
        end function sort_index
    end function risvix_option_fit
end module qf_risvix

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
module qf_risvix
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid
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

    public :: risvix_ml, risvix_weight, risvix_vix, risvix_state_fit, risvix_term_fit, risvix_curve_mse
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
end module qf_risvix

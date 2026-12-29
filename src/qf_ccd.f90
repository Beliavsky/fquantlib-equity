! The 'maximal' three-factor Gaussian convenience-yield model of Casassus
! and Collin-Dufresne ("'Maximal' convenience yield model implied by
! commodity futures", 2001 working paper, SSRN 301555), in their
! {r, delta^, X} representation (their Propositions 1 and 2), estimated by
! Kalman filter from log futures prices and Treasury yields.
!
! Risk-neutral dynamics (X = ln S):
!   dr      = kr (thr - r) dt + sr dW_r
!   ddelta^ = kd (thd - delta^) dt + sd dW_d
!   dX      = (r - delta - sx^2/2) dt + sx dW_X,
!   delta   = delta^ + alr r + alx X,
! corr(W_X, W_d) = rho1, corr(W_d, W_r) = rho2, corr(W_X, W_r) = rho3.
! alr = alx = 0 is model 3 of Schwartz (1997). With the state
! Z = (r, delta^, X), dZ = (a - K Z) dt + Sigma dW, where
!   a = (kr thr, kd thd, -sx^2/2),
!   K = [[kr, 0, 0], [0, kd, 0], [-(1 - alr), 1, alx]].
! Essentially affine risk premia (their eq. 21 with the restrictions
! lambda_rd = lambda_rX = lambda_dr = lambda_dX = 0): the physical drift is
! the risk-neutral drift plus lam0 + lam1 Z, with
!   lam1 = [[lrr, 0, 0], [0, ldd, 0], [lxr, lxd, lxx]],
! so a_P = a + lam0 and K_P = K - lam1 (their eqs. 28-32: kr_P = kr - lrr,
! kd_P = kd - ldd, kX_P = alx - lxx, and so on).
!
! Futures: ln F(t, t + tau) = E_Q[X_T] + Var_Q[X_T]/2. With k = alx,
! B_k(tau) = (1 - e^{-k tau})/k and h(k, c, tau) = (e^{-c tau} - e^{-k tau})/(k - c),
!   ln F = e^{-k tau} X + (1 - alr) h(k, kr) r - h(k, kd) delta^
!          + (1 - alr) thr (B_k - h(k, kr)) - thd (B_k - h(k, kd)) - sx^2/2 B_k + V/2,
! V = int_0^tau f(v)' R f(v) dv with loadings f_X = sx e^{-k v},
! f_r = (1 - alr) sr h(k, kr, v), f_d = -sd h(k, kd, v): sums of
! exponentials integrated term by term into B_{c1 + c2}(tau), or, when k is
! within 0.01 of kr or kd, by 24-point Gauss-Legendre quadrature with
! h = v e^{-k v} (e^{(k - c) v} - 1)/((k - c) v) evaluated stably.
! Bonds (Vasicek under Q): zero-coupon yield y(tau) = -A/tau + B r/tau,
! B = B_kr(tau), A = (thr - sr^2/(2 kr^2)) (B - tau) - sr^2 B^2/(4 kr).
!
! The physical transition over dt is exact: the mean by the exponential of
! the augmented drift matrix and the covariance by Van Loan's method.
! Measurement: ln F of each futures series and each continuously compounded
! yield, plus independent N(0, me^2) errors, one me per series, with
! me >= ccd_me_floor = 1e-4 (more than three series priced exactly would
! make the likelihood unbounded). The state
! starts at a = (first 3-month yield, -alx ln F_1 + 0.05, ln F_1) with
! P = diag(0.02^2, 1, 1) and the first date's likelihood is dropped.
!
! Parameter vector (natural units): 1 kr, 2 thr, 3 sr, 4 kd, 5 thd, 6 sd,
! 7 alr, 8 alx, 9 sx, 10 rho1, 11 rho2, 12 rho3, 13-15 lam0 (r, delta^, X),
! 16 lrr, 17 ldd, 18 lxr, 19 lxd, 20 lxx, then one me per series.
module qf_ccd
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_kalman, only: kalman_predict, kalman_update
    use qf_schwartz97, only: s97_b
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    integer, parameter, public :: ccd_ncore = 20
    real(dp), parameter, public :: ccd_me_floor = 1.0e-4_dp
    integer, parameter, public :: ccd_kr = 1, ccd_thr = 2, ccd_sr = 3, ccd_kd = 4, ccd_thd = 5, ccd_sd = 6, &
        ccd_alr = 7, ccd_alx = 8, ccd_sx = 9, ccd_rho1 = 10, ccd_rho2 = 11, ccd_rho3 = 12, ccd_lam0 = 13, &
        ccd_lrr = 16, ccd_ldd = 17, ccd_lxr = 18, ccd_lxd = 19, ccd_lxx = 20
    character(len=6), parameter, public :: ccd_core_names(ccd_ncore) = [character(len=6) :: &
        'kr', 'thr', 'sr', 'kd', 'thd', 'sd', 'alr', 'alx', 'sx', 'rho1', 'rho2', 'rho3', &
        'lam0r', 'lam0d', 'lam0x', 'lrr', 'ldd', 'lxr', 'lxd', 'lxx']

    ! Data: nf futures series (tau, ln F; NaN = missing) and ny yields
    ! (continuously compounded, maturities ymat in years) on n dates t (years).
    type, public :: ccd_data
        integer :: n = 0, nf = 0, ny = 0
        character(len=10), allocatable :: date(:)
        real(dp), allocatable :: t(:), tau(:, :), lf(:, :), y(:, :), ymat(:)
    end type ccd_data

    type, public :: ccd_result
        real(dp), allocatable :: p(:), se(:), se_naive(:)
        logical, allocatable :: free(:)
        real(dp) :: loglik = 0
        integer :: iterations = 0, nobs = 0
        logical :: converged = .false.
    end type ccd_result

    public :: ccd_futures_coef, ccd_yield_coef, ccd_transition, ccd_q_moments, ccd_filter, ccd_loglik
    public :: ccd_fit, ccd_expm, ccd_valid

contains

    pure real(dp) function bfun(c, t)
        real(dp), intent(in) :: c, t
        bfun = s97_b(c, t)
    end function bfun

    ! (e^x - 1)/x
    pure elemental real(dp) function phi1(x)
        real(dp), intent(in) :: x
        if (abs(x) < 1.0e-5_dp) then
            phi1 = 1 + x/2 + x*x/6
        else
            phi1 = (exp(x) - 1)/x
        end if
    end function phi1

    ! h(k, c, v) = (e^{-c v} - e^{-k v})/(k - c) = v e^{-k v} phi1((k - c) v)
    pure elemental real(dp) function hfun(k, c, v)
        real(dp), intent(in) :: k, c, v
        hfun = v*exp(-k*v)*phi1((k - c)*v)
    end function hfun

    ! ln F(t, t + tau) = d + z . (r, delta^, X); V by 24-point Gauss-Legendre
    pure subroutine ccd_futures_coef(p, tau, d, z)
        real(dp), intent(in) :: p(:), tau
        real(dp), intent(out) :: d, z(3)
        real(dp), parameter :: gx(12) = [0.06405689286260563_dp, 0.1911188674736163_dp, 0.3150426796961634_dp, &
            0.4337935076260451_dp, 0.5454214713888396_dp, 0.6480936519369755_dp, 0.7401241915785544_dp, &
            0.820001985973903_dp, 0.886415527004401_dp, 0.9382745520027328_dp, 0.9747285559713095_dp, &
            0.9951872199970213_dp]
        real(dp), parameter :: gw(12) = [0.12793819534675221_dp, 0.1258374563468283_dp, 0.12167047292780342_dp, &
            0.11550566805372561_dp, 0.1074442701159656_dp, 0.09761865210411406_dp, 0.08619016153195329_dp, &
            0.07334648141108041_dp, 0.05929858491543674_dp, 0.04427743881741955_dp, 0.028531388628933743_dp, &
            0.012341229799987091_dp]
        real(dp) :: k, bk, hr, hd, rr(3, 3), v, f(3), u, c(3, 2), rt(3, 2)
        integer :: i, j, a, b, sgn

        k = p(ccd_alx)
        bk = bfun(k, tau)
        hr = hfun(k, p(ccd_kr), tau)
        hd = hfun(k, p(ccd_kd), tau)
        z = [(1 - p(ccd_alr))*hr, -hd, exp(-k*tau)]
        rr = corr_matrix(p)
        v = 0
        if (min(abs(k - p(ccd_kr)), abs(k - p(ccd_kd))) > 1.0e-2_dp) then
            ! sums of exponentials, integrated term by term
            c(1, :) = (1 - p(ccd_alr))*p(ccd_sr)/(k - p(ccd_kr))*[1.0_dp, -1.0_dp]
            rt(1, :) = [p(ccd_kr), k]
            c(2, :) = -p(ccd_sd)/(k - p(ccd_kd))*[1.0_dp, -1.0_dp]
            rt(2, :) = [p(ccd_kd), k]
            c(3, :) = [p(ccd_sx), 0.0_dp]
            rt(3, :) = [k, k]
            do j = 1, 3
                do i = 1, 3
                    do b = 1, 2
                        do a = 1, 2
                            if (c(i, a) == 0 .or. c(j, b) == 0) cycle
                            v = v + rr(i, j)*c(i, a)*c(j, b)*bfun(rt(i, a) + rt(j, b), tau)
                        end do
                    end do
                end do
            end do
            d = (1 - p(ccd_alr))*p(ccd_thr)*(bk - hr) - p(ccd_thd)*(bk - hd) - 0.5_dp*p(ccd_sx)**2*bk + 0.5_dp*v
            return
        end if
        do i = 1, 12
            do sgn = -1, 1, 2
                u = 0.5_dp*tau*(1 + sgn*gx(i))
                f = [(1 - p(ccd_alr))*p(ccd_sr)*hfun(k, p(ccd_kr), u), -p(ccd_sd)*hfun(k, p(ccd_kd), u), &
                    p(ccd_sx)*exp(-k*u)]
                v = v + gw(i)*dot_product(f, matmul(rr, f))
            end do
        end do
        v = 0.5_dp*tau*v
        d = (1 - p(ccd_alr))*p(ccd_thr)*(bk - hr) - p(ccd_thd)*(bk - hd) - 0.5_dp*p(ccd_sx)**2*bk + 0.5_dp*v
    end subroutine ccd_futures_coef

    ! continuously compounded zero yield of maturity tau = d + z . state
    pure subroutine ccd_yield_coef(p, tau, d, z)
        real(dp), intent(in) :: p(:), tau
        real(dp), intent(out) :: d, z(3)
        real(dp) :: b, a, kr, sr

        kr = p(ccd_kr)
        sr = p(ccd_sr)
        b = bfun(kr, tau)
        a = (p(ccd_thr) - sr**2/(2*kr**2))*(b - tau) - sr**2*b**2/(4*kr)
        d = -a/tau
        z = [b/tau, 0.0_dp, 0.0_dp]
    end subroutine ccd_yield_coef

    pure function corr_matrix(p) result(rr)
        real(dp), intent(in) :: p(:)
        real(dp) :: rr(3, 3)

        rr = reshape([1.0_dp, p(ccd_rho2), p(ccd_rho3), p(ccd_rho2), 1.0_dp, p(ccd_rho1), &
            p(ccd_rho3), p(ccd_rho1), 1.0_dp], [3, 3])
    end function corr_matrix

    pure function cov_matrix(p) result(cc)
        real(dp), intent(in) :: p(:)
        real(dp) :: cc(3, 3), s(3)
        integer :: i, j

        s = [p(ccd_sr), p(ccd_sd), p(ccd_sx)]
        cc = corr_matrix(p)
        do j = 1, 3
            do i = 1, 3
                cc(i, j) = cc(i, j)*s(i)*s(j)
            end do
        end do
    end function cov_matrix

    ! drift a - K Z under Q (physical = .false.) or P
    pure subroutine drift(p, physical, a, kk)
        real(dp), intent(in) :: p(:)
        logical, intent(in) :: physical
        real(dp), intent(out) :: a(3), kk(3, 3)

        a = [p(ccd_kr)*p(ccd_thr), p(ccd_kd)*p(ccd_thd), -0.5_dp*p(ccd_sx)**2]
        kk = 0
        kk(1, 1) = p(ccd_kr)
        kk(2, 2) = p(ccd_kd)
        kk(3, :) = [-(1 - p(ccd_alr)), 1.0_dp, p(ccd_alx)]
        if (physical) then
            a = a + p(ccd_lam0:ccd_lam0 + 2)
            kk(1, 1) = kk(1, 1) - p(ccd_lrr)
            kk(2, 2) = kk(2, 2) - p(ccd_ldd)
            kk(3, :) = kk(3, :) - [p(ccd_lxr), p(ccd_lxd), p(ccd_lxx)]
        end if
    end subroutine drift

    ! Exact transition over dt: Z' = c + T Z + N(0, Q), physical measure
    ! (or risk-neutral with physical = .false.).
    pure subroutine ccd_transition(p, dt, c, t, q, physical)
        real(dp), intent(in) :: p(:), dt
        real(dp), intent(out) :: c(3), t(3, 3), q(3, 3)
        logical, intent(in), optional :: physical
        real(dp) :: a(3), kk(3, 3), m4(4, 4), e4(4, 4), m6(6, 6), e6(6, 6)
        logical :: phys

        phys = .true.
        if (present(physical)) phys = physical
        call drift(p, phys, a, kk)
        m4 = 0
        m4(1:3, 1:3) = -kk*dt
        m4(1:3, 4) = a*dt
        e4 = ccd_expm(m4)
        t = e4(1:3, 1:3)
        c = e4(1:3, 4)
        m6 = 0
        m6(1:3, 1:3) = kk*dt
        m6(1:3, 4:6) = cov_matrix(p)*dt
        m6(4:6, 4:6) = -transpose(kk)*dt
        e6 = ccd_expm(m6)
        q = matmul(t, e6(1:3, 4:6))
        q = 0.5_dp*(q + transpose(q))
    end subroutine ccd_transition

    ! Risk-neutral mean and covariance of Z_T given Z_0 = z0 (for tests).
    pure subroutine ccd_q_moments(p, z0, tau, mean, cov)
        real(dp), intent(in) :: p(:), z0(3), tau
        real(dp), intent(out) :: mean(3), cov(3, 3)
        real(dp) :: c(3), t(3, 3)

        call ccd_transition(p, tau, c, t, cov, physical=.false.)
        mean = c + matmul(t, z0)
    end subroutine ccd_q_moments

    ! Matrix exponential: scaling and squaring with a degree-18 Taylor sum.
    pure function ccd_expm(a) result(e)
        real(dp), intent(in) :: a(:, :)
        real(dp) :: e(size(a, 1), size(a, 1)), b(size(a, 1), size(a, 1)), term(size(a, 1), size(a, 1)), nrm
        integer :: s, i, n

        n = size(a, 1)
        nrm = maxval(sum(abs(a), dim=2))
        s = 0
        if (nrm > 0.5_dp) s = ceiling(log(nrm/0.5_dp)/log(2.0_dp))
        b = a/2.0_dp**s
        e = 0
        do i = 1, n
            e(i, i) = 1
        end do
        term = e
        do i = 1, 18
            term = matmul(term, b)/i
            e = e + term
        end do
        do i = 1, s
            e = matmul(e, e)
        end do
    end function ccd_expm

    pure logical function ccd_valid(p) result(ok)
        real(dp), intent(in) :: p(:)
        real(dp) :: rr(3, 3), det

        ok = p(ccd_kr) > 0 .and. p(ccd_kd) > 0 .and. p(ccd_sr) > 0 .and. p(ccd_sd) > 0 .and. p(ccd_sx) > 0 &
            .and. all(p(ccd_ncore + 1:) > 0)
        if (.not. ok) return
        rr = corr_matrix(p)
        det = rr(1, 1)*(rr(2, 2)*rr(3, 3) - rr(2, 3)*rr(3, 2)) - rr(1, 2)*(rr(2, 1)*rr(3, 3) - rr(2, 3)*rr(3, 1)) &
            + rr(1, 3)*(rr(2, 1)*rr(3, 2) - rr(2, 2)*rr(3, 1))
        ok = det > 1.0e-8_dp .and. all(abs([p(ccd_rho1), p(ccd_rho2), p(ccd_rho3)]) < 1)
    end function ccd_valid

    ! Kalman filter: ll(i) is date i's log-likelihood (0 for date 1);
    ! state(:, i) the filtered state, perr(:, i) the pricing errors
    ! (observed minus fitted at the filtered state).
    subroutine ccd_filter(p, dat, ll, ok, state, perr)
        real(dp), intent(in) :: p(:)
        type(ccd_data), intent(in) :: dat
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: state(:, :), perr(:, :)
        integer, parameter :: ncache = 64
        real(dp) :: a(3), pp(3, 3), c(3), tt(3, 3), q(3, 3), obs(dat%nf + dat%ny), d(dat%nf + dat%ny), &
            z(dat%nf + dat%ny, 3), h(dat%nf + dat%ny), dt, lli, cdt(ncache), cc(3, ncache), ct(3, 3, ncache), &
            cq(3, 3, ncache), yd(dat%ny), yz(3, dat%ny)
        integer :: i, j, m, nobs, nc, ic

        m = dat%nf + dat%ny
        ll = 0
        ok = ccd_valid(p)
        if (.not. ok) return
        h = p(ccd_ncore + 1:ccd_ncore + m)**2
        nc = 0
        do j = 1, dat%ny
            call ccd_yield_coef(p, dat%ymat(j), yd(j), yz(:, j))
        end do
        do i = 1, dat%n
            do j = 1, dat%nf
                obs(j) = dat%lf(i, j)
                if (ieee_is_nan(dat%tau(i, j)) .or. ieee_is_nan(obs(j))) then
                    obs(j) = ieee_value(0.0_dp, ieee_quiet_nan)
                    d(j) = 0
                    z(j, :) = 0
                else
                    call ccd_futures_coef(p, dat%tau(i, j), d(j), z(j, :))
                end if
            end do
            do j = 1, dat%ny
                obs(dat%nf + j) = dat%y(i, j)
                d(dat%nf + j) = yd(j)
                z(dat%nf + j, :) = yz(:, j)
            end do
            if (i == 1) then
                a(1) = 0.05_dp
                if (dat%ny > 0) then
                    if (.not. ieee_is_nan(dat%y(1, 1))) a(1) = dat%y(1, 1)
                end if
                a(3) = 0
                do j = 1, dat%nf
                    if (.not. ieee_is_nan(obs(j))) then
                        a(3) = obs(j)
                        exit
                    end if
                end do
                a(2) = -p(ccd_alx)*a(3) + 0.05_dp
                pp = 0
                pp(1, 1) = 0.02_dp**2
                pp(2, 2) = 1
                pp(3, 3) = 1
            else
                dt = dat%t(i) - dat%t(i - 1)
                ic = 0
                do j = 1, nc
                    if (abs(cdt(j) - dt) < 1.0e-9_dp) then
                        ic = j
                        exit
                    end if
                end do
                if (ic > 0) then
                    c = cc(:, ic)
                    tt = ct(:, :, ic)
                    q = cq(:, :, ic)
                else
                    call ccd_transition(p, dt, c, tt, q)
                    if (nc < ncache) then
                        nc = nc + 1
                        cdt(nc) = dt
                        cc(:, nc) = c
                        ct(:, :, nc) = tt
                        cq(:, :, nc) = q
                    end if
                end if
                call kalman_predict(a, pp, c, tt, q)
            end if
            call kalman_update(a, pp, obs, d, z, h, lli, nobs, ok=ok)
            if (.not. ok) then
                ll = -huge(1.0_dp)
                return
            end if
            if (i > 1) ll(i) = lli
            if (present(state)) state(:, i) = a
            if (present(perr)) then
                do j = 1, m
                    perr(j, i) = obs(j) - d(j) - dot_product(z(j, :), a)
                end do
            end if
        end do
    end subroutine ccd_filter

    real(dp) function ccd_loglik(p, dat) result(l)
        real(dp), intent(in) :: p(:)
        type(ccd_data), intent(in) :: dat
        real(dp) :: ll(dat%n)
        logical :: ok

        call ccd_filter(p, dat, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function ccd_loglik

    ! unconstrained coordinates: logs of kr, sr, kd, sd, sx and the me's,
    ! atanh of the correlations, the rest as is
    pure function to_theta(p) result(th)
        real(dp), intent(in) :: p(:)
        real(dp) :: th(size(p))
        integer :: i

        th = p
        do i = 1, size(p)
            if (is_pos(i)) th(i) = log(p(i))
            if (i > ccd_ncore) th(i) = log(max(p(i) - ccd_me_floor, 1.0e-12_dp))
            if (is_rho(i)) th(i) = atanh(p(i))
        end do
    end function to_theta

    pure function from_theta(th) result(p)
        real(dp), intent(in) :: th(:)
        real(dp) :: p(size(th))
        integer :: i

        p = th
        do i = 1, size(th)
            if (is_pos(i)) p(i) = exp(min(th(i), 50.0_dp))
            if (i > ccd_ncore) p(i) = ccd_me_floor + exp(min(th(i), 50.0_dp))
            if (is_rho(i)) p(i) = tanh(th(i))
        end do
    end function from_theta

    pure logical function is_pos(i)
        integer, intent(in) :: i
        is_pos = any(i == [ccd_kr, ccd_sr, ccd_kd, ccd_sd, ccd_sx]) .or. i > ccd_ncore
    end function is_pos

    pure logical function is_rho(i)
        integer, intent(in) :: i
        is_rho = any(i == [ccd_rho1, ccd_rho2, ccd_rho3])
    end function is_rho

    ! Maximum likelihood from each start, free marks the estimated values
    ! (the others stay at the start's). Standard errors: inverse Hessian
    ! (se_naive) and sandwich with the outer product of the dates' scores,
    ! by central differences in natural units; 0 for fixed values.
    subroutine ccd_fit(dat, starts, free, res, max_iter)
        type(ccd_data), intent(in) :: dat
        real(dp), intent(in) :: starts(:, :)
        logical, intent(in) :: free(:)
        type(ccd_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        real(dp), allocatable :: t0(:), v(:), tbest(:)
        real(dp) :: f, fbest, fprev
        integer :: k, it, limit, r, itsum
        logical :: conv

        limit = 3000
        if (present(max_iter)) limit = max_iter
        fbest = huge(1.0_dp)
        allocate(tbest(size(starts, 1)))
        tbest = to_theta(starts(:, 1))
        do k = 1, size(starts, 2)
            if (ccd_loglik(starts(:, k), dat) <= -huge(1.0_dp)) cycle
            t0 = to_theta(starts(:, k))
            v = pack(t0, free)
            ! restart BFGS (fresh inverse Hessian) while it still improves
            fprev = huge(1.0_dp)
            itsum = 0
            do r = 1, 8
                call bfgs_minimize_fd(objective, v, limit, 1.0e-6_dp, f, it, conv, h_fd=1.0e-6_dp)
                itsum = itsum + it
                if (conv .or. fprev - f < 1.0e-9_dp) exit
                fprev = f
            end do
            it = itsum
            if (f < fbest) then
                fbest = f
                tbest = unpack(v, free, t0)
                res%iterations = it
                res%converged = conv
            end if
        end do
        res%p = from_theta(tbest)
        res%free = free
        res%loglik = ccd_loglik(res%p, dat)
        res%nobs = count(.not. ieee_is_nan(dat%lf(2:, :))) + count(.not. ieee_is_nan(dat%y(2:, :)))
        call standard_errors(dat, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l

            l = ccd_loglik(from_theta(unpack(vv, free, t0)), dat)
            ff = merge(huge(1.0_dp)/4, -l/dat%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine ccd_fit

    subroutine standard_errors(dat, res)
        type(ccd_data), intent(in) :: dat
        type(ccd_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: hs(:, :), sc(:, :), hi(:, :), vc(:, :), step(:)
        real(dp) :: lp(dat%n), lm(dat%n), fpp, fpm, fmp, fmm
        integer :: m, i, j, np
        logical :: ok

        np = size(res%p)
        allocate(res%se(np), res%se_naive(np))
        res%se = 0
        res%se_naive = 0
        ix = pack([(i, i = 1, np)], res%free)
        m = size(ix)
        if (m == 0) return
        allocate(step(m), hs(m, m), sc(dat%n, m))
        do i = 1, m
            step(i) = 1.0e-4_dp*max(abs(res%p(ix(i))), 1.0e-2_dp)
        end do
        do i = 1, m
            call ccd_filter(shifted(i, step(i), 0, 0.0_dp), dat, lp, ok)
            call ccd_filter(shifted(i, -step(i), 0, 0.0_dp), dat, lm, ok)
            sc(:, i) = (lp - lm)/(2*step(i))
        end do
        do i = 1, m
            do j = i, m
                fpp = ccd_loglik(shifted(i, step(i), j, step(j)), dat)
                fpm = ccd_loglik(shifted(i, step(i), j, -step(j)), dat)
                fmp = ccd_loglik(shifted(i, -step(i), j, step(j)), dat)
                fmm = ccd_loglik(shifted(i, -step(i), j, -step(j)), dat)
                hs(i, j) = -(fpp - fpm - fmp + fmm)/(4*step(i)*step(j))
                hs(j, i) = hs(i, j)
            end do
        end do
        hi = inverse(hs, ok)
        if (.not. ok) return
        vc = matmul(hi, matmul(matmul(transpose(sc), sc), hi))
        do i = 1, m
            res%se_naive(ix(i)) = sqrt(max(hi(i, i), 0.0_dp))
            res%se(ix(i)) = sqrt(max(vc(i, i), 0.0_dp))
        end do
    contains
        function shifted(i1, d1, i2, d2) result(q)
            integer, intent(in) :: i1, i2
            real(dp), intent(in) :: d1, d2
            real(dp) :: q(np)

            q = res%p
            q(ix(i1)) = q(ix(i1)) + d1
            if (i2 > 0) q(ix(i2)) = q(ix(i2)) + d2
        end function shifted
    end subroutine standard_errors

    function inverse(a, ok) result(b)
        real(dp), intent(in) :: a(:, :)
        logical, intent(out) :: ok
        real(dp) :: b(size(a, 1), size(a, 1)), w(size(a, 1), 2*size(a, 1)), piv
        integer :: n, i, r, pv

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do i = 1, n
            w(i, n + i) = 1
        end do
        ok = .true.
        do i = 1, n
            pv = maxloc(abs(w(i:n, i)), 1) + i - 1
            if (abs(w(pv, i)) < 1.0e-300_dp) then
                ok = .false.
                b = 0
                return
            end if
            if (pv /= i) w([i, pv], :) = w([pv, i], :)
            piv = w(i, i)
            w(i, :) = w(i, :)/piv
            do r = 1, n
                if (r /= i) w(r, :) = w(r, :) - w(r, i)*w(i, :)
            end do
        end do
        b = w(:, n + 1:2*n)
    end function inverse

end module qf_ccd

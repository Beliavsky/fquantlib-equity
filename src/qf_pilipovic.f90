! Two-factor model of Pilipovic (Energy Risk, 1997): the spot price reverts
! in levels, not logs, to a long-run level that is a geometric Brownian
! motion, with volatility proportional to the level:
!
!   P:  dS = lambda (L - S) dt + sigma_S S dW_S
!       dL = mu L dt           + sigma_L L dW_L,        dW_S dW_L = rho dt
!   Q:  dS = (lambda L - kappa S) dt + sigma_S S dW_S*,  kappa = lambda + pi
!       dL = mu* L dt          + sigma_L L dW_L*
!
! pi is a premium on the short-term factor (pi = 0: S reverts at the same
! speed under both measures) and mu* the risk-neutral drift of L; they play
! the parts of Schwartz-Smith's lambda_chi and mu*.
!
! Futures (the Q mean of S, which is linear in the factors):
!   F(t, t + tau) = g(t_del) [A(tau) S + B(tau) L],
!   A = e^{-kappa tau},  B = lambda (e^{mu* tau} - e^{-kappa tau})/(kappa + mu*),
! with g = e^{s(t_del)} an optional delivery-month seasonal (log values
! summing to zero over the months present). So futures are linear in
! (S, L) and not lognormal; their instantaneous volatility
!   sigma_F^2 = [(A sigma_S S)^2 + 2 rho A sigma_S S B sigma_L L + (B sigma_L L)^2]/(AS + BL)^2
! depends on S/L as well as on tau: short-dated futures are more volatile
! when spot is above the long-run level.
!
! The implied convenience yield, from (r - delta) S = lambda (L - S), is
! delta = r - lambda (L/S - 1): a function of the slope S/L, not a factor of
! its own as in Gibson-Schwartz.
!
! With L fixed, S/L has the stationary inverse-gamma distribution with
! shape 1 + 2 lambda/sigma_S^2 and scale 2 lambda/sigma_S^2: a power-law
! right tail (spikes) in place of the lognormal tail of the log models.
!
! Moments: the drift is linear and the diffusion proportional, so the
! first and second moments solve linear ODEs and are exact:
!   d/dt (E S, E L)' = [[-kappa, lambda], [0, mu]] (E S, E L)'
!   d/dt (E S^2, E SL, E L^2)' = [[sigma_S^2 - 2 kappa, 2 lambda, 0],
!                                 [0, mu - kappa + rho sigma_S sigma_L, lambda],
!                                 [0, 0, 2 mu + sigma_L^2]] (...)'
! (matrix exponentials; kappa = lambda and mu under P).
!
! Filter: the transition density is not Gaussian, but its first two moments
! given the filtered mean a and covariance P are exact: the predicted mean
! is Phi a and the predicted second-moment matrix M applied to aa' + P.
! The measurement is the log futures price, ln F = ln g + ln(AS + BL) + e,
! e ~ N(0, me_j^2) by contract column, linearized at the current state
! estimate for each price in turn (an extended Kalman filter with
! sequential scalar updates, so each update is relinearized at the state
! the previous one left). The likelihood is a quasi-likelihood, in log
! prices, so it is comparable with the exact Kalman likelihood of the
! Schwartz-Smith model on the same panel.
module qf_pilipovic
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_schwartz97, only: s97_panel
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    real(dp), parameter :: log2pi = 1.8378770664093453_dp, mefloor = 1.0e-4_dp
    real(dp), parameter :: lam_lo = 1.0e-3_dp, lam_hi = 30, sig_lo = 1.0e-3_dp, sig_hi = 3, kap_lo = 1.0e-3_dp, &
        kap_hi = 60

    type, public :: pil_params
        logical :: seasonal = .false.
        logical :: months(12) = .false.
        real(dp) :: lam = 2, ss = 0.5_dp, sl = 0.25_dp, rho = 0.3_dp, mu = 0, pi = 0, mus = 0
        real(dp) :: seas(12) = 0
        real(dp), allocatable :: me(:)
    end type pil_params

    type, public :: pil_result
        type(pil_params) :: p
        real(dp) :: loglik = 0
        integer :: iterations = 0
        logical :: converged = .false.
        character(len=8), allocatable :: names(:)
        real(dp), allocatable :: value(:), se(:)
        real(dp), allocatable :: lldate(:)
    end type pil_result

    public :: pil_phi, pil_loadings, pil_futures, pil_futures_vol, pil_moments, pil_months
    public :: pil_filter, pil_loglik, pil_fit, pil_size, pil_names, pil_vector
    public :: pil_to_theta, pil_from_theta, pil_step, pil_mc_options, pil_seasonal

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    ! (e^z - 1)/z
    pure elemental real(dp) function exprel(z) result(e)
        real(dp), intent(in) :: z
        if (abs(z) < 1.0e-5_dp) then
            e = 1 + z/2 + z*z/6
        else
            e = (exp(z) - 1)/z
        end if
    end function exprel

    ! (e^{b t} - e^{a t})/(b - a), continuous at a = b (t e^{a t})
    pure elemental real(dp) function pil_phi(a, b, t) result(f)
        real(dp), intent(in) :: a, b, t
        f = exp(a*t)*t*exprel((b - a)*t)
    end function pil_phi

    ! futures loadings F = g (A S + B L) under Q
    pure elemental subroutine pil_loadings(p, tau, a, b)
        type(pil_params), intent(in) :: p
        real(dp), intent(in) :: tau
        real(dp), intent(out) :: a, b
        real(dp) :: kap
        kap = p%lam + p%pi
        a = exp(-kap*tau)
        b = p%lam*pil_phi(-kap, p%mus, tau)
    end subroutine pil_loadings

    pure elemental real(dp) function pil_seasonal(p, tdel) result(s)
        type(pil_params), intent(in) :: p
        real(dp), intent(in) :: tdel
        integer :: m
        s = 0
        if (.not. p%seasonal) return
        m = min(12, max(1, int(modulo(tdel, 1.0_dp)*12) + 1))
        s = p%seas(m)
    end function pil_seasonal

    pure elemental real(dp) function pil_futures(p, s, l, tau, tdel) result(f)
        type(pil_params), intent(in) :: p
        real(dp), intent(in) :: s, l, tau, tdel
        real(dp) :: a, b
        call pil_loadings(p, tau, a, b)
        f = exp(pil_seasonal(p, tdel))*(a*s + b*l)
    end function pil_futures

    ! instantaneous volatility of ln F(t, t + tau)
    pure elemental real(dp) function pil_futures_vol(p, s, l, tau) result(v)
        type(pil_params), intent(in) :: p
        real(dp), intent(in) :: s, l, tau
        real(dp) :: a, b, u, w
        call pil_loadings(p, tau, a, b)
        u = a*p%ss*s
        w = b*p%sl*l
        v = sqrt(max(0.0_dp, u*u + 2*p%rho*u*w + w*w))/(a*s + b*l)
    end function pil_futures_vol

    ! Exact moments over dt: (E S, E L)' = phi (S, L)' and
    ! (E S^2, E SL, E L^2)' = m (S^2, SL, L^2)' for drift
    ! (lam L - kap S, mu L). P: kap = lam; Q: kap = lam + pi, mu = mu*.
    pure subroutine pil_moments(kap, lam, mu, ss, sl, rho, dt, phi, m)
        real(dp), intent(in) :: kap, lam, mu, ss, sl, rho, dt
        real(dp), intent(out) :: phi(2, 2), m(3, 3)
        real(dp) :: g(3, 3)

        phi = 0
        phi(1, 1) = exp(-kap*dt)
        phi(1, 2) = lam*pil_phi(-kap, mu, dt)
        phi(2, 2) = exp(mu*dt)
        g = 0
        g(1, 1) = ss*ss - 2*kap
        g(1, 2) = 2*lam
        g(2, 2) = mu - kap + rho*ss*sl
        g(2, 3) = lam
        g(3, 3) = 2*mu + sl*sl
        m = expm3(g*dt)
    end subroutine pil_moments

    ! exponential of a 3 x 3 matrix by scaling and squaring with Taylor terms
    pure function expm3(a) result(e)
        real(dp), intent(in) :: a(3, 3)
        real(dp) :: e(3, 3), b(3, 3), term(3, 3)
        integer :: s, k, i

        s = max(0, ceiling(log(max(maxval(sum(abs(a), dim=2)), 1.0e-300_dp)/0.25_dp)/log(2.0_dp)))
        b = a/2.0_dp**s
        e = 0
        term = 0
        do i = 1, 3
            e(i, i) = 1
            term(i, i) = 1
        end do
        do k = 1, 18
            term = matmul(term, b)/k
            e = e + term
        end do
        do k = 1, s
            e = matmul(e, e)
        end do
    end function expm3

    pure function pil_months(panel) result(mo)
        type(s97_panel), intent(in) :: panel
        logical :: mo(12)
        integer :: i, j, m

        mo = .false.
        do j = 1, panel%m
            do i = 1, panel%n
                if (ieee_is_nan(panel%y(i, j))) cycle
                m = min(12, max(1, int(modulo(panel%tdel(i, j), 1.0_dp)*12) + 1))
                mo(m) = .true.
            end do
        end do
    end function pil_months

    ! ------------------------------------------------------------- filter

    pure logical function valid(p)
        type(pil_params), intent(in) :: p
        valid = p%lam > 0 .and. p%ss > 0 .and. p%sl > 0 .and. abs(p%rho) < 1 .and. p%lam + p%pi > 0 &
            .and. allocated(p%me)
        if (valid) valid = all(p%me > 0)
    end function valid

    ! Quasi-likelihood ll(i) of each date's log prices (date 1 included,
    ! from a vague prior centred on the factors that price its shortest and
    ! longest contract exactly); state(:, i) the filtered (S, L).
    subroutine pil_filter(p, panel, use, ll, ok, state, pstate)
        type(pil_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: state(:, :), pstate(:, :)
        real(dp) :: a(2), pc(2, 2), phi(2, 2), m(3, 3), e2(3), mom(3), dt, dtp
        real(dp) :: la(panel%m), lb(panel%m), lg(panel%m), fh, z(2), pz(2), f, v, det, s0, l0
        integer :: i, j, j1, j2

        ll = 0
        ok = valid(p)
        if (.not. ok) return
        dtp = -1
        do i = 1, panel%n
            do j = 1, panel%m
                if (ieee_is_nan(panel%y(i, j)) .or. .not. use(j)) cycle
                call pil_loadings(p, panel%tau(i, j), la(j), lb(j))
                lg(j) = exp(pil_seasonal(p, panel%tdel(i, j)))
            end do
            if (i == 1) then
                j1 = 0
                j2 = 0
                do j = 1, panel%m
                    if (ieee_is_nan(panel%y(i, j)) .or. .not. use(j)) cycle
                    if (j1 == 0) j1 = j
                    j2 = j
                end do
                if (j1 == 0) then
                    ok = .false.
                    return
                end if
                s0 = exp(panel%y(i, j1))/lg(j1)
                l0 = exp(panel%y(i, j2))/lg(j2)
                if (j2 /= j1) then
                    det = la(j1)*lb(j2) - la(j2)*lb(j1)
                    if (abs(det) > 1.0e-8_dp) then
                        s0 = (lb(j2)*exp(panel%y(i, j1))/lg(j1) - lb(j1)*exp(panel%y(i, j2))/lg(j2))/det
                        l0 = (la(j1)*exp(panel%y(i, j2))/lg(j2) - la(j2)*exp(panel%y(i, j1))/lg(j1))/det
                    end if
                    if (s0 <= 0 .or. l0 <= 0) then
                        s0 = exp(panel%y(i, j1))/lg(j1)
                        l0 = s0
                    end if
                end if
                a = [s0, l0]
                pc = 0
                pc(1, 1) = (0.5_dp*s0)**2
                pc(2, 2) = (0.5_dp*l0)**2
            else
                dt = panel%t(i) - panel%t(i - 1)
                if (abs(dt - dtp) > 1.0e-12_dp) then
                    call pil_moments(p%lam, p%lam, p%mu, p%ss, p%sl, p%rho, dt, phi, m)
                    dtp = dt
                end if
                e2 = [a(1)*a(1) + pc(1, 1), a(1)*a(2) + pc(1, 2), a(2)*a(2) + pc(2, 2)]
                mom = matmul(m, e2)
                a = matmul(phi, a)
                pc(1, 1) = mom(1) - a(1)*a(1)
                pc(1, 2) = mom(2) - a(1)*a(2)
                pc(2, 1) = pc(1, 2)
                pc(2, 2) = mom(3) - a(2)*a(2)
            end if
            do j = 1, panel%m
                if (ieee_is_nan(panel%y(i, j)) .or. .not. use(j)) cycle
                fh = lg(j)*(la(j)*a(1) + lb(j)*a(2))
                if (.not. (fh > 0)) then
                    ok = .false.
                    return
                end if
                z = lg(j)*[la(j), lb(j)]/fh
                pz = matmul(pc, z)
                f = dot_product(z, pz) + p%me(j)**2
                if (.not. (f > 0)) then
                    ok = .false.
                    return
                end if
                v = panel%y(i, j) - log(fh)
                ll(i) = ll(i) - 0.5_dp*(log2pi + log(f) + v*v/f)
                a = a + pz*(v/f)
                pc(1, 1) = pc(1, 1) - pz(1)*pz(1)/f
                pc(1, 2) = pc(1, 2) - pz(1)*pz(2)/f
                pc(2, 1) = pc(1, 2)
                pc(2, 2) = pc(2, 2) - pz(2)*pz(2)/f
            end do
            if (.not. (pc(1, 1) > 0 .and. pc(2, 2) > 0 .and. a(1) > 0 .and. a(2) > 0)) then
                ok = .false.
                return
            end if
            if (present(state)) state(:, i) = a
            if (present(pstate)) pstate(:, i) = [pc(1, 1), pc(1, 2), pc(2, 2)]
        end do
    end subroutine pil_filter

    real(dp) function pil_loglik(p, panel, use) result(l)
        type(pil_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp) :: ll(panel%n)
        logical :: ok

        call pil_filter(p, panel, use, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function pil_loglik

    ! --------------------------------------------------------- parameters

    pure integer function nseas(p)
        type(pil_params), intent(in) :: p
        nseas = 0
        if (p%seasonal) nseas = max(count(p%months) - 1, 0)
    end function nseas

    pure integer function pil_size(p) result(n)
        type(pil_params), intent(in) :: p
        n = 7 + nseas(p) + size(p%me)
    end function pil_size

    pure function pil_names(p) result(nm)
        type(pil_params), intent(in) :: p
        character(len=8), allocatable :: nm(:)
        character(len=3), parameter :: mon(12) = ['jan', 'feb', 'mar', 'apr', 'may', 'jun', 'jul', 'aug', 'sep', &
            'oct', 'nov', 'dec']
        integer :: k, j, c

        allocate(nm(pil_size(p)))
        nm(1:7) = [character(len=8) :: 'lambda', 'sigma_S', 'sigma_L', 'rho', 'mu', 'pi', 'mu*']
        k = 7
        c = 0
        do j = 1, 12
            if (.not. p%seasonal .or. .not. p%months(j)) cycle
            c = c + 1
            if (c > nseas(p)) exit
            k = k + 1
            nm(k) = 's_'//mon(j)
        end do
        do j = 1, size(p%me)
            k = k + 1
            write(nm(k), '(a,i0)') 'me_', j
        end do
    end function pil_names

    pure function pil_vector(p) result(v)
        type(pil_params), intent(in) :: p
        real(dp), allocatable :: v(:)
        integer :: k, j, c

        allocate(v(pil_size(p)))
        v(1:7) = [p%lam, p%ss, p%sl, p%rho, p%mu, p%pi, p%mus]
        k = 7
        c = 0
        do j = 1, 12
            if (.not. p%seasonal .or. .not. p%months(j)) cycle
            c = c + 1
            if (c > nseas(p)) exit
            k = k + 1
            v(k) = p%seas(j)
        end do
        v(k + 1:) = p%me
    end function pil_vector

    pure real(dp) function logit(u)
        real(dp), intent(in) :: u
        logit = log(u/(1 - u))
    end function logit

    pure real(dp) function expit(z)
        real(dp), intent(in) :: z
        expit = 1/(1 + exp(-z))
    end function expit

    ! x in (lo, hi) on a log scale <-> unbounded
    pure real(dp) function to_b(x, lo, hi) result(t)
        real(dp), intent(in) :: x, lo, hi
        real(dp) :: u
        u = (log(x) - log(lo))/(log(hi) - log(lo))
        u = min(1 - 1.0e-12_dp, max(1.0e-12_dp, u))
        t = logit(u)
    end function to_b

    pure real(dp) function from_b(t, lo, hi) result(x)
        real(dp), intent(in) :: t, lo, hi
        x = exp(log(lo) + (log(hi) - log(lo))*expit(t))
    end function from_b

    pure function pil_to_theta(p) result(th)
        type(pil_params), intent(in) :: p
        real(dp), allocatable :: th(:)
        integer :: k, j, c

        allocate(th(pil_size(p)))
        th(1) = to_b(p%lam, lam_lo, lam_hi)
        th(2) = to_b(p%ss, sig_lo, sig_hi)
        th(3) = to_b(p%sl, sig_lo, sig_hi)
        th(4) = atanh(max(-0.998_dp, min(0.998_dp, p%rho))/0.999_dp)
        th(5) = p%mu
        th(6) = to_b(max(kap_lo*1.001_dp, min(kap_hi*0.999_dp, p%lam + p%pi)), kap_lo, kap_hi)
        th(7) = p%mus
        k = 7
        c = 0
        do j = 1, 12
            if (.not. p%seasonal .or. .not. p%months(j)) cycle
            c = c + 1
            if (c > nseas(p)) exit
            k = k + 1
            th(k) = p%seas(j)
        end do
        th(k + 1:) = log(max(p%me - mefloor, 1.0e-8_dp))
    end function pil_to_theta

    pure function pil_from_theta(tmpl, th) result(p)
        type(pil_params), intent(in) :: tmpl
        real(dp), intent(in) :: th(:)
        type(pil_params) :: p
        integer :: k, j, c, last

        p = tmpl
        p%lam = from_b(th(1), lam_lo, lam_hi)
        p%ss = from_b(th(2), sig_lo, sig_hi)
        p%sl = from_b(th(3), sig_lo, sig_hi)
        p%rho = 0.999_dp*tanh(th(4))
        p%mu = th(5)
        p%pi = from_b(th(6), kap_lo, kap_hi) - p%lam
        p%mus = th(7)
        k = 7
        p%seas = 0
        if (p%seasonal .and. nseas(p) > 0) then
            c = 0
            last = 0
            do j = 1, 12
                if (.not. p%months(j)) cycle
                c = c + 1
                if (c > nseas(p)) then
                    last = j
                    exit
                end if
                k = k + 1
                p%seas(j) = th(k)
            end do
            p%seas(last) = -sum(p%seas)
        end if
        p%me = mefloor + exp(th(k + 1:k + size(p%me)))
    end function pil_from_theta

    ! ---------------------------------------------------------------- fit

    ! quasi-maximum likelihood from each start, keeping the best; sandwich
    ! standard errors from per-date scores
    subroutine pil_fit(panel, starts, use, res, max_iter, no_se)
        type(s97_panel), intent(in) :: panel
        type(pil_params), intent(in) :: starts(:)
        logical, intent(in) :: use(:)
        type(pil_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        logical, intent(in), optional :: no_se
        real(dp), allocatable :: v(:)
        real(dp) :: f, fbest
        integer :: k, it, limit
        logical :: conv, ok
        type(pil_params) :: tmpl

        limit = 2000
        if (present(max_iter)) limit = max_iter
        fbest = huge(1.0_dp)
        res%p = starts(1)
        do k = 1, size(starts)
            tmpl = starts(k)
            if (pil_loglik(tmpl, panel, use) <= -huge(1.0_dp)) cycle
            v = pil_to_theta(tmpl)
            call bfgs_minimize_fd(objective, v, limit, 1.0e-5_dp, f, it, conv, h_fd=1.0e-6_dp)
            if (f < fbest) then
                fbest = f
                res%iterations = it
                res%converged = conv
                res%p = pil_from_theta(tmpl, v)
            end if
        end do
        res%names = pil_names(res%p)
        res%value = pil_vector(res%p)
        allocate(res%lldate(panel%n))
        call pil_filter(res%p, panel, use, res%lldate, ok)
        res%loglik = sum(res%lldate)
        allocate(res%se(size(res%value)))
        res%se = nan()
        if (present(no_se)) then
            if (no_se) return
        end if
        call standard_errors(panel, use, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l

            l = pil_loglik(pil_from_theta(tmpl, vv), panel, use)
            ff = merge(huge(1.0_dp)/4, -l/panel%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine pil_fit

    subroutine standard_errors(panel, use, res)
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        type(pil_result), intent(inout) :: res
        real(dp), allocatable :: th(:), tp(:), tm(:), hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: f0, fpp, fpm, fmp, fmm, lp(panel%n), lm(panel%n)
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k
        logical :: ok

        th = pil_to_theta(res%p)
        m = size(th)
        allocate(hs(m, m), hi(m, m), sc(panel%n, m), jac(m, m))
        f0 = ll_at(th)
        do i = 1, m
            do j = i, m
                tp = th
                if (i == j) then
                    tp(i) = tp(i) + hh
                    tm = th
                    tm(i) = tm(i) - hh
                    hs(i, i) = -(ll_at(tp) - 2*f0 + ll_at(tm))/hh**2
                else
                    tp(i) = tp(i) + hh
                    tp(j) = tp(j) + hh
                    fpp = ll_at(tp)
                    tp(j) = tp(j) - 2*hh
                    fpm = ll_at(tp)
                    tp(i) = tp(i) - 2*hh
                    fmm = ll_at(tp)
                    tp(j) = tp(j) + 2*hh
                    fmp = ll_at(tp)
                    hs(i, j) = -(fpp - fpm - fmp + fmm)/(4*hh*hh)
                    hs(j, i) = hs(i, j)
                end if
            end do
            tp = th
            tp(i) = tp(i) + hd
            call per_date(tp, lp)
            tm = th
            tm(i) = tm(i) - hd
            call per_date(tm, lm)
            sc(:, i) = (lp - lm)/(2*hd)
            jac(:, i) = (pil_vector(pil_from_theta(res%p, tp)) - pil_vector(pil_from_theta(res%p, tm)))/(2*hd)
        end do
        call invert(hs, hi, ok)
        if (.not. ok) return
        vc = matmul(hi, matmul(matmul(transpose(sc), sc), hi))
        do k = 1, m
            res%se(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(vc, jac(k, :)))))
        end do
    contains
        real(dp) function ll_at(t) result(l)
            real(dp), intent(in) :: t(:)
            l = pil_loglik(pil_from_theta(res%p, t), panel, use)
        end function ll_at

        subroutine per_date(t, l)
            real(dp), intent(in) :: t(:)
            real(dp), intent(out) :: l(:)
            logical :: good
            call pil_filter(pil_from_theta(res%p, t), panel, use, l, good)
        end subroutine per_date
    end subroutine standard_errors

    pure subroutine invert(a, ainv, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ainv(:, :)
        logical, intent(out) :: ok
        real(dp) :: w(size(a, 1), 2*size(a, 1)), row(2*size(a, 1)), piv
        integer :: n, c, r, pvt

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do c = 1, n
            w(c, n + c) = 1
        end do
        ok = .true.
        do c = 1, n
            pvt = c - 1 + maxloc(abs(w(c:n, c)), dim=1)
            if (abs(w(pvt, c)) < 1.0e-300_dp) then
                ok = .false.
                return
            end if
            if (pvt /= c) then
                row = w(c, :)
                w(c, :) = w(pvt, :)
                w(pvt, :) = row
            end if
            piv = w(c, c)
            w(c, :) = w(c, :)/piv
            do r = 1, n
                if (r /= c) w(r, :) = w(r, :) - w(r, c)*w(c, :)
            end do
        end do
        ainv = w(:, n + 1:)
    end subroutine invert

    ! --------------------------------------------------------- simulation

    ! One step of length h for drift (lam L - kap S, mu L) with correlated
    ! standard normals zs, zl (already correlated): L exactly lognormal; S by
    ! its integrating factor E = exp((-kap - ss^2/2) h + ss sqrt(h) zs),
    ! S' = E S + lam h (E L + L')/2 (the trapezoid rule for the integral of
    ! the path of L; positive, weak order one).
    pure elemental subroutine pil_step(kap, lam, mu, ss, sl, h, zs, zl, s, l)
        real(dp), intent(in) :: kap, lam, mu, ss, sl, h, zs, zl
        real(dp), intent(inout) :: s, l
        real(dp) :: e, ln
        e = exp((-kap - 0.5_dp*ss*ss)*h + ss*sqrt(h)*zs)
        ln = l*exp((mu - 0.5_dp*sl*sl)*h + sl*sqrt(h)*zl)
        s = e*s + lam*h*0.5_dp*(e*l + ln)
        l = ln
    end subroutine pil_step

    ! Undiscounted European call and put prices on the futures delivering at
    ! t_opt + tau_after (delivery time tdel for the seasonal), option expiry
    ! t_opt, from (s0, l0), by Monte Carlo under Q with nsteps steps and
    ! npaths antithetic pairs; the terminal futures prices are rescaled to
    ! their exact mean F(0) (so put-call parity holds exactly). f0 is F(0).
    ! Uses random_number.
    subroutine pil_mc_options(p, s0, l0, t_opt, tau_after, tdel, strikes, nsteps, npaths, call, put, f0, se_call)
        type(pil_params), intent(in) :: p
        real(dp), intent(in) :: s0, l0, t_opt, tau_after, tdel, strikes(:)
        integer, intent(in) :: nsteps, npaths
        real(dp), intent(out) :: call(:), put(:), f0
        real(dp), intent(out), optional :: se_call(:)
        real(dp), allocatable :: fT(:)
        real(dp) :: s(2), l(2), h, z1, z2, zs, zl, a, b, g, kap, c, pay(size(strikes)), sq(size(strikes))
        integer :: i, k, j

        kap = p%lam + p%pi
        h = t_opt/nsteps
        allocate(fT(2*npaths))
        call pil_loadings(p, tau_after, a, b)
        g = exp(pil_seasonal(p, tdel))
        do i = 1, npaths
            s = s0
            l = l0
            do k = 1, nsteps
                z1 = gauss()
                z2 = gauss()
                zl = z2
                zs = p%rho*z2 + sqrt(1 - p%rho**2)*z1
                call pil_step(kap, p%lam, p%mus, p%ss, p%sl, h, [zs, -zs], [zl, -zl], s, l)
            end do
            fT(2*i - 1:2*i) = g*(a*s + b*l)
        end do
        f0 = pil_futures(p, s0, l0, t_opt + tau_after, tdel)
        fT = fT*(f0/(sum(fT)/size(fT)))
        pay = 0
        sq = 0
        do i = 1, npaths
            do j = 1, size(strikes)
                c = 0.5_dp*(max(fT(2*i - 1) - strikes(j), 0.0_dp) + max(fT(2*i) - strikes(j), 0.0_dp))
                pay(j) = pay(j) + c
                sq(j) = sq(j) + c*c
            end do
        end do
        call = pay/npaths
        put = call - (f0 - strikes)
        if (present(se_call)) se_call = sqrt(max(0.0_dp, sq/npaths - call**2)/npaths)
    end subroutine pil_mc_options

    real(dp) function gauss()
        real(dp) :: u1, u2
        real(dp), parameter :: twopi = 6.283185307179586_dp
        call random_number(u1)
        call random_number(u2)
        gauss = sqrt(-2*log(1 - u1))*cos(twopi*u2)
    end function gauss
end module qf_pilipovic

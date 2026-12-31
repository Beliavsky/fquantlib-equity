! Schwartz-Smith (2000) two-factor commodity model with jumps in the
! short-term and long-term factors (the model of Dempster, Medova and Tang,
! "Latent jump diffusion factor estimation for commodity futures", SSRN
! 2637567) and, as a heavy-tailed alternative without jumps, a two-state
! Markov regime in the diffusion volatility. Estimated by a Gaussian-sum
! (Kim 1994 / GPB1) filter in place of the paper's importance state-space
! form: no simulation, a smooth likelihood, and posterior jump
! probabilities for every date.
!
!   ln S_t = x_t + p_t
!   P:  dx = -(c + k x) dt + s_r sigma_x dW_x + J_x dN_x,   c = lambda_x E[J_x]
!       dp = eta dt        + s_r sigma_p dW_p + J_p dN_p,   dW_x dW_p = rho dt
!   Q:  dx = -(phi + k x) dt + sigma_x dW_x* + J_x dN_x
!       dp = mu* dt           + sigma_p dW_p* + J_p dN_p
! N_x, N_p independent Poisson processes with intensities lambda_x,
! lambda_p, the same under P and Q (no jump risk premium, as in the paper).
! Jump sizes: J_p ~ N(m_p, h_p^2); J_x ~ N(m_x, h_x^2) or double
! exponential with P(up) = psi and rate alpha > 1 (Kou 2002), density
! psi alpha e^{-alpha J} (J >= 0), (1 - psi) alpha e^{alpha J} (J < 0).
! s_r is 1 in regime 1 and s > 1 in regime 2 (Markov chain with staying
! probabilities p11, p22 per observation); it scales only the P diffusion
! (a statistical device: prices use sigma).
!
! Jump intensities are bounded by lmax (default 50 a year, one jump every
! five trading days on average; 0 removes the bound). Unbounded, daily fits
! drive both intensities to about 2 a day: the "jumps" become a daily
! variance mixture, outside the one-jump-per-interval approximation.
! Bounds: 0.001 <= k <= 30, sigma_x, sigma_p <= 3, measurement s.d. >= 1 bp
! (without them a seasonal two-factor fit can run off to an infinitely fast
! short-term factor that prices nothing).
! Futures (affine, as in the paper):
!   ln F(t, t + tau) = e^{-k tau} x + p + s(t_del) + C(tau),
!   C = -phi B_k(tau) + mu* tau + 1/2 sigma_x^2 B_2k(tau) + 1/2 sigma_p^2 tau
!       + rho sigma_x sigma_p B_k(tau)
!       + lambda_x int_0^tau (M_x(e^{-k u}) - 1) du + lambda_p tau (M_p(1) - 1),
! B_k(t) = (1 - e^{-k t})/k, M the moment generating function of the jump
! size; the integral by 16-point Gauss-Legendre (exact to rounding for
! these smooth integrands; ssj_test compares the double-exponential case with
! the paper's closed form). s(t_del) an optional delivery-month seasonal
! (one value per delivery month present, summing to zero).
!
! Discrete transition over dt (exact for the diffusion):
!   x_t = e^{-k dt} x + -c B_k(dt) + diffusion + J_x B_x,
!   p_t = p + eta dt + diffusion + J_p B_p,
! diffusion covariance s_r^2 [sigma_x^2 B_2k(dt), rho sigma_x sigma_p B_k(dt);
! ., sigma_p^2 dt], and at most one jump per factor per interval, with
! probability 1 - e^{-lambda dt} (Ball and Torous 1983, as in the paper).
!
! Filter: at each date, for every regime pair (previous, current) and every
! jump branch (no jump, an x jump, a p jump, both), predict from the
! previous regime's collapsed state and update with the date's prices
! (exact Kalman, sequential scalar updates). The double-exponential
! jump is represented by K Gaussians per side (equal-probability bins of the
! exponential, each with its exact mean and variance, so the mixture has the
! jump's exact mean and variance; K = 4). The branches' likelihoods give
! the date's likelihood and the posterior jump probabilities; the
! posterior is collapsed by moments to one Gaussian per regime. With no
! jumps and one regime this is the exact Kalman filter; otherwise the
! collapse is the only approximation (test_ss_jump compares it with a
! particle filter).
module qf_ss_jump
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_schwartz97, only: s97_panel
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    integer, parameter, public :: ssj_none = 0, ssj_gauss = 1, ssj_dexp = 2
    integer, parameter :: kde = 4                       ! Gaussians per side of the double exponential
    real(dp), parameter :: log2pi = 1.8378770664093453_dp, kfloor = 1.0e-3_dp, kmax = 30, smax = 3, mefloor = 1.0e-4_dp

    type, public :: ssj_params
        integer :: xjump = ssj_none, pjump = ssj_none, nreg = 1
        logical :: seasonal = .false.
        logical :: months(12) = .false.
        real(dp) :: k = 1, sx = 0.3_dp, sp = 0.2_dp, rho = 0.3_dp, eta = 0, phi = 0, mus = 0
        real(dp) :: lx = 5, mx = 0, hx = 0.05_dp, psi = 0.5_dp, alpha = 20
        real(dp) :: lp = 5, mp = 0, hp = 0.03_dp
        real(dp) :: s = 2, p11 = 0.99_dp, p22 = 0.95_dp
        real(dp) :: lmax = 50          ! upper bound on lambda_x, lambda_p (a year); 0: none
        real(dp) :: seas(12) = 0
        real(dp), allocatable :: me(:)
    end type ssj_params

    type, public :: ssj_result
        type(ssj_params) :: p
        real(dp) :: loglik = 0
        integer :: iterations = 0
        logical :: converged = .false.
        character(len=8), allocatable :: names(:)
        real(dp), allocatable :: value(:), se(:)
        real(dp), allocatable :: lldate(:)
    end type ssj_result

    public :: ssj_size, ssj_names, ssj_vector, ssj_filter, ssj_loglik, ssj_fit, ssj_log_futures_c
    public :: ssj_months, ssj_simulate, ssj_jump_mgf, ssj_xjump_integral, ssj_dexp_closed
    public :: ssj_to_theta, ssj_from_theta

    ! Gauss-Legendre nodes and weights on [-1, 1], 16 points
    real(dp), parameter :: gl_x(8) = [0.0950125098376374_dp, 0.2816035507792589_dp, 0.4580167776572274_dp, &
        0.6178762444026438_dp, 0.7554044083550030_dp, 0.8656312023878318_dp, 0.9445750230732326_dp, &
        0.9894009349916499_dp]
    real(dp), parameter :: gl_w(8) = [0.1894506104550685_dp, 0.1826034150449236_dp, 0.1691565193950025_dp, &
        0.1495959888165767_dp, 0.1246289712555339_dp, 0.0951585116824928_dp, 0.0622535239386479_dp, &
        0.0271524594117541_dp]

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    pure elemental real(dp) function bk(k, t)
        real(dp), intent(in) :: k, t
        if (abs(k*t) < 1.0e-8_dp) then
            bk = t*(1 - 0.5_dp*k*t)
        else
            bk = -expm1(-k*t)/k
        end if
    contains
        pure elemental real(dp) function expm1(z)
            real(dp), intent(in) :: z
            if (abs(z) < 1.0e-5_dp) then
                expm1 = z*(1 + 0.5_dp*z*(1 + z/3))
            else
                expm1 = exp(z) - 1
            end if
        end function expm1
    end function bk

    ! delivery months present in the panel
    pure function ssj_months(panel) result(mo)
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
    end function ssj_months

    pure integer function nseas(p)
        type(ssj_params), intent(in) :: p
        nseas = 0
        if (p%seasonal) nseas = max(count(p%months) - 1, 0)
    end function nseas

    pure real(dp) function seasonal_value(p, tdel) result(s)
        type(ssj_params), intent(in) :: p
        real(dp), intent(in) :: tdel
        integer :: m
        s = 0
        if (.not. p%seasonal) return
        m = min(12, max(1, int(modulo(tdel, 1.0_dp)*12) + 1))
        s = p%seas(m)
    end function seasonal_value

    ! ---------------------------------------------------------- parameters

    pure integer function ssj_size(p) result(n)
        type(ssj_params), intent(in) :: p
        n = 7 + nseas(p) + size(p%me)
        if (p%xjump /= ssj_none) n = n + 3
        if (p%pjump /= ssj_none) n = n + 3
        if (p%nreg == 2) n = n + 3
    end function ssj_size

    pure function ssj_names(p) result(nm)
        type(ssj_params), intent(in) :: p
        character(len=8), allocatable :: nm(:)
        integer :: i, j, m
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', &
            'Sep', 'Oct', 'Nov', 'Dec']

        allocate(nm(ssj_size(p)))
        nm(1:7) = [character(len=8) :: 'kappa', 'sigma_x', 'sigma_p', 'rho', 'eta', 'phi', 'mu*']
        i = 7
        if (p%xjump == ssj_gauss) then
            nm(i + 1:i + 3) = [character(len=8) :: 'lambda_x', 'm_x', 'h_x']
            i = i + 3
        else if (p%xjump == ssj_dexp) then
            nm(i + 1:i + 3) = [character(len=8) :: 'lambda_x', 'psi', 'alpha']
            i = i + 3
        end if
        if (p%pjump /= ssj_none) then
            nm(i + 1:i + 3) = [character(len=8) :: 'lambda_p', 'm_p', 'h_p']
            i = i + 3
        end if
        if (p%nreg == 2) then
            nm(i + 1:i + 3) = [character(len=8) :: 's_high', 'p11', 'p22']
            i = i + 3
        end if
        j = 0
        do m = 1, 12
            if (j >= nseas(p)) exit
            if (p%months(m)) then
                j = j + 1
                i = i + 1
                nm(i) = 's_'//mon(m)
            end if
        end do
        do j = 1, size(p%me)
            i = i + 1
            write(nm(i), '(a,i0)') 'me_', j
        end do
    end function ssj_names

    pure function ssj_vector(p) result(v)
        type(ssj_params), intent(in) :: p
        real(dp), allocatable :: v(:)
        integer :: i, j, m

        allocate(v(ssj_size(p)))
        v(1:7) = [p%k, p%sx, p%sp, p%rho, p%eta, p%phi, p%mus]
        i = 7
        if (p%xjump == ssj_gauss) then
            v(i + 1:i + 3) = [p%lx, p%mx, p%hx]
            i = i + 3
        else if (p%xjump == ssj_dexp) then
            v(i + 1:i + 3) = [p%lx, p%psi, p%alpha]
            i = i + 3
        end if
        if (p%pjump /= ssj_none) then
            v(i + 1:i + 3) = [p%lp, p%mp, p%hp]
            i = i + 3
        end if
        if (p%nreg == 2) then
            v(i + 1:i + 3) = [p%s, p%p11, p%p22]
            i = i + 3
        end if
        j = 0
        do m = 1, 12
            if (j >= nseas(p)) exit
            if (p%months(m)) then
                j = j + 1
                i = i + 1
                v(i) = p%seas(m)
            end if
        end do
        v(i + 1:) = p%me
    end function ssj_vector

    pure real(dp) function logit(u)
        real(dp), intent(in) :: u
        logit = log(u/(1 - u))
    end function logit

    pure real(dp) function expit(z)
        real(dp), intent(in) :: z
        expit = 1/(1 + exp(-max(min(z, 700.0_dp), -700.0_dp)))
    end function expit

    pure elemental real(dp) function sexp(z)
        real(dp), intent(in) :: z
        sexp = exp(max(min(z, 700.0_dp), -700.0_dp))
    end function sexp

    ! unconstrained coordinates
    pure function ssj_to_theta(p) result(th)
        type(ssj_params), intent(in) :: p
        real(dp), allocatable :: th(:)
        integer :: i, j, m

        allocate(th(ssj_size(p)))
        th(1) = logit(min(max((p%k - kfloor)/(kmax - kfloor), 1.0e-10_dp), 1 - 1.0e-10_dp))
        th(2) = logit(min(p%sx/smax, 1 - 1.0e-10_dp))
        th(3) = logit(min(p%sp/smax, 1 - 1.0e-10_dp))
        th(4) = atanh(p%rho/0.999_dp)
        th(5:7) = [p%eta, p%phi, p%mus]
        i = 7
        if (p%xjump == ssj_gauss) then
            th(i + 1:i + 3) = [lam_theta(p%lx, p%lmax), p%mx, log(p%hx)]
            i = i + 3
        else if (p%xjump == ssj_dexp) then
            th(i + 1:i + 3) = [lam_theta(p%lx, p%lmax), logit(p%psi), log(p%alpha - 1)]
            i = i + 3
        end if
        if (p%pjump /= ssj_none) then
            th(i + 1:i + 3) = [lam_theta(p%lp, p%lmax), p%mp, log(p%hp)]
            i = i + 3
        end if
        if (p%nreg == 2) then
            th(i + 1:i + 3) = [log(p%s - 1), logit(p%p11), logit(p%p22)]
            i = i + 3
        end if
        j = 0
        do m = 1, 12
            if (j >= nseas(p)) exit
            if (p%months(m)) then
                j = j + 1
                i = i + 1
                th(i) = p%seas(m)
            end if
        end do
        th(i + 1:) = log(max(p%me - mefloor, 1.0e-10_dp))
    end function ssj_to_theta

    ! jump intensity <-> unconstrained coordinate, bounded by lmax if > 0
    pure real(dp) function lam_theta(l, lmax) result(t)
        real(dp), intent(in) :: l, lmax
        if (lmax > 0) then
            t = logit(min(max(l/lmax, 1.0e-10_dp), 1 - 1.0e-10_dp))
        else
            t = log(l)
        end if
    end function lam_theta

    pure real(dp) function theta_lam(t, lmax) result(l)
        real(dp), intent(in) :: t, lmax
        if (lmax > 0) then
            l = lmax*expit(t)
        else
            l = sexp(t)
        end if
    end function theta_lam

    pure function ssj_from_theta(tmpl, th) result(p)
        type(ssj_params), intent(in) :: tmpl
        real(dp), intent(in) :: th(:)
        type(ssj_params) :: p
        integer :: i, j, m, last

        p = tmpl
        p%k = kfloor + (kmax - kfloor)*expit(th(1))
        p%sx = smax*expit(th(2))
        p%sp = smax*expit(th(3))
        p%rho = 0.999_dp*tanh(th(4))
        p%eta = th(5)
        p%phi = th(6)
        p%mus = th(7)
        i = 7
        if (p%xjump == ssj_gauss) then
            p%lx = theta_lam(th(i + 1), p%lmax)
            p%mx = th(i + 2)
            p%hx = sexp(th(i + 3))
            i = i + 3
        else if (p%xjump == ssj_dexp) then
            p%lx = theta_lam(th(i + 1), p%lmax)
            p%psi = expit(th(i + 2))
            p%alpha = 1 + sexp(th(i + 3))
            i = i + 3
        end if
        if (p%pjump /= ssj_none) then
            p%lp = theta_lam(th(i + 1), p%lmax)
            p%mp = th(i + 2)
            p%hp = sexp(th(i + 3))
            i = i + 3
        end if
        if (p%nreg == 2) then
            p%s = 1 + sexp(th(i + 1))
            p%p11 = expit(th(i + 2))
            p%p22 = expit(th(i + 3))
            i = i + 3
        end if
        p%seas = 0
        if (p%seasonal) then
            j = 0
            last = 0
            do m = 1, 12
                if (.not. p%months(m)) cycle
                if (j < nseas(p)) then
                    j = j + 1
                    i = i + 1
                    p%seas(m) = th(i)
                else
                    last = m
                end if
            end do
            if (last > 0) p%seas(last) = -sum(p%seas)
        end if
        p%me = mefloor + sexp(th(i + 1:))
    end function ssj_from_theta

    ! ------------------------------------------------------------- pricing

    ! moment generating function E[e^{u J}] of a jump size
    pure real(dp) function ssj_jump_mgf(kind, u, m, h, psi, alpha) result(g)
        integer, intent(in) :: kind
        real(dp), intent(in) :: u, m, h, psi, alpha
        select case (kind)
        case (ssj_gauss)
            g = exp(m*u + 0.5_dp*h*h*u*u)
        case (ssj_dexp)
            g = psi*alpha/(alpha - u) + (1 - psi)*alpha/(alpha + u)
        case default
            g = 1
        end select
    end function ssj_jump_mgf

    ! int_0^tau (M_x(e^{-k u}) - 1) du by Gauss-Legendre
    pure real(dp) function ssj_xjump_integral(p, tau) result(s)
        type(ssj_params), intent(in) :: p
        real(dp), intent(in) :: tau
        integer :: i
        real(dp) :: u1, u2, half

        s = 0
        if (p%xjump == ssj_none .or. tau <= 0) return
        half = 0.5_dp*tau
        do i = 1, 8
            u1 = half*(1 - gl_x(i))
            u2 = half*(1 + gl_x(i))
            s = s + gl_w(i)*(ssj_jump_mgf(p%xjump, exp(-p%k*u1), p%mx, p%hx, p%psi, p%alpha) - 1 &
                + ssj_jump_mgf(p%xjump, exp(-p%k*u2), p%mx, p%hx, p%psi, p%alpha) - 1)
        end do
        s = s*half
    end function ssj_xjump_integral

    ! the paper's closed form of the double-exponential integral (eq. 38)
    pure real(dp) function ssj_dexp_closed(k, tau, psi, alpha) result(s)
        real(dp), intent(in) :: k, tau, psi, alpha
        s = -tau + psi/k*log((alpha*exp(k*tau) - 1)/(alpha - 1)) + (1 - psi)/k*log((alpha*exp(k*tau) + 1)/(alpha + 1))
    end function ssj_dexp_closed

    ! C(tau) plus the seasonal: ln F = e^{-k tau} x + p + ssj_log_futures_c
    pure real(dp) function ssj_log_futures_c(p, tau, tdel) result(c)
        type(ssj_params), intent(in) :: p
        real(dp), intent(in) :: tau, tdel
        c = -p%phi*bk(p%k, tau) + p%mus*tau + 0.5_dp*p%sx**2*bk(2*p%k, tau) + 0.5_dp*p%sp**2*tau &
            + p%rho*p%sx*p%sp*bk(p%k, tau) + seasonal_value(p, tdel)
        if (p%xjump /= ssj_none) c = c + p%lx*ssj_xjump_integral(p, tau)
        if (p%pjump /= ssj_none) c = c + p%lp*tau*(ssj_jump_mgf(p%pjump, 1.0_dp, p%mp, p%hp, p%psi, p%alpha) - 1)
    end function ssj_log_futures_c

    ! Gaussian components of a jump-size distribution: weights, means, variances
    pure subroutine components(kind, m, h, psi, alpha, nc, w, cm, cv)
        integer, intent(in) :: kind
        real(dp), intent(in) :: m, h, psi, alpha
        integer, intent(out) :: nc
        real(dp), intent(out) :: w(:), cm(:), cv(:)
        real(dp) :: a, b, ea, eb, m1, m2, pr
        integer :: i

        select case (kind)
        case (ssj_gauss)
            nc = 1
            w(1) = 1
            cm(1) = m
            cv(1) = h*h
        case (ssj_dexp)
            nc = 2*kde
            pr = 1.0_dp/kde
            do i = 1, kde
                a = -log(1 - real(i - 1, dp)/kde)
                ea = exp(-a)
                if (i < kde) then
                    b = -log(1 - real(i, dp)/kde)
                    eb = exp(-b)
                    m1 = ((a + 1)*ea - (b + 1)*eb)/pr
                    m2 = ((a*a + 2*a + 2)*ea - (b*b + 2*b + 2)*eb)/pr
                else
                    m1 = (a + 1)*ea/pr
                    m2 = (a*a + 2*a + 2)*ea/pr
                end if
                w(i) = psi*pr
                cm(i) = m1/alpha
                cv(i) = (m2 - m1*m1)/alpha**2
                w(kde + i) = (1 - psi)*pr
                cm(kde + i) = -m1/alpha
                cv(kde + i) = cv(i)
            end do
        case default
            nc = 0
        end select
    end subroutine components

    ! -------------------------------------------------------------- filter

    pure logical function valid(p)
        type(ssj_params), intent(in) :: p
        valid = p%k > 0 .and. p%sx > 0 .and. p%sp > 0 .and. abs(p%rho) < 1 .and. all(p%me > 0)
        if (p%xjump == ssj_dexp) valid = valid .and. p%alpha > 1
    end function valid

    ! sequential scalar Kalman update of the 2-state (x, p); y NaN skipped
    pure subroutine update(a, pc, y, d, z, h, ll, good)
        real(dp), intent(inout) :: a(2), pc(3)       ! P11, P12, P22
        real(dp), intent(in) :: y(:), d(:), z(:), h(:)
        real(dp), intent(out) :: ll
        logical, intent(out) :: good
        real(dp) :: v, pz1, pz2, f, k1, k2
        integer :: j

        ll = 0
        good = .true.
        do j = 1, size(y)
            if (ieee_is_nan(y(j))) cycle
            v = y(j) - d(j) - z(j)*a(1) - a(2)
            pz1 = pc(1)*z(j) + pc(2)
            pz2 = pc(2)*z(j) + pc(3)
            f = z(j)*pz1 + pz2 + h(j)
            if (.not. (f > 0)) then
                good = .false.
                return
            end if
            k1 = pz1/f
            k2 = pz2/f
            a(1) = a(1) + k1*v
            a(2) = a(2) + k2*v
            pc(1) = pc(1) - k1*pz1
            pc(2) = pc(2) - k1*pz2
            pc(3) = pc(3) - k2*pz2
            ll = ll - 0.5_dp*(log2pi + log(f) + v*v/f)
        end do
    end subroutine update

    ! use(j) false holds tenor j out. ll(i) date i's log-likelihood (0 for
    ! the first). Optional: jx(i), jp(i) posterior probabilities of an x and
    ! a p jump on date i; preg(i) of the high-volatility regime; state(:, i)
    ! the filtered (x, p) (mixture mean).
    subroutine ssj_filter(p, panel, use, ll, ok, jx, jp, preg, state)
        type(ssj_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: jx(:), jp(:), preg(:), state(:, :)
        integer, parameter :: maxc = 2*kde
        integer :: ncx, ncp, nr, i, j, r0, r1, ix, ip, nt, it
        real(dp) :: wx(maxc), cmx(maxc), cvx(maxc), wp(maxc), cmp(maxc), cvp(maxc)
        real(dp) :: a(2, 2), pc(3, 2), pr(2), tr(2, 2), sc(2), y(panel%m), d(panel%m), z(panel%m), h(panel%m)
        real(dp) :: dt, ek, cx, q(3), px_, pp_, bw, lw, llb, an(2), pn(3), ap(2), ppd(3), mx_, wtot, mmax
        real(dp), allocatable :: tlw(:), ta(:, :), tp(:, :)
        integer, allocatable :: treg(:), tjx(:), tjp(:)
        real(dp) :: w, apost(2, 2), ppost(3, 2), prn(2), dx_, dp_
        logical :: good

        ll = 0
        ok = valid(p)
        if (.not. ok) return
        ncx = 0
        ncp = 0
        if (p%xjump /= ssj_none) call components(p%xjump, p%mx, p%hx, p%psi, p%alpha, ncx, wx, cmx, cvx)
        if (p%pjump /= ssj_none) call components(p%pjump, p%mp, p%hp, p%psi, p%alpha, ncp, wp, cmp, cvp)
        nr = p%nreg
        sc = [1.0_dp, p%s]
        tr = reshape([p%p11, 1 - p%p22, 1 - p%p11, p%p22], [2, 2])    ! tr(from, to)
        nt = nr*nr*(1 + ncx)*(1 + ncp)
        allocate(tlw(nt), ta(2, nt), tp(3, nt), treg(nt), tjx(nt), tjp(nt))
        h = p%me**2
        cx = 0
        if (p%xjump /= ssj_none) cx = p%lx*sum(wx(1:ncx)*cmx(1:ncx))
        ! first date: diffuse p, stationary x
        j = findloc(.not. ieee_is_nan(panel%y(1, :)), .true., 1)
        do r1 = 1, nr
            a(:, r1) = [0.0_dp, panel%y(1, j) - ssj_log_futures_c(p, panel%tau(1, j), panel%tdel(1, j))]
            pc(:, r1) = [p%sx**2/(2*p%k) + 0.01_dp, 0.0_dp, 1.0_dp]
        end do
        if (nr == 2) then
            pr = [1 - p%p22, 1 - p%p11]/(2 - p%p11 - p%p22)
        else
            pr = [1.0_dp, 0.0_dp]
        end if
        do i = 1, panel%n
            do j = 1, panel%m
                y(j) = panel%y(i, j)
                if (ieee_is_nan(y(j)) .or. .not. use(j)) then
                    y(j) = nan()
                    d(j) = 0
                    z(j) = 0
                else
                    d(j) = ssj_log_futures_c(p, panel%tau(i, j), panel%tdel(i, j))
                    z(j) = exp(-p%k*panel%tau(i, j))
                end if
            end do
            if (i == 1) then
                do r1 = 1, nr
                    call update(a(:, r1), pc(:, r1), y, d, z, h, llb, good)
                    if (.not. good) then
                        ok = .false.
                        return
                    end if
                end do
                if (present(jx)) jx(1) = 0
                if (present(jp)) jp(1) = 0
                if (present(preg)) preg(1) = pr(min(2, nr))*merge(1, 0, nr == 2)
                if (present(state)) state(:, 1) = matmul(a(:, 1:nr), pr(1:nr))
                cycle
            end if
            dt = panel%t(i) - panel%t(i - 1)
            ek = exp(-p%k*dt)
            q = [p%sx**2*bk(2*p%k, dt), p%rho*p%sx*p%sp*bk(p%k, dt), p%sp**2*dt]
            px_ = 0
            pp_ = 0
            if (ncx > 0) px_ = -expm1_(-p%lx*dt)
            if (ncp > 0) pp_ = -expm1_(-p%lp*dt)
            it = 0
            do r1 = 1, nr
                do r0 = 1, nr
                    if (nr == 2) then
                        if (pr(r0) <= 0) cycle
                    end if
                    ! predicted state from regime r0, diffusion scaled for regime r1
                    ap = [ek*a(1, r0) - cx*bk(p%k, dt), a(2, r0) + p%eta*dt]
                    ppd = [ek*ek*pc(1, r0), ek*pc(2, r0), pc(3, r0)] + sc(r1)**2*q
                    do ix = 0, ncx
                        do ip = 0, ncp
                            bw = 1
                            an = ap
                            pn = ppd
                            if (ncx > 0) then
                                if (ix == 0) then
                                    bw = bw*(1 - px_)
                                else
                                    bw = bw*px_*wx(ix)
                                    an(1) = an(1) + cmx(ix)
                                    pn(1) = pn(1) + cvx(ix)
                                end if
                            end if
                            if (ncp > 0) then
                                if (ip == 0) then
                                    bw = bw*(1 - pp_)
                                else
                                    bw = bw*pp_*wp(ip)
                                    an(2) = an(2) + cmp(ip)
                                    pn(3) = pn(3) + cvp(ip)
                                end if
                            end if
                            if (bw <= 0) cycle
                            call update(an, pn, y, d, z, h, llb, good)
                            if (.not. good) then
                                ok = .false.
                                ll = 0
                                return
                            end if
                            lw = log(bw) + llb
                            if (nr == 2) lw = lw + log(pr(r0)) + log(tr(r0, r1))
                            it = it + 1
                            tlw(it) = lw
                            ta(:, it) = an
                            tp(:, it) = pn
                            treg(it) = r1
                            tjx(it) = ix
                            tjp(it) = ip
                        end do
                    end do
                end do
            end do
            mmax = maxval(tlw(1:it))
            wtot = sum(exp(tlw(1:it) - mmax))
            ll(i) = mmax + log(wtot)
            if (ll(i) /= ll(i)) then
                ok = .false.
                ll = 0
                return
            end if
            apost = 0
            ppost = 0
            prn = 0
            mx_ = 0
            dx_ = 0
            dp_ = 0
            do j = 1, it
                w = exp(tlw(j) - mmax)/wtot
                r1 = treg(j)
                prn(r1) = prn(r1) + w
                apost(:, r1) = apost(:, r1) + w*ta(:, j)
                if (tjx(j) > 0) dx_ = dx_ + w
                if (tjp(j) > 0) dp_ = dp_ + w
            end do
            do r1 = 1, nr
                if (prn(r1) > 1.0e-300_dp) then
                    apost(:, r1) = apost(:, r1)/prn(r1)
                else
                    apost(:, r1) = matmul(apost(:, 1:nr), [(1.0_dp, j = 1, nr)])
                end if
            end do
            do j = 1, it
                w = exp(tlw(j) - mmax)/wtot
                r1 = treg(j)
                an = ta(:, j) - apost(:, r1)
                ppost(:, r1) = ppost(:, r1) + w*(tp(:, j) + [an(1)*an(1), an(1)*an(2), an(2)*an(2)])
            end do
            do r1 = 1, nr
                if (prn(r1) > 1.0e-300_dp) then
                    pc(:, r1) = ppost(:, r1)/prn(r1)
                    a(:, r1) = apost(:, r1)
                    pr(r1) = prn(r1)
                else
                    pr(r1) = 0
                end if
            end do
            if (nr == 2) then
                ! keep a regime alive with negligible probability
                if (pr(1) == 0) then
                    a(:, 1) = a(:, 2)
                    pc(:, 1) = pc(:, 2)
                    pr(1) = 1.0e-300_dp
                end if
                if (pr(2) == 0) then
                    a(:, 2) = a(:, 1)
                    pc(:, 2) = pc(:, 1)
                    pr(2) = 1.0e-300_dp
                end if
            end if
            if (present(jx)) jx(i) = dx_
            if (present(jp)) jp(i) = dp_
            if (present(preg)) preg(i) = merge(pr(2), 0.0_dp, nr == 2)
            if (present(state)) state(:, i) = matmul(a(:, 1:nr), pr(1:nr))/sum(pr(1:nr))
        end do
    contains
        pure real(dp) function expm1_(zz)
            real(dp), intent(in) :: zz
            if (abs(zz) < 1.0e-5_dp) then
                expm1_ = zz*(1 + 0.5_dp*zz)
            else
                expm1_ = exp(zz) - 1
            end if
        end function expm1_
    end subroutine ssj_filter

    real(dp) function ssj_loglik(p, panel, use) result(l)
        type(ssj_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp) :: ll(panel%n)
        logical :: ok

        call ssj_filter(p, panel, use, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function ssj_loglik

    ! ----------------------------------------------------------------- fit

    ! maximum likelihood from each start (same specification), keeping the
    ! best; sandwich standard errors from per-date scores
    subroutine ssj_fit(panel, starts, use, res, max_iter, no_se)
        type(s97_panel), intent(in) :: panel
        type(ssj_params), intent(in) :: starts(:)
        logical, intent(in) :: use(:)
        type(ssj_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        logical, intent(in), optional :: no_se
        real(dp), allocatable :: v(:)
        real(dp) :: f, fbest
        integer :: k, it, limit
        logical :: conv, ok
        type(ssj_params) :: tmpl

        limit = 2000
        if (present(max_iter)) limit = max_iter
        fbest = huge(1.0_dp)
        res%p = starts(1)
        do k = 1, size(starts)
            tmpl = starts(k)
            if (ssj_loglik(tmpl, panel, use) <= -huge(1.0_dp)) cycle
            v = ssj_to_theta(tmpl)
            call bfgs_minimize_fd(objective, v, limit, 1.0e-5_dp, f, it, conv, h_fd=1.0e-6_dp)
            if (f < fbest) then
                fbest = f
                res%iterations = it
                res%converged = conv
                res%p = ssj_from_theta(tmpl, v)
            end if
        end do
        res%names = ssj_names(res%p)
        res%value = ssj_vector(res%p)
        allocate(res%lldate(panel%n))
        call ssj_filter(res%p, panel, use, res%lldate, ok)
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

            l = ssj_loglik(ssj_from_theta(tmpl, vv), panel, use)
            ff = merge(huge(1.0_dp)/4, -l/panel%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine ssj_fit

    subroutine standard_errors(panel, use, res)
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        type(ssj_result), intent(inout) :: res
        real(dp), allocatable :: th(:), tp(:), tm(:), hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: f0, fpp, fpm, fmp, fmm, lp(panel%n), lm(panel%n)
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k
        logical :: ok

        th = ssj_to_theta(res%p)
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
            jac(:, i) = (ssj_vector(ssj_from_theta(res%p, tp)) - ssj_vector(ssj_from_theta(res%p, tm)))/(2*hd)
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
            l = ssj_loglik(ssj_from_theta(res%p, t), panel, use)
        end function ll_at

        subroutine per_date(t, l)
            real(dp), intent(in) :: t(:)
            real(dp), intent(out) :: l(:)
            logical :: good
            call ssj_filter(ssj_from_theta(res%p, t), panel, use, l, good)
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

    ! ----------------------------------------------------------- simulation

    ! Simulate the model under P on the panel's dates and maturities (panel%t,
    ! panel%tau, panel%tdel given; panel%y is overwritten), with exact
    ! jump sizes; jxo(i), jpo(i) are the simulated jumps (0 if none) and
    ! state(:, i) the factors. Uses random_number.
    subroutine ssj_simulate(p, panel, x0, p0, jxo, jpo, state)
        type(ssj_params), intent(in) :: p
        type(s97_panel), intent(inout) :: panel
        real(dp), intent(in) :: x0, p0
        real(dp), intent(out) :: jxo(:), jpo(:), state(:, :)
        real(dp) :: x, pp, dt, ek, q(3), l11, l21, l22, e1, e2, u, cx, sr
        integer :: i, j, reg

        x = x0
        pp = p0
        reg = 1
        cx = 0
        if (p%xjump == ssj_gauss) cx = p%lx*p%mx
        if (p%xjump == ssj_dexp) cx = p%lx*(2*p%psi - 1)/p%alpha
        jxo = 0
        jpo = 0
        do i = 1, panel%n
            if (i > 1) then
                if (p%nreg == 2) then
                    call random_number(u)
                    if (reg == 1 .and. u > p%p11) then
                        reg = 2
                    else if (reg == 2 .and. u > p%p22) then
                        reg = 1
                    end if
                end if
                sr = merge(1.0_dp, p%s, reg == 1)
                dt = panel%t(i) - panel%t(i - 1)
                ek = exp(-p%k*dt)
                q = sr**2*[p%sx**2*bk(2*p%k, dt), p%rho*p%sx*p%sp*bk(p%k, dt), p%sp**2*dt]
                l11 = sqrt(q(1))
                l21 = q(2)/l11
                l22 = sqrt(max(q(3) - l21**2, 0.0_dp))
                e1 = gauss()
                e2 = gauss()
                x = ek*x - cx*bk(p%k, dt) + l11*e1
                pp = pp + p%eta*dt + l21*e1 + l22*e2
                if (p%xjump /= ssj_none) then
                    call random_number(u)
                    if (u < 1 - exp(-p%lx*dt)) then
                        if (p%xjump == ssj_gauss) then
                            jxo(i) = p%mx + p%hx*gauss()
                        else
                            call random_number(u)
                            e1 = -log(1 - rnd())/p%alpha
                            jxo(i) = merge(e1, -e1, u < p%psi)
                        end if
                        x = x + jxo(i)
                    end if
                end if
                if (p%pjump /= ssj_none) then
                    call random_number(u)
                    if (u < 1 - exp(-p%lp*dt)) then
                        jpo(i) = p%mp + p%hp*gauss()
                        pp = pp + jpo(i)
                    end if
                end if
            end if
            state(:, i) = [x, pp]
            do j = 1, panel%m
                panel%y(i, j) = exp(-p%k*panel%tau(i, j))*x + pp + ssj_log_futures_c(p, panel%tau(i, j), &
                    panel%tdel(i, j)) + p%me(j)*gauss()
            end do
        end do
    contains
        real(dp) function rnd()
            call random_number(rnd)
        end function rnd
        real(dp) function gauss()
            real(dp) :: u1, u2
            call random_number(u1)
            call random_number(u2)
            gauss = sqrt(-2*log(1 - u1))*cos(6.283185307179586_dp*u2)
        end function gauss
    end subroutine ssj_simulate

end module qf_ss_jump

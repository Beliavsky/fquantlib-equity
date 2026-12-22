! The three commodity price models of Schwartz (1997), "The stochastic
! behavior of commodity prices: implications for valuation and hedging",
! Journal of Finance 52(3), estimated by Kalman filter from a panel of log
! futures prices, with an optional deterministic seasonal in the delivery
! month (Sorensen 2002).
!
! Model 1 (one factor), X = ln S:
!   dX = kappa (alpha - X) dt + sigma dz                    (P)
!   ln F(T) = e^{-kappa T} X + (1 - e^{-kappa T}) alpha* + sigma^2/(4 kappa) (1 - e^{-2 kappa T}),
!   alpha* = alpha - lambda/kappa.
! Model 2 (Gibson-Schwartz, spot and convenience yield delta):
!   dS/S = (mu - delta) dt + sigma1 dz1,  d delta = kappa (alpha - delta) dt + sigma2 dz2,  dz1 dz2 = rho dt
!   under Q: mu -> r, alpha -> alpha^ = alpha - lambda/kappa; r constant.
! Model 3: model 2 plus a Vasicek short rate under Q,
!   dr = a (m* - r) dt + sigma3 dz3, correlations rho13 (S, r), rho23 (delta, r).
! For models 2 and 3, with B_k(T) = (1 - e^{-k T})/k, J_k = int_0^T B_k,
! I_kl = int_0^T B_k B_l (Gaussian moments of int delta and int r):
!   ln F(T) = X - delta B_kappa + (m* - alpha^) T + (r - m*) B_a + alpha^ B_kappa
!             + 1/2 [sigma2^2 I_kk + sigma3^2 I_aa + 2 rho13 sigma1 sigma3 J_a
!                    - 2 rho sigma1 sigma2 J_k - 2 rho23 sigma2 sigma3 I_ka];
! model 2 is the case sigma3 = 0, r = m* = the constant rate, and reproduces
! Schwartz's A(T). The futures price is the Q expectation of S_T.
! Seasonal: ln F gains s(t_del) = sum_k c_k cos(2 pi k t_del) + d_k sin(2 pi k t_del),
! t_del the middle of the delivery month in years; X is then the
! deseasonalized log spot.
!
! State-space form: the state is X (model 1) or (X, delta) (models 2, 3),
! whose P dynamics do not involve r; the transitions over the actual gap
! between dates are the exact Gaussian ones. The measurement is ln F of
! each contract plus independent N(0, me_i^2) noise, one me per tenor; in
! model 3 the observed short rate enters the intercept. a, m* and sigma3
! are held (a separate Vasicek fit), as are rho13 and rho23. The filter
! starts from a loose prior and the first date's likelihood is not counted.
! kappa >= 1e-4 and me >= 1e-5 (smooth floors in the search).
! Maximum likelihood by BFGS with finite differences on the mean
! log-likelihood; standard errors from the Hessian and the sandwich of
! per-date scores.
module qf_schwartz97
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_kalman, only: kalman_predict, kalman_update
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    integer, parameter, public :: s97_max_harmonics = 3
    real(dp), parameter :: twopi = 6.283185307179586477_dp
    ! kappa and the measurement s.d. are floor + exp(theta) in the search,
    ! so they can approach the floor smoothly (two tenors of a two-factor
    ! fit are often priced almost exactly: me -> floor)
    real(dp), parameter, public :: s97_kappa_floor = 1.0e-4_dp, s97_me_floor = 1.0e-5_dp
    real(dp), parameter :: kappa_floor = s97_kappa_floor, me_floor = s97_me_floor

    type, public :: s97_panel
        integer :: n = 0, m = 0
        character(len=10), allocatable :: date(:)
        real(dp), allocatable :: t(:), r(:)            ! decimal years; short rate (NaN if none)
        real(dp), allocatable :: tau(:, :), tdel(:, :) ! (n, m) years to last trade; delivery time
        real(dp), allocatable :: y(:, :)               ! (n, m) log futures price, NaN = missing
    end type s97_panel

    type, public :: s97_params
        integer :: model = 2, nharm = 0
        real(dp) :: mu = 0.1_dp, kappa = 1, alpha = 0.05_dp, sigma1 = 0.35_dp, sigma2 = 0.4_dp, &
            rho = 0.7_dp, lambda = 0
        real(dp) :: rate = 0.05_dp                     ! model 2's constant rate
        real(dp) :: a_r = 0.2_dp, m_r = 0.05_dp, sigma3 = 0.01_dp, rho13 = 0, rho23 = 0  ! model 3
        real(dp) :: seas(2*s97_max_harmonics) = 0
        real(dp), allocatable :: me(:)
    end type s97_params

    type, public :: s97_result
        type(s97_params) :: p
        real(dp) :: loglik = 0
        integer :: nvalues = 0, iterations = 0
        logical :: converged = .false.
        character(len=8), allocatable :: names(:)
        logical, allocatable :: free(:)
        real(dp), allocatable :: value(:), se(:), se_naive(:)
    end type s97_result

    public :: s97_read_panel, s97_size, s97_names, s97_vector, s97_from_vector
    public :: s97_measurement, s97_transition, s97_log_futures, s97_seasonal
    public :: s97_filter, s97_loglik, s97_fit, s97_vasicek_fit, s97_rate_correlations
    public :: s97_b, s97_j, s97_i

contains

    ! ---------------------------------------------------------------- helpers

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    ! B_k(T) = (1 - e^{-kT})/k
    pure elemental real(dp) function s97_b(k, t) result(b)
        real(dp), intent(in) :: k, t
        real(dp) :: x

        x = k*t
        if (abs(x) < 1.0e-3_dp) then
            b = t*(1 - x/2 + x*x/6 - x**3/24 + x**4/120)
        else
            b = -(exp(-x) - 1)/k
        end if
    end function s97_b

    ! J_k(T) = int_0^T B_k(v) dv
    pure elemental real(dp) function s97_j(k, t) result(j)
        real(dp), intent(in) :: k, t
        real(dp) :: term
        integer :: i

        if (abs(k*t) < 0.1_dp) then
            j = 0
            term = t*t/2              ! i = 1: T^2/2!
            do i = 1, 14
                j = j + term
                term = -term*k*t/(i + 2)
            end do
        else
            j = (t - s97_b(k, t))/k
        end if
    end function s97_j

    ! I_kl(T) = int_0^T B_k(v) B_l(v) dv
    pure elemental real(dp) function s97_i(k, l, t) result(s)
        real(dp), intent(in) :: k, l, t
        real(dp) :: ci(12), cj(12), f
        integer :: i, j

        if (abs((k + l)*t) < 0.1_dp) then
            ! B_k(v) = sum_i (-k)^{i-1} v^i / i!
            f = 1
            do i = 1, 12
                f = f*i
                ci(i) = (-k*t)**(i - 1)/f
                cj(i) = (-l*t)**(i - 1)/f
            end do
            s = 0
            do i = 1, 12
                do j = 1, 12
                    s = s + ci(i)*cj(j)/(i + j + 1)
                end do
            end do
            s = s*t**3
        else
            s = (t - s97_b(k, t) - s97_b(l, t) + s97_b(k + l, t))/(k*l)
        end if
    end function s97_i

    pure integer function nstate(model)
        integer, intent(in) :: model

        nstate = merge(1, 2, model == 1)
    end function nstate

    ! ------------------------------------------------------ parameter vectors

    ! Number of estimated values: model 1: kappa alpha sigma lambda; models 2
    ! and 3: mu kappa alpha sigma1 sigma2 rho lambda; then 2 nharm seasonal
    ! coefficients and m measurement standard deviations.
    pure integer function s97_size(model, nharm, m) result(n)
        integer, intent(in) :: model, nharm, m

        n = merge(4, 7, model == 1) + 2*nharm + m
    end function s97_size

    pure function s97_names(model, nharm, m) result(nm)
        integer, intent(in) :: model, nharm, m
        character(len=8) :: nm(s97_size(model, nharm, m))
        integer :: k, i

        if (model == 1) then
            nm(1:4) = [character(len=8) :: 'kappa', 'alpha', 'sigma', 'lambda']
            k = 4
        else
            nm(1:7) = [character(len=8) :: 'mu', 'kappa', 'alpha', 'sigma1', 'sigma2', 'rho', 'lambda']
            k = 7
        end if
        do i = 1, nharm
            write(nm(k + 2*i - 1), '(a,i0)') 'cos', i
            write(nm(k + 2*i), '(a,i0)') 'sin', i
        end do
        k = k + 2*nharm
        do i = 1, m
            write(nm(k + i), '(a,i0)') 'me', i
        end do
    end function s97_names

    pure function s97_vector(p) result(v)
        type(s97_params), intent(in) :: p
        real(dp), allocatable :: v(:)
        integer :: k

        if (p%model == 1) then
            v = [p%kappa, p%alpha, p%sigma1, p%lambda]
        else
            v = [p%mu, p%kappa, p%alpha, p%sigma1, p%sigma2, p%rho, p%lambda]
        end if
        k = 2*p%nharm
        v = [v, p%seas(1:k), p%me]
    end function s97_vector

    ! The values of v replace those of template; the held fields are kept.
    pure function s97_from_vector(template, v) result(p)
        type(s97_params), intent(in) :: template
        real(dp), intent(in) :: v(:)
        type(s97_params) :: p
        integer :: k

        p = template
        if (p%model == 1) then
            p%kappa = v(1)
            p%alpha = v(2)
            p%sigma1 = v(3)
            p%lambda = v(4)
            k = 4
        else
            p%mu = v(1)
            p%kappa = v(2)
            p%alpha = v(3)
            p%sigma1 = v(4)
            p%sigma2 = v(5)
            p%rho = v(6)
            p%lambda = v(7)
            k = 7
        end if
        p%seas = 0
        p%seas(1:2*p%nharm) = v(k + 1:k + 2*p%nharm)
        k = k + 2*p%nharm
        p%me = v(k + 1:)
    end function s97_from_vector

    ! transformed scale: logs of kappa, sigmas and me, atanh of rho
    pure function to_theta(p) result(th)
        type(s97_params), intent(in) :: p
        real(dp), allocatable :: th(:)
        integer :: k

        th = s97_vector(p)
        if (p%model == 1) then
            th(1) = log(max(th(1) - kappa_floor, tiny(1.0_dp)))
            th(3) = log(th(3))
            k = 4
        else
            th(2) = log(max(th(2) - kappa_floor, tiny(1.0_dp)))
            th(4) = log(th(4))
            th(5) = log(th(5))
            th(6) = atanh(th(6))
            k = 7
        end if
        k = k + 2*p%nharm
        th(k + 1:) = log(max(th(k + 1:) - me_floor, tiny(1.0_dp)))
    end function to_theta

    pure function from_theta(template, th) result(p)
        type(s97_params), intent(in) :: template
        real(dp), intent(in) :: th(:)
        type(s97_params) :: p
        real(dp) :: v(size(th))
        integer :: k

        v = th
        if (template%model == 1) then
            v(1) = kappa_floor + exp(v(1))
            v(3) = exp(v(3))
            k = 4
        else
            v(2) = kappa_floor + exp(v(2))
            v(4) = exp(v(4))
            v(5) = exp(v(5))
            v(6) = tanh(v(6))
            k = 7
        end if
        k = k + 2*template%nharm
        v(k + 1:) = me_floor + exp(v(k + 1:))
        p = s97_from_vector(template, v)
    end function from_theta

    pure logical function valid(p)
        type(s97_params), intent(in) :: p

        valid = p%kappa >= kappa_floor .and. p%kappa <= 100 .and. p%sigma1 > 0 .and. all(p%me >= me_floor)
        if (p%model /= 1) valid = valid .and. p%sigma2 > 0 .and. abs(p%rho) < 1
        if (p%model == 3) valid = valid .and. p%a_r >= 1.0e-3_dp .and. p%sigma3 >= 0 .and. &
            abs(p%rho13) <= 1 .and. abs(p%rho23) <= 1
        valid = valid .and. all(abs(s97_vector(p)) < huge(1.0_dp))
    end function valid

    ! ------------------------------------------------------------ the models

    pure elemental real(dp) function s97_seasonal(p, tdel) result(s)
        type(s97_params), intent(in) :: p
        real(dp), intent(in) :: tdel
        integer :: k

        s = 0
        do k = 1, p%nharm
            s = s + p%seas(2*k - 1)*cos(twopi*k*tdel) + p%seas(2*k)*sin(twopi*k*tdel)
        end do
    end function s97_seasonal

    ! ln F = d + dot(z, state) for a contract tau years from its last trade,
    ! delivered at tdel; r is the short rate (model 3 only).
    pure subroutine s97_measurement(p, tau, tdel, r, d, z)
        type(s97_params), intent(in) :: p
        real(dp), intent(in) :: tau, tdel, r
        real(dp), intent(out) :: d, z(:)
        real(dp) :: e, ah, bk, mstar, rt, s3, k, a

        k = p%kappa
        if (p%model == 1) then
            e = exp(-k*tau)
            ah = p%alpha - p%lambda/k
            ! sigma^2/(4 kappa) (1 - e^{-2 kappa tau}) = sigma^2/2 B_{2 kappa}(tau)
            d = (1 - e)*ah + p%sigma1**2*s97_b(2*k, tau)/2
            z(1) = e
        else
            ah = p%alpha - p%lambda/k
            bk = s97_b(k, tau)
            if (p%model == 2) then
                mstar = p%rate
                rt = p%rate
                s3 = 0
                a = 1
            else
                mstar = p%m_r
                rt = r
                s3 = p%sigma3
                a = p%a_r
            end if
            d = (mstar - ah)*tau + ah*bk + 0.5_dp*(p%sigma2**2*s97_i(k, k, tau) &
                - 2*p%rho*p%sigma1*p%sigma2*s97_j(k, tau))
            if (p%model == 3) d = d + (rt - mstar)*s97_b(a, tau) + 0.5_dp*(s3**2*s97_i(a, a, tau) &
                + 2*p%rho13*p%sigma1*s3*s97_j(a, tau) - 2*p%rho23*p%sigma2*s3*s97_i(k, a, tau))
            z(1) = 1
            z(2) = -bk
        end if
        d = d + s97_seasonal(p, tdel)
    end subroutine s97_measurement

    ! Log futures price at state x (size 1 or 2).
    pure real(dp) function s97_log_futures(p, x, tau, tdel, r) result(lf)
        type(s97_params), intent(in) :: p
        real(dp), intent(in) :: x(:), tau, tdel, r
        real(dp) :: d, z(2)

        call s97_measurement(p, tau, tdel, r, d, z(1:nstate(p%model)))
        lf = d + dot_product(z(1:nstate(p%model)), x(1:nstate(p%model)))
    end function s97_log_futures

    ! Exact P transition over dt years: state' = c + T state + N(0, Q).
    pure subroutine s97_transition(p, dt, c, t, q)
        type(s97_params), intent(in) :: p
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: c(:), t(:, :), q(:, :)
        real(dp) :: k, e, bk

        k = p%kappa
        e = exp(-k*dt)
        if (p%model == 1) then
            c(1) = p%alpha*(1 - e)
            t(1, 1) = e
            q(1, 1) = p%sigma1**2*s97_b(2*k, dt)
        else
            bk = s97_b(k, dt)
            c(1) = (p%mu - p%sigma1**2/2 - p%alpha)*dt + p%alpha*bk
            c(2) = p%alpha*(1 - e)
            t(1, :) = [1.0_dp, -bk]
            t(2, :) = [0.0_dp, e]
            q(1, 1) = p%sigma1**2*dt + p%sigma2**2*s97_i(k, k, dt) - 2*p%rho*p%sigma1*p%sigma2*s97_j(k, dt)
            ! cov = rho s1 s2 int e^{-kv} - s2^2 int B e^{-kv}, int B e^{-kv} = J - k I
            q(1, 2) = p%rho*p%sigma1*p%sigma2*bk - p%sigma2**2*(s97_j(k, dt) - k*s97_i(k, k, dt))
            q(2, 1) = q(1, 2)
            q(2, 2) = p%sigma2**2*s97_b(2*k, dt)
        end if
    end subroutine s97_transition

    ! ------------------------------------------------------------- the filter

    ! ll(i): date i's log-likelihood term (0 for the first date). Optional:
    ! state(:, i) the filtered state, perr(i, :) the pricing errors
    ! y - ln F at the filtered state, innov(i, :) the one-step prediction
    ! errors, pred(:, i) the predicted state (before date i's prices).
    subroutine s97_filter(p, panel, ll, ok, state, perr, innov, pred)
        type(s97_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: state(:, :), perr(:, :), innov(:, :), pred(:, :)
        integer :: ns, i, j, nobs, j1
        real(dp) :: a(2), pp(2, 2), c(2), tt(2, 2), q(2, 2), d(panel%m), z(panel%m, 2), h(panel%m), &
            v(panel%m), lli, dz(2)
        logical :: good

        ns = nstate(p%model)
        ll = 0
        ok = valid(p)
        if (.not. ok) return
        h = p%me**2
        a = 0
        pp = 0
        if (p%model == 1) then
            a(1) = p%alpha
            pp(1, 1) = p%sigma1**2/(2*p%kappa) + 1
        else
            j1 = findloc(.not. ieee_is_nan(panel%y(1, :)), .true., 1)
            a(1) = panel%y(1, j1)
            a(2) = p%alpha
            pp(1, 1) = 1
            pp(2, 2) = p%sigma2**2/(2*p%kappa) + 0.01_dp
        end if
        do i = 1, panel%n
            if (i > 1) then
                call s97_transition(p, panel%t(i) - panel%t(i - 1), c(1:ns), tt(1:ns, 1:ns), q(1:ns, 1:ns))
                call kalman_predict(a(1:ns), pp(1:ns, 1:ns), c(1:ns), tt(1:ns, 1:ns), q(1:ns, 1:ns))
            end if
            if (present(pred)) pred(1:ns, i) = a(1:ns)
            do j = 1, panel%m
                if (ieee_is_nan(panel%y(i, j))) then
                    d(j) = 0
                    z(j, 1:ns) = 0
                else
                    call s97_measurement(p, panel%tau(i, j), panel%tdel(i, j), panel%r(i), d(j), z(j, 1:ns))
                end if
            end do
            call kalman_update(a(1:ns), pp(1:ns, 1:ns), panel%y(i, :), d, z(:, 1:ns), h, lli, nobs, v=v, &
                ok=good)
            if (.not. good .or. lli /= lli) then
                ok = .false.
                ll = 0
                return
            end if
            if (i > 1) ll(i) = lli
            if (present(state)) state(1:ns, i) = a(1:ns)
            if (present(innov)) innov(i, :) = v
            if (present(perr)) then
                do j = 1, panel%m
                    dz(1:ns) = z(j, 1:ns)
                    perr(i, j) = panel%y(i, j) - d(j) - dot_product(dz(1:ns), a(1:ns))
                end do
            end if
        end do
    end subroutine s97_filter

    real(dp) function s97_loglik(p, panel) result(l)
        type(s97_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        real(dp) :: ll(panel%n)
        logical :: ok

        call s97_filter(p, panel, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function s97_loglik

    ! ----------------------------------------------------------------- fitting

    ! Maximum likelihood from each of starts(:) (all with the same model,
    ! nharm and held fields), keeping the best. free (size s97_size) marks
    ! the estimated values; the others stay at the start's.
    subroutine s97_fit(panel, starts, free, res, max_iter)
        type(s97_panel), intent(in) :: panel
        type(s97_params), intent(in) :: starts(:)
        logical, intent(in) :: free(:)
        type(s97_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        real(dp), allocatable :: t0(:), v(:), vbest(:)
        real(dp) :: f, fbest
        integer :: k, it, limit
        logical :: conv
        type(s97_params) :: tmpl

        limit = 3000
        if (present(max_iter)) limit = max_iter
        fbest = huge(1.0_dp)
        res%p = starts(1)
        do k = 1, size(starts)
            tmpl = starts(k)
            if (s97_loglik(tmpl, panel) <= -huge(1.0_dp)) cycle
            t0 = to_theta(tmpl)
            v = pack(t0, free)
            call bfgs_minimize_fd(objective, v, limit, 1.0e-6_dp, f, it, conv, h_fd=1.0e-6_dp)
            if (f < fbest) then
                fbest = f
                vbest = v
                res%iterations = it
                res%converged = conv
                res%p = from_theta(tmpl, unpack(v, free, t0))
            end if
        end do
        res%free = free
        res%names = s97_names(res%p%model, res%p%nharm, panel%m)
        res%loglik = s97_loglik(res%p, panel)
        res%nvalues = count(.not. ieee_is_nan(panel%y(2:, :)))
        call standard_errors(panel, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l

            l = s97_loglik(from_theta(tmpl, unpack(vv, free, t0)), panel)
            ff = merge(huge(1.0_dp)/4, -l/panel%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine s97_fit

    subroutine standard_errors(panel, res)
        type(s97_panel), intent(in) :: panel
        type(s97_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: th(:), tp(:), tm(:), hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: f0, fpp, fpm, fmp, fmm, lp(panel%n), lm(panel%n)
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k, np
        logical :: ok

        res%value = s97_vector(res%p)
        np = size(res%value)
        allocate(res%se(np), res%se_naive(np))
        res%se = 0
        res%se_naive = 0
        th = to_theta(res%p)
        ix = pack([(i, i = 1, np)], res%free)
        m = size(ix)
        allocate(hs(m, m), hi(m, m), sc(panel%n, m), jac(np, m))
        f0 = ll_at(th)
        do i = 1, m
            do j = i, m
                tp = th
                if (i == j) then
                    tp(ix(i)) = tp(ix(i)) + hh
                    tm = th
                    tm(ix(i)) = tm(ix(i)) - hh
                    hs(i, i) = -(ll_at(tp) - 2*f0 + ll_at(tm))/hh**2
                else
                    tp(ix(i)) = tp(ix(i)) + hh
                    tp(ix(j)) = tp(ix(j)) + hh
                    fpp = ll_at(tp)
                    tp(ix(j)) = tp(ix(j)) - 2*hh
                    fpm = ll_at(tp)
                    tp(ix(i)) = tp(ix(i)) - 2*hh
                    fmm = ll_at(tp)
                    tp(ix(j)) = tp(ix(j)) + 2*hh
                    fmp = ll_at(tp)
                    hs(i, j) = -(fpp - fpm - fmp + fmm)/(4*hh*hh)
                    hs(j, i) = hs(i, j)
                end if
            end do
            tp = th
            tp(ix(i)) = tp(ix(i)) + hd
            call per_date(tp, lp)
            tm = th
            tm(ix(i)) = tm(ix(i)) - hd
            call per_date(tm, lm)
            sc(:, i) = (lp - lm)/(2*hd)
            jac(:, i) = (s97_vector(from_theta(res%p, tp)) - s97_vector(from_theta(res%p, tm)))/(2*hd)
        end do
        call invert(hs, hi, ok)
        if (.not. ok) return
        vc = matmul(hi, matmul(matmul(transpose(sc), sc), hi))
        do k = 1, np
            res%se(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(vc, jac(k, :)))))
            res%se_naive(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(hi, jac(k, :)))))
        end do
    contains
        real(dp) function ll_at(t) result(l)
            real(dp), intent(in) :: t(:)

            l = s97_loglik(from_theta(res%p, t), panel)
        end function ll_at

        subroutine per_date(t, l)
            real(dp), intent(in) :: t(:)
            real(dp), intent(out) :: l(:)
            logical :: good

            call s97_filter(from_theta(res%p, t), panel, l, good)
        end subroutine per_date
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

    ! ------------------------------------------------------------ model 3 aids

    ! Exact-likelihood Vasicek fit dr = a (m - r) dt + s dW to the panel's
    ! short rates (pairs of consecutive dates with both rates present).
    subroutine s97_vasicek_fit(t, r, a, m, s, ok)
        real(dp), intent(in) :: t(:), r(:)
        real(dp), intent(out) :: a, m, s
        logical, intent(out) :: ok
        real(dp) :: v(3), f
        integer :: it, n

        n = size(r)
        m = sum(r, mask=.not. ieee_is_nan(r))/max(1, count(.not. ieee_is_nan(r)))
        v = [log(0.2_dp), m, log(0.01_dp)]
        call bfgs_minimize_fd(nll, v, 2000, 1.0e-7_dp, f, it, ok, h_fd=1.0e-6_dp)
        a = exp(v(1))
        m = v(2)
        s = exp(v(3))
        ok = f < huge(1.0_dp)/8
    contains
        subroutine nll(x, ff)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: ff
            real(dp) :: aa, mm, ss, e, mean, var, dt
            integer :: i, cnt

            aa = exp(x(1))
            mm = x(2)
            ss = exp(x(3))
            ff = 0
            cnt = 0
            do i = 2, n
                if (ieee_is_nan(r(i)) .or. ieee_is_nan(r(i - 1))) cycle
                dt = t(i) - t(i - 1)
                e = exp(-aa*dt)
                mean = mm + (r(i - 1) - mm)*e
                var = ss**2*s97_b(2*aa, dt)
                ff = ff + 0.5_dp*(log(var) + (r(i) - mean)**2/var)
                cnt = cnt + 1
            end do
            if (cnt == 0 .or. ff /= ff) then
                ff = huge(1.0_dp)/4
            else
                ff = ff/cnt
            end if
        end subroutine nll
    end subroutine s97_vasicek_fit

    ! Correlations of the short-rate innovations (Vasicek a, m_r, sigma3 of p)
    ! with the filtered innovations of X and delta: the filtered state minus
    ! its prediction from the previous filtered state.
    subroutine s97_rate_correlations(p, panel, rho13, rho23)
        type(s97_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        real(dp), intent(out) :: rho13, rho23
        real(dp) :: ll(panel%n), st(2, panel%n), c(2), tt(2, 2), q(2, 2), e(2), u, dt
        real(dp) :: sxx, sdd, suu, sxu, sdu
        integer :: i
        logical :: ok

        rho13 = 0
        rho23 = 0
        call s97_filter(p, panel, ll, ok, state=st)
        if (.not. ok) return
        sxx = 0; sdd = 0; suu = 0; sxu = 0; sdu = 0
        do i = 2, panel%n
            if (ieee_is_nan(panel%r(i)) .or. ieee_is_nan(panel%r(i - 1))) cycle
            dt = panel%t(i) - panel%t(i - 1)
            call s97_transition(p, dt, c, tt, q)
            e = st(:, i) - (c + matmul(tt, st(:, i - 1)))
            u = panel%r(i) - (p%m_r + (panel%r(i - 1) - p%m_r)*exp(-p%a_r*dt))
            sxx = sxx + e(1)**2
            sdd = sdd + e(2)**2
            suu = suu + u*u
            sxu = sxu + e(1)*u
            sdu = sdu + e(2)*u
        end do
        if (sxx > 0 .and. suu > 0) rho13 = sxu/sqrt(sxx*suu)
        if (sdd > 0 .and. suu > 0) rho23 = sdu/sqrt(sdd*suu)
    end subroutine s97_rate_correlations

    ! ------------------------------------------------------------- the panel

    ! Read the output of tools/futures_panel.py: a '#' header line, then
    ! per date: date t r (tau tdel F) x m. Prices become logs; a missing or
    ! non-positive price is NaN. Dates outside [first, last] (YYYY-MM-DD,
    ! optional) are skipped.
    subroutine s97_read_panel(path, panel, ok, first, last)
        character(len=*), intent(in) :: path
        type(s97_panel), intent(out) :: panel
        logical, intent(out) :: ok
        character(len=*), intent(in), optional :: first, last
        character(len=4096) :: line
        character(len=10) :: dstr
        integer :: u, io, ntok, m, n, cap, i
        real(dp), allocatable :: vals(:)
        real(dp) :: tt, rr

        ok = .false.
        open(newunit=u, file=path, status='old', action='read', iostat=io)
        if (io /= 0) return
        m = -1
        n = 0
        cap = 4096
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            if (m < 0) then
                ntok = count_tokens(line)
                m = (ntok - 3)/3
                if (m < 1 .or. ntok /= 3 + 3*m) exit
                allocate(panel%date(cap), panel%t(cap), panel%r(cap), panel%tau(cap, m), panel%tdel(cap, m), &
                    panel%y(cap, m), vals(3*m))
            end if
            read(line, *, iostat=io) dstr, tt, rr, vals
            if (io /= 0) cycle
            if (present(first)) then
                if (dstr < first) cycle
            end if
            if (present(last)) then
                if (dstr > last) cycle
            end if
            if (n == cap) call grow()
            n = n + 1
            panel%date(n) = dstr
            panel%t(n) = tt
            panel%r(n) = rr
            do i = 1, m
                panel%tau(n, i) = vals(3*i - 2)
                panel%tdel(n, i) = vals(3*i - 1)
                if (vals(3*i) > 0) then
                    panel%y(n, i) = log(vals(3*i))
                else
                    panel%y(n, i) = nan()
                end if
            end do
        end do
        close(u)
        if (m < 1 .or. n < 3) return
        panel%n = n
        panel%m = m
        panel%date = panel%date(1:n)
        panel%t = panel%t(1:n)
        panel%r = panel%r(1:n)
        panel%tau = panel%tau(1:n, :)
        panel%tdel = panel%tdel(1:n, :)
        panel%y = panel%y(1:n, :)
        ! a date with no prices at all would leave the filter without a start
        ok = any(.not. ieee_is_nan(panel%y(1, :)))
    contains
        subroutine grow()
            character(len=10), allocatable :: dd(:)
            real(dp), allocatable :: a1(:), a2(:), b1(:, :), b2(:, :), b3(:, :)

            allocate(dd(2*cap), a1(2*cap), a2(2*cap), b1(2*cap, m), b2(2*cap, m), b3(2*cap, m))
            dd(1:cap) = panel%date
            a1(1:cap) = panel%t
            a2(1:cap) = panel%r
            b1(1:cap, :) = panel%tau
            b2(1:cap, :) = panel%tdel
            b3(1:cap, :) = panel%y
            call move_alloc(dd, panel%date)
            call move_alloc(a1, panel%t)
            call move_alloc(a2, panel%r)
            call move_alloc(b1, panel%tau)
            call move_alloc(b2, panel%tdel)
            call move_alloc(b3, panel%y)
            cap = 2*cap
        end subroutine grow
    end subroutine s97_read_panel

    pure integer function count_tokens(s) result(n)
        character(len=*), intent(in) :: s
        integer :: i
        logical :: inside

        n = 0
        inside = .false.
        do i = 1, len_trim(s)
            if (s(i:i) == ' ' .or. s(i:i) == char(9)) then
                inside = .false.
            else if (.not. inside) then
                inside = .true.
                n = n + 1
            end if
        end do
    end function count_tokens
end module qf_schwartz97

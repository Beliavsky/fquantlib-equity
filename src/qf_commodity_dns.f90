! Dynamic Nelson-Siegel model of a commodity futures curve (Diebold and Li
! 2006 for yields; Grønborg and Lunde 2016 for oil futures), estimated by
! Kalman filter from a futures panel (the s97_panel of qf_schwartz97).
!
!   ln F(t, tau) = s(t_del) + L_t + S_t g1(tau) + C_t g2(tau) + e,   e ~ N(0, me_j^2),
!   g1(tau) = (1 - e^{-l tau})/(l tau),   g2(tau) = g1(tau) - e^{-l tau},
! so L is the long end, L + S the spot (tau -> 0) and C a hump at
! tau ~ 1.8/l. The factors follow, under the physical measure only:
!   dL = mu dt + sigma_L dW_L                          (random walk with drift)
!   dS = k_S (theta_S - S) dt + sigma_S dW_S,  dC = k_C (theta_C - C) dt + sigma_C dW_C,
! all three correlated, with the exact transition over the actual gap
! between dates. A statistical model: no risk-neutral measure and no
! no-arbitrage restriction across maturities, the benchmark against which
! the Gaussian factor models (qf_commodity_nf) are compared. The seasonal
! s is none or monthly (one value per delivery month present, summing to
! zero, as in qf_commodity_nf).
module qf_commodity_dns
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_kalman, only: kalman_predict, kalman_update
    use qf_schwartz97, only: s97_panel, s97_b
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    real(dp), parameter, public :: dns_kappa_floor = 1.0e-3_dp, dns_me_floor = 1.0e-5_dp

    type, public :: dns_params
        logical :: monthly = .false.            ! monthly delivery-month seasonal
        logical :: months(12) = .true.          ! delivery months present
        real(dp) :: decay = 1.5_dp              ! l, per year
        real(dp) :: mu = 0, theta(2:3) = 0      ! drift of L; means of S and C
        real(dp) :: kappa(2:3) = [1.0_dp, 1.0_dp]
        real(dp) :: sigma(3) = [0.25_dp, 0.3_dp, 0.3_dp]
        real(dp) :: corr(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])*1.0_dp
        real(dp) :: seas(12) = 0
        real(dp), allocatable :: me(:)
    end type dns_params

    type, public :: dns_result
        type(dns_params) :: p
        real(dp) :: loglik = 0
        integer :: nvalues = 0, iterations = 0
        logical :: converged = .false.
        character(len=8), allocatable :: names(:)
        logical, allocatable :: free(:)
        real(dp), allocatable :: value(:), se(:), se_naive(:)
    end type dns_result

    public :: dns_init, dns_size, dns_names, dns_vector, dns_from_vector, dns_loadings, dns_seasonal, &
        dns_measurement, dns_transition, dns_log_futures, dns_filter, dns_loglik, dns_fit, dns_predict_state, &
        dns_forecast

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    pure function dns_init(m, monthly, months) result(p)
        integer, intent(in) :: m
        logical, intent(in) :: monthly
        logical, intent(in), optional :: months(12)
        type(dns_params) :: p

        p%monthly = monthly
        if (present(months)) p%months = months
        allocate(p%me(m))
        p%me = 0.01_dp
    end function dns_init

    pure integer function nseas(p)
        type(dns_params), intent(in) :: p

        nseas = 0
        if (p%monthly) nseas = max(0, count(p%months) - 1)
    end function nseas

    ! decay, mu, theta_S, theta_C, kappa_S, kappa_C, sigma(3), rho12, rho13, rho23, seasonal, me
    pure integer function dns_size(p) result(k)
        type(dns_params), intent(in) :: p

        k = 12 + nseas(p) + size(p%me)
    end function dns_size

    pure function dns_names(p) result(nm)
        type(dns_params), intent(in) :: p
        character(len=8) :: nm(dns_size(p))
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', &
            'Oct', 'Nov', 'Dec']
        logical :: f(12)
        integer :: i, k

        nm(1:12) = [character(len=8) :: 'decay', 'mu', 'theta_S', 'theta_C', 'kappa_S', 'kappa_C', 'sigma_L', &
            'sigma_S', 'sigma_C', 'rho_LS', 'rho_LC', 'rho_SC']
        k = 12
        if (p%monthly) then
            f = free_months(p%months)
            do i = 1, 12
                if (.not. f(i)) cycle
                k = k + 1
                nm(k) = 's_'//mon(i)
            end do
        end if
        do i = 1, size(p%me)
            write(nm(k + i), '(a,i0)') 'me', i
        end do
    end function dns_names

    pure function free_months(mo) result(f)
        logical, intent(in) :: mo(12)
        logical :: f(12)
        integer :: last

        f = mo
        last = findloc(mo, .true., 1, back=.true.)
        if (last > 0) f(last) = .false.
    end function free_months

    pure function dns_vector(p) result(v)
        type(dns_params), intent(in) :: p
        real(dp), allocatable :: v(:)

        v = [p%decay, p%mu, p%theta(2), p%theta(3), p%kappa(2), p%kappa(3), p%sigma, p%corr(1, 2), p%corr(1, 3), &
            p%corr(2, 3)]
        if (p%monthly) v = [v, pack(p%seas, free_months(p%months))]
        v = [v, p%me]
    end function dns_vector

    pure function dns_from_vector(template, v) result(p)
        type(dns_params), intent(in) :: template
        real(dp), intent(in) :: v(:)
        type(dns_params) :: p
        integer :: ns, last
        logical :: f(12)

        p = template
        p%decay = v(1)
        p%mu = v(2)
        p%theta = v(3:4)
        p%kappa = v(5:6)
        p%sigma = v(7:9)
        p%corr = 0
        p%corr(1, 1) = 1
        p%corr(2, 2) = 1
        p%corr(3, 3) = 1
        p%corr(1, 2) = v(10)
        p%corr(1, 3) = v(11)
        p%corr(2, 3) = v(12)
        p%corr(2, 1) = v(10)
        p%corr(3, 1) = v(11)
        p%corr(3, 2) = v(12)
        ns = nseas(p)
        p%seas = 0
        if (p%monthly) then
            f = free_months(p%months)
            p%seas = unpack(v(13:12 + ns), f, p%seas)
            last = findloc(p%months, .true., 1, back=.true.)
            if (last > 0) p%seas(last) = -sum(p%seas, mask=f)
        end if
        p%me = v(13 + ns:)
    end function dns_from_vector

    ! search scale: log decay, kappa = floor + e^t, log sigma, correlations
    ! from normalized rows of a unit lower-triangular L, me = floor + e^t
    pure function to_theta(p) result(th)
        type(dns_params), intent(in) :: p
        real(dp), allocatable :: th(:)
        real(dp) :: l(3, 3)

        th = dns_vector(p)
        th(1) = log(p%decay)
        th(5:6) = log(max(p%kappa - dns_kappa_floor, tiny(1.0_dp)))
        th(7:9) = log(p%sigma)
        call cholesky(p%corr, l)
        th(10) = l(2, 1)/l(2, 2)
        th(11) = l(3, 1)/l(3, 3)
        th(12) = l(3, 2)/l(3, 3)
        th(size(th) - size(p%me) + 1:) = log(max(p%me - dns_me_floor, tiny(1.0_dp)))
    end function to_theta

    pure function from_theta(template, th) result(p)
        type(dns_params), intent(in) :: template
        real(dp), intent(in) :: th(:)
        type(dns_params) :: p
        real(dp) :: v(size(th)), l(3, 3), c(3, 3)
        integer :: i

        v = th
        v(1) = exp(th(1))
        v(5:6) = dns_kappa_floor + exp(th(5:6))
        v(7:9) = exp(th(7:9))
        l = 0
        l(1, 1) = 1
        l(2, 1:2) = [th(10), 1.0_dp]
        l(3, 1:3) = [th(11), th(12), 1.0_dp]
        do i = 1, 3
            l(i, 1:i) = l(i, 1:i)/norm2(l(i, 1:i))
        end do
        c = matmul(l, transpose(l))
        v(10:12) = [c(1, 2), c(1, 3), c(2, 3)]
        v(size(th) - size(template%me) + 1:) = dns_me_floor + exp(th(size(th) - size(template%me) + 1:))
        p = dns_from_vector(template, v)
    end function from_theta

    pure subroutine cholesky(a, l)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: l(:, :)
        integer :: i, j

        l = 0
        do j = 1, size(a, 1)
            l(j, j) = sqrt(max(a(j, j) - sum(l(j, 1:j - 1)**2), tiny(1.0_dp)))
            do i = j + 1, size(a, 1)
                l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end subroutine cholesky

    pure logical function valid(p)
        type(dns_params), intent(in) :: p

        valid = p%decay > 1.0e-3_dp .and. p%decay < 100 .and. all(p%kappa >= dns_kappa_floor) .and. &
            all(p%kappa < 500) .and. all(p%sigma > 0) .and. all(p%me >= dns_me_floor) .and. &
            all(abs(dns_vector(p)) < huge(1.0_dp))
    end function valid

    ! ------------------------------------------------------------ the model

    pure elemental integer function month_of(tdel) result(mo)
        real(dp), intent(in) :: tdel

        mo = min(12, max(1, int(modulo(tdel, 1.0_dp)*12) + 1))
    end function month_of

    pure elemental real(dp) function dns_seasonal(p, tdel) result(s)
        type(dns_params), intent(in) :: p
        real(dp), intent(in) :: tdel

        s = 0
        if (p%monthly) s = p%seas(month_of(tdel))
    end function dns_seasonal

    ! g1(tau) = (1 - e^{-l tau})/(l tau), g2 = g1 - e^{-l tau} (series for small l tau)
    pure subroutine dns_loadings(decay, tau, g1, g2)
        real(dp), intent(in) :: decay, tau
        real(dp), intent(out) :: g1, g2
        real(dp) :: x, e

        x = decay*tau
        e = exp(-x)
        if (x < 1.0e-4_dp) then
            g1 = 1 - x/2 + x*x/6
        else
            g1 = (1 - e)/x
        end if
        g2 = g1 - e
    end subroutine dns_loadings

    pure subroutine dns_measurement(p, tau, tdel, d, z)
        type(dns_params), intent(in) :: p
        real(dp), intent(in) :: tau, tdel
        real(dp), intent(out) :: d, z(:)

        d = dns_seasonal(p, tdel)
        z(1) = 1
        call dns_loadings(p%decay, tau, z(2), z(3))
    end subroutine dns_measurement

    pure real(dp) function dns_log_futures(p, x, tau, tdel) result(lf)
        type(dns_params), intent(in) :: p
        real(dp), intent(in) :: x(:), tau, tdel
        real(dp) :: d, z(3)

        call dns_measurement(p, tau, tdel, d, z)
        lf = d + dot_product(z, x(1:3))
    end function dns_log_futures

    ! x' = c + T x + w over dt: T = diag(1, e^{-k_S dt}, e^{-k_C dt}),
    ! c = (mu dt, theta_S (1 - e^{-k_S dt}), theta_C (1 - e^{-k_C dt})),
    ! Q_ij = sigma_i sigma_j rho_ij B_{k_i + k_j}(dt), k_L = 0
    pure subroutine dns_transition(p, dt, c, t, q)
        type(dns_params), intent(in) :: p
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: c(:), t(:, :), q(:, :)
        real(dp) :: k(3)
        integer :: i, j

        k = [0.0_dp, p%kappa(2), p%kappa(3)]
        t = 0
        c(1) = p%mu*dt
        t(1, 1) = 1
        do i = 2, 3
            t(i, i) = exp(-k(i)*dt)
            c(i) = p%theta(i)*(1 - t(i, i))
        end do
        do i = 1, 3
            do j = 1, 3
                q(i, j) = p%sigma(i)*p%sigma(j)*p%corr(i, j)*s97_b(k(i) + k(j), dt)
            end do
        end do
    end subroutine dns_transition

    ! ---------------------------------------------------------------- filter

    ! As cnf_filter: use(j) false holds tenor j out; ll(i) is date i's term
    ! (0 for the first); optional filtered state(3, n), covariance
    ! pcov(3, 3, n), pricing errors perr(n, m) at the filtered state and
    ! one-step prediction errors innov(n, m).
    subroutine dns_filter(p, panel, use, ll, ok, state, perr, innov, pcov)
        type(dns_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: state(:, :), perr(:, :), innov(:, :), pcov(:, :, :)
        real(dp) :: a(3), pp(3, 3), c(3), tt(3, 3), q(3, 3), d(panel%m), z(panel%m, 3), h(panel%m), v(panel%m), &
            y(panel%m), lli, g1, g2
        integer :: i, j, j1, nobs
        logical :: good

        ll = 0
        ok = valid(p)
        if (.not. ok) return
        h = p%me**2
        ! start: S, C at their means with their stationary variances; L from
        ! the first price (with tau = tau_1 the curve is L + S g1 + C g2)
        j1 = findloc(.not. ieee_is_nan(panel%y(1, :)), .true., 1)
        call dns_loadings(p%decay, panel%tau(1, j1), g1, g2)
        a = [panel%y(1, j1) - dns_seasonal(p, panel%tdel(1, j1)) - p%theta(2)*g1 - p%theta(3)*g2, p%theta(2), &
            p%theta(3)]
        pp = 0
        pp(1, 1) = 1
        pp(2, 2) = p%sigma(2)**2/(2*p%kappa(2)) + 0.01_dp
        pp(3, 3) = p%sigma(3)**2/(2*p%kappa(3)) + 0.01_dp
        do i = 1, panel%n
            if (i > 1) then
                call dns_transition(p, panel%t(i) - panel%t(i - 1), c, tt, q)
                call kalman_predict(a, pp, c, tt, q)
            end if
            do j = 1, panel%m
                y(j) = panel%y(i, j)
                if (ieee_is_nan(y(j))) then
                    d(j) = 0
                    z(j, :) = 0
                else
                    call dns_measurement(p, panel%tau(i, j), panel%tdel(i, j), d(j), z(j, :))
                end if
                if (.not. use(j)) y(j) = nan()
            end do
            call kalman_update(a, pp, y, d, z, h, lli, nobs, v=v, ok=good)
            if (.not. good .or. lli /= lli) then
                ok = .false.
                ll = 0
                return
            end if
            if (i > 1) ll(i) = lli
            if (present(state)) state(1:3, i) = a
            if (present(pcov)) pcov(1:3, 1:3, i) = pp
            if (present(innov)) innov(i, :) = v
            if (present(perr)) then
                do j = 1, panel%m
                    perr(i, j) = panel%y(i, j) - d(j) - dot_product(z(j, :), a)
                end do
            end if
        end do
    end subroutine dns_filter

    real(dp) function dns_loglik(p, panel, use) result(l)
        type(dns_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp) :: ll(panel%n)
        logical :: ok

        call dns_filter(p, panel, use, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function dns_loglik

    ! ------------------------------------------------------------- forecast

    pure subroutine dns_predict_state(p, a, pc, h, ah, ph)
        type(dns_params), intent(in) :: p
        real(dp), intent(in) :: a(:), pc(:, :), h
        real(dp), intent(out) :: ah(:), ph(:, :)
        real(dp) :: c(3), tt(3, 3), q(3, 3)

        call dns_transition(p, h, c, tt, q)
        ah(1:3) = c + matmul(tt, a(1:3))
        ph(1:3, 1:3) = matmul(tt, matmul(pc(1:3, 1:3), transpose(tt))) + q
    end subroutine dns_predict_state

    ! Forecast h years ahead of ln F(t + h, T) for the contract with
    ! T - t = tau and delivery tdel, from the filtered state (a, pc): mean
    ! and s.d. (no measurement error); NaN if it has expired by t + h.
    pure subroutine dns_forecast(p, a, pc, h, tau, tdel, mean, sd)
        type(dns_params), intent(in) :: p
        real(dp), intent(in) :: a(:), pc(:, :), h, tau, tdel
        real(dp), intent(out) :: mean, sd
        real(dp) :: ah(3), ph(3, 3), d, z(3)

        if (h > tau .or. h < 0) then
            mean = nan()
            sd = nan()
            return
        end if
        call dns_predict_state(p, a, pc, h, ah, ph)
        call dns_measurement(p, tau - h, tdel, d, z)
        mean = d + dot_product(z, ah)
        sd = sqrt(max(dot_product(z, matmul(ph, z)), 0.0_dp))
    end subroutine dns_forecast

    ! ----------------------------------------------------------------- fit

    subroutine dns_fit(panel, starts, use, res, max_iter)
        type(s97_panel), intent(in) :: panel
        type(dns_params), intent(in) :: starts(:)
        logical, intent(in) :: use(:)
        type(dns_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        real(dp), allocatable :: t0(:), v(:)
        real(dp) :: f, fbest
        integer :: k, it, limit, np
        logical :: conv
        logical, allocatable :: free(:)
        type(dns_params) :: tmpl

        limit = 3000
        if (present(max_iter)) limit = max_iter
        np = dns_size(starts(1))
        allocate(free(np))
        free = .true.
        free(np - panel%m + 1:) = use
        fbest = huge(1.0_dp)
        res%p = starts(1)
        do k = 1, size(starts)
            tmpl = starts(k)
            if (dns_loglik(tmpl, panel, use) <= -huge(1.0_dp)) cycle
            t0 = to_theta(tmpl)
            v = pack(t0, free)
            call bfgs_minimize_fd(objective, v, limit, 1.0e-5_dp, f, it, conv, h_fd=1.0e-6_dp)
            if (f < fbest) then
                fbest = f
                res%iterations = it
                res%converged = conv
                res%p = from_theta(tmpl, unpack(v, free, t0))
            end if
        end do
        res%free = free
        res%names = dns_names(res%p)
        res%loglik = dns_loglik(res%p, panel, use)
        res%nvalues = count(.not. ieee_is_nan(panel%y(2:, :)) .and. spread(use, 1, panel%n - 1))
        call standard_errors(panel, use, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l

            l = dns_loglik(from_theta(tmpl, unpack(vv, free, t0)), panel, use)
            ff = merge(huge(1.0_dp)/4, -l/panel%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine dns_fit

    subroutine standard_errors(panel, use, res)
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        type(dns_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: th(:), tp(:), tm(:), hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: f0, fpp, fpm, fmp, fmm, lp(panel%n), lm(panel%n)
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k, np
        logical :: ok

        res%value = dns_vector(res%p)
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
            jac(:, i) = (dns_vector(from_theta(res%p, tp)) - dns_vector(from_theta(res%p, tm)))/(2*hd)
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

            l = dns_loglik(from_theta(res%p, t), panel, use)
        end function ll_at

        subroutine per_date(t, l)
            real(dp), intent(in) :: t(:)
            real(dp), intent(out) :: l(:)
            logical :: good

            call dns_filter(from_theta(res%p, t), panel, use, l, good)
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
end module qf_commodity_dns

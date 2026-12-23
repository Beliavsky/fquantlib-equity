! Two-commodity Gaussian futures model, estimated by Kalman filter from two
! futures panels on common dates (Paschke and Prokopczuk 2009 style).
!
! Factors x_k (k = 1..K): random walks dx = mu dt + sigma dW, or OU
! dx = -kappa x dt + sigma dW; under Q each drift loses lambda_k; all
! factors correlated (rho_kl). Commodity c (A = 1, B = 2) has
!   ln S_c = c_c + s_c(t) + sum_k w_ck x_k,
!   ln F_c(t,T) = c_c + s_c(t_del) + sum_k w_ck e^{-kappa_k tau} x_k
!               + sum_k w_ck (mu_k tau - lambda_k B_{kappa_k}(tau))
!               + 1/2 sum_kl w_ck w_cl sigma_k sigma_l rho_kl B_{kappa_k + kappa_l}(tau)
! (mu_k = 0 for OU factors, kappa_k = 0 for random walks). Two specifications:
!   separate: A has a random walk and na-1 OU factors, B a random walk and
!             nb-1 OU factors; w = 1 on a commodity's own factors. The
!             commodities are correlated but not cointegrated.
!   common:   one random walk shared, loading 1 on A and b on B, plus
!             na-1 OU factors of A and nb-1 of B; B has a level c_B. ln S_B -
!             b ln S_A is then stationary: the pair is cointegrated.
! Each commodity can have a monthly seasonal in the delivery month (values
! summing to zero over its delivery months). Measurement: ln F per contract
! plus N(0, me_j^2). The two panels are joined on their common dates;
! columns 1..ma are A's tenors, ma+1..ma+mb B's.
module qf_commodity_pair
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_kalman, only: kalman_predict, kalman_update
    use qf_schwartz97, only: s97_panel, s97_b
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    integer, parameter, public :: cp_separate = 1, cp_common = 2, cp_max_k = 6
    real(dp), parameter, public :: cp_kappa_floor = 1.0e-3_dp, cp_me_floor = 1.0e-5_dp

    type, public :: cp_params
        integer :: spec = cp_separate, na = 2, nb = 2, ma = 1, mb = 1
        logical :: season(2) = .false.
        logical :: months(12, 2) = .false.
        real(dp) :: mu(2) = 0, b = 1, cb = 0
        real(dp) :: lambda(cp_max_k) = 0, sigma(cp_max_k) = 0.3_dp, kappa(cp_max_k) = 0
        real(dp) :: corr(cp_max_k, cp_max_k) = 0
        real(dp) :: seas(12, 2) = 0
        real(dp), allocatable :: me(:)
    end type cp_params

    type, public :: cp_result
        type(cp_params) :: p
        real(dp) :: loglik = 0
        integer :: nvalues = 0, iterations = 0
        logical :: converged = .false.
        character(len=10), allocatable :: names(:)
        logical, allocatable :: free(:)
        real(dp), allocatable :: value(:), se(:), se_naive(:)
    end type cp_result

    public :: cp_init, cp_join, cp_nfactors, cp_is_rw, cp_loading, cp_size, cp_names, cp_vector, &
        cp_from_vector, cp_measurement, cp_transition, cp_filter, cp_loglik, cp_fit, cp_seasonal, &
        cp_return_cov, cp_forecast, cp_predict_state

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    pure integer function cp_nfactors(p) result(k)
        type(cp_params), intent(in) :: p

        if (p%spec == cp_separate) then
            k = p%na + p%nb
        else
            k = 1 + (p%na - 1) + (p%nb - 1)
        end if
    end function cp_nfactors

    ! owner of factor k: 0 shared, 1 A, 2 B
    pure integer function owner(p, k)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: k

        if (p%spec == cp_separate) then
            owner = merge(1, 2, k <= p%na)
        else if (k == 1) then
            owner = 0
        else
            owner = merge(1, 2, k <= p%na)
        end if
    end function owner

    pure logical function cp_is_rw(p, k)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: k

        cp_is_rw = k == 1 .or. (p%spec == cp_separate .and. k == p%na + 1)
    end function cp_is_rw

    pure real(dp) function cp_loading(p, c, k) result(w)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: c, k

        select case (owner(p, k))
        case (0)
            w = merge(1.0_dp, p%b, c == 1)
        case default
            w = merge(1.0_dp, 0.0_dp, owner(p, k) == c)
        end select
    end function cp_loading

    pure real(dp) function drift(p, k)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: k

        drift = 0
        if (k == 1) drift = p%mu(1)
        if (p%spec == cp_separate .and. k == p%na + 1) drift = p%mu(2)
    end function drift

    pure function cp_init(spec, na, nb, ma, mb, season, months) result(p)
        integer, intent(in) :: spec, na, nb, ma, mb
        logical, intent(in) :: season(2), months(12, 2)
        type(cp_params) :: p
        integer :: k, c, j
        real(dp), parameter :: sp(3) = [0.5_dp, 3.0_dp, 15.0_dp]

        p%spec = spec
        p%na = na
        p%nb = nb
        p%ma = ma
        p%mb = mb
        p%season = season
        p%months = months
        p%corr = 0
        do k = 1, cp_max_k
            p%corr(k, k) = 1
        end do
        p%kappa = 0
        ! OU starting speeds 0.5, 3, 15 within each commodity's group
        do c = 1, 2
            j = 0
            do k = 1, cp_nfactors(p)
                if (cp_is_rw(p, k) .or. owner(p, k) /= c) cycle
                j = j + 1
                p%kappa(k) = sp(min(j, 3))
            end do
        end do
        allocate(p%me(ma + mb))
        p%me = 0.01_dp
    end function cp_init

    ! Join two panels on their common dates: columns of a, then of b.
    subroutine cp_join(a, b, out, ok)
        type(s97_panel), intent(in) :: a, b
        type(s97_panel), intent(out) :: out
        logical, intent(out) :: ok
        integer :: i, j, n, m
        integer, allocatable :: ia(:), ib(:)

        allocate(ia(min(a%n, b%n)), ib(min(a%n, b%n)))
        n = 0
        i = 1
        j = 1
        do while (i <= a%n .and. j <= b%n)
            if (a%date(i) == b%date(j)) then
                n = n + 1
                ia(n) = i
                ib(n) = j
                i = i + 1
                j = j + 1
            else if (a%date(i) < b%date(j)) then
                i = i + 1
            else
                j = j + 1
            end if
        end do
        ok = n >= 3
        if (.not. ok) return
        m = a%m + b%m
        out%n = n
        out%m = m
        out%date = a%date(ia(1:n))
        out%t = a%t(ia(1:n))
        out%r = a%r(ia(1:n))
        allocate(out%tau(n, m), out%tdel(n, m), out%y(n, m))
        out%tau(:, 1:a%m) = a%tau(ia(1:n), :)
        out%tau(:, a%m + 1:) = b%tau(ib(1:n), :)
        out%tdel(:, 1:a%m) = a%tdel(ia(1:n), :)
        out%tdel(:, a%m + 1:) = b%tdel(ib(1:n), :)
        out%y(:, 1:a%m) = a%y(ia(1:n), :)
        out%y(:, a%m + 1:) = b%y(ib(1:n), :)
        ok = any(.not. ieee_is_nan(out%y(1, 1:a%m))) .and. any(.not. ieee_is_nan(out%y(1, a%m + 1:)))
    end subroutine cp_join

    pure elemental integer function month_of(tdel) result(mo)
        real(dp), intent(in) :: tdel

        mo = min(12, max(1, int(modulo(tdel, 1.0_dp)*12) + 1))
    end function month_of

    pure integer function nseas(p, c)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: c

        nseas = 0
        if (p%season(c)) nseas = max(0, count(p%months(:, c)) - 1)
    end function nseas

    pure function free_months(mo) result(f)
        logical, intent(in) :: mo(12)
        logical :: f(12)
        integer :: last

        f = mo
        last = findloc(mo, .true., 1, back=.true.)
        if (last > 0) f(last) = .false.
    end function free_months

    pure elemental real(dp) function cp_seasonal(p, c, tdel) result(s)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: c
        real(dp), intent(in) :: tdel

        s = 0
        if (p%season(c)) s = p%seas(month_of(tdel), c)
    end function cp_seasonal

    ! number of estimated values (held-out me included)
    pure integer function cp_size(p) result(n)
        type(cp_params), intent(in) :: p
        integer :: k

        k = cp_nfactors(p)
        n = merge(2, 3, p%spec == cp_separate) + 2*k + count_ou(p) + k*(k - 1)/2 + nseas(p, 1) + nseas(p, 2) &
            + p%ma + p%mb
    end function cp_size

    pure integer function count_ou(p) result(n)
        type(cp_params), intent(in) :: p
        integer :: k

        n = 0
        do k = 1, cp_nfactors(p)
            if (.not. cp_is_rw(p, k)) n = n + 1
        end do
    end function count_ou

    pure function cp_names(p) result(nm)
        type(cp_params), intent(in) :: p
        character(len=10) :: nm(cp_size(p))
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', &
            'Oct', 'Nov', 'Dec']
        character(len=1), parameter :: cn(2) = ['A', 'B']
        integer :: i, j, k, kk, c

        if (p%spec == cp_separate) then
            nm(1:2) = [character(len=10) :: 'mu_A', 'mu_B']
            i = 2
        else
            nm(1:3) = [character(len=10) :: 'mu', 'b', 'c_B']
            i = 3
        end if
        kk = cp_nfactors(p)
        do k = 1, kk
            write(nm(i + k), '(a,i0,a)') 'lambda', k, tag(k)
            write(nm(i + kk + k), '(a,i0,a)') 'sigma', k, tag(k)
        end do
        i = i + 2*kk
        do k = 1, kk
            if (cp_is_rw(p, k)) cycle
            i = i + 1
            write(nm(i), '(a,i0,a)') 'kappa', k, tag(k)
        end do
        do k = 1, kk
            do j = k + 1, kk
                i = i + 1
                write(nm(i), '(a,i0,a,i0)') 'rho', k, '_', j
            end do
        end do
        do c = 1, 2
            if (.not. p%season(c)) cycle
            do j = 1, 12
                if (free_months_j(p%months(:, c), j)) then
                    i = i + 1
                    nm(i) = 's'//cn(c)//'_'//mon(j)
                end if
            end do
        end do
        do j = 1, p%ma + p%mb
            i = i + 1
            if (j <= p%ma) then
                write(nm(i), '(a,i0)') 'meA', j
            else
                write(nm(i), '(a,i0)') 'meB', j - p%ma
            end if
        end do
    contains
        pure function tag(kq) result(t)
            integer, intent(in) :: kq
            character(len=2) :: t

            select case (owner(p, kq))
            case (0)
                t = '*'
            case (1)
                t = 'A'
            case default
                t = 'B'
            end select
        end function tag
    end function cp_names

    pure logical function free_months_j(mo, j)
        logical, intent(in) :: mo(12)
        integer, intent(in) :: j
        logical :: f(12)

        f = free_months(mo)
        free_months_j = f(j)
    end function free_months_j

    pure function cp_vector(p) result(v)
        type(cp_params), intent(in) :: p
        real(dp), allocatable :: v(:)
        integer :: k, j, kk, c

        kk = cp_nfactors(p)
        if (p%spec == cp_separate) then
            v = [p%mu(1), p%mu(2)]
        else
            v = [p%mu(1), p%b, p%cb]
        end if
        v = [v, p%lambda(1:kk), p%sigma(1:kk)]
        do k = 1, kk
            if (.not. cp_is_rw(p, k)) v = [v, p%kappa(k)]
        end do
        do k = 1, kk
            do j = k + 1, kk
                v = [v, p%corr(k, j)]
            end do
        end do
        do c = 1, 2
            if (p%season(c)) v = [v, pack(p%seas(:, c), free_months(p%months(:, c)))]
        end do
        v = [v, p%me]
    end function cp_vector

    pure function cp_from_vector(template, v) result(p)
        type(cp_params), intent(in) :: template
        real(dp), intent(in) :: v(:)
        type(cp_params) :: p
        integer :: i, k, j, kk, c, ns, last
        logical :: f(12)

        p = template
        kk = cp_nfactors(p)
        if (p%spec == cp_separate) then
            p%mu = v(1:2)
            i = 2
        else
            p%mu(1) = v(1)
            p%mu(2) = 0
            p%b = v(2)
            p%cb = v(3)
            i = 3
        end if
        p%lambda(1:kk) = v(i + 1:i + kk)
        p%sigma(1:kk) = v(i + kk + 1:i + 2*kk)
        i = i + 2*kk
        do k = 1, kk
            if (cp_is_rw(p, k)) then
                p%kappa(k) = 0
            else
                i = i + 1
                p%kappa(k) = v(i)
            end if
        end do
        do k = 1, kk
            p%corr(k, k) = 1
            do j = k + 1, kk
                i = i + 1
                p%corr(k, j) = v(i)
                p%corr(j, k) = v(i)
            end do
        end do
        p%seas = 0
        do c = 1, 2
            if (.not. p%season(c)) cycle
            f = free_months(p%months(:, c))
            ns = nseas(p, c)
            p%seas(:, c) = unpack(v(i + 1:i + ns), f, p%seas(:, c))
            last = findloc(p%months(:, c), .true., 1, back=.true.)
            if (last > 0) p%seas(last, c) = -sum(p%seas(:, c), mask=f)
            i = i + ns
        end do
        p%me = v(i + 1:)
    end function cp_from_vector

    ! search scale: log sigma; within each commodity's OU group kappa is
    ! floor + cumulative e^t (increasing); correlations from normalized rows of
    ! a lower-triangular L; me = floor + e^t
    pure function to_theta(p) result(th)
        type(cp_params), intent(in) :: p
        real(dp), allocatable :: th(:)
        real(dp) :: l(cp_max_k, cp_max_k), prev(0:2)
        integer :: i, k, j, kk

        th = cp_vector(p)
        kk = cp_nfactors(p)
        i = merge(2, 3, p%spec == cp_separate)
        th(i + kk + 1:i + 2*kk) = log(p%sigma(1:kk))
        i = i + 2*kk
        prev = cp_kappa_floor
        do k = 1, kk
            if (cp_is_rw(p, k)) cycle
            i = i + 1
            th(i) = log(max(p%kappa(k) - prev(owner(p, k)), tiny(1.0_dp)))
            prev(owner(p, k)) = p%kappa(k)
        end do
        call cholesky(p%corr(1:kk, 1:kk), l(1:kk, 1:kk))
        do k = 1, kk
            do j = k + 1, kk
                i = i + 1
                th(i) = l(j, k)/l(j, j)
            end do
        end do
        i = size(th) - size(p%me)
        th(i + 1:) = log(max(p%me - cp_me_floor, tiny(1.0_dp)))
    end function to_theta

    pure function from_theta(template, th) result(p)
        type(cp_params), intent(in) :: template
        real(dp), intent(in) :: th(:)
        type(cp_params) :: p
        real(dp) :: v(size(th)), l(cp_max_k, cp_max_k), prev(0:2)
        integer :: i, k, j, kk, i0

        v = th
        kk = cp_nfactors(template)
        i = merge(2, 3, template%spec == cp_separate)
        v(i + kk + 1:i + 2*kk) = exp(th(i + kk + 1:i + 2*kk))
        i = i + 2*kk
        prev = cp_kappa_floor
        do k = 1, kk
            if (cp_is_rw(template, k)) cycle
            i = i + 1
            v(i) = prev(owner(template, k)) + exp(th(i))
            prev(owner(template, k)) = v(i)
        end do
        l = 0
        do k = 1, kk
            l(k, k) = 1
        end do
        i0 = i
        do k = 1, kk
            do j = k + 1, kk
                i = i + 1
                l(j, k) = th(i)
            end do
        end do
        do k = 1, kk
            l(k, 1:k) = l(k, 1:k)/norm2(l(k, 1:k))
        end do
        l(1:kk, 1:kk) = matmul(l(1:kk, 1:kk), transpose(l(1:kk, 1:kk)))
        i = i0
        do k = 1, kk
            do j = k + 1, kk
                i = i + 1
                v(i) = l(k, j)
            end do
        end do
        i = size(th) - size(template%me)
        v(i + 1:) = cp_me_floor + exp(th(i + 1:))
        p = cp_from_vector(template, v)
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
        type(cp_params), intent(in) :: p
        integer :: k, kk

        kk = cp_nfactors(p)
        valid = kk <= cp_max_k .and. p%na >= 1 .and. p%nb >= 1 .and. all(p%sigma(1:kk) > 0) .and. &
            all(p%me >= cp_me_floor) .and. all(abs(cp_vector(p)) < huge(1.0_dp))
        do k = 1, kk
            if (.not. cp_is_rw(p, k)) valid = valid .and. p%kappa(k) >= cp_kappa_floor .and. p%kappa(k) < 500
        end do
    end function valid

    ! ------------------------------------------------------------ the model

    ! ln F of commodity c = d + dot(z, x)
    pure subroutine cp_measurement(p, c, tau, tdel, d, z)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: c
        real(dp), intent(in) :: tau, tdel
        real(dp), intent(out) :: d, z(:)
        real(dp) :: w(cp_max_k)
        integer :: k, l, kk

        kk = cp_nfactors(p)
        do k = 1, kk
            w(k) = cp_loading(p, c, k)
        end do
        d = cp_seasonal(p, c, tdel)
        if (c == 2 .and. p%spec == cp_common) d = d + p%cb
        do k = 1, kk
            z(k) = w(k)*exp(-p%kappa(k)*tau)
            d = d + w(k)*(drift(p, k)*tau - p%lambda(k)*s97_b(p%kappa(k), tau))
            do l = 1, kk
                d = d + 0.5_dp*w(k)*w(l)*p%sigma(k)*p%sigma(l)*p%corr(k, l)*s97_b(p%kappa(k) + p%kappa(l), tau)
            end do
        end do
    end subroutine cp_measurement

    pure subroutine cp_transition(p, dt, c, t, q)
        type(cp_params), intent(in) :: p
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: c(:), t(:, :), q(:, :)
        integer :: k, l, kk

        kk = cp_nfactors(p)
        t = 0
        do k = 1, kk
            c(k) = drift(p, k)*dt
            t(k, k) = exp(-p%kappa(k)*dt)
            do l = 1, kk
                q(k, l) = p%sigma(k)*p%sigma(l)*p%corr(k, l)*s97_b(p%kappa(k) + p%kappa(l), dt)
            end do
        end do
    end subroutine cp_transition

    ! instantaneous covariance (per year) of d ln F_A(tau_a) and d ln F_B(tau_b),
    ! and the two variances
    pure subroutine cp_return_cov(p, tau_a, tau_b, cov, var_a, var_b)
        type(cp_params), intent(in) :: p
        real(dp), intent(in) :: tau_a, tau_b
        real(dp), intent(out) :: cov, var_a, var_b
        real(dp) :: ga(cp_max_k), gb(cp_max_k), s(cp_max_k, cp_max_k)
        integer :: k, l, kk

        kk = cp_nfactors(p)
        do k = 1, kk
            ga(k) = cp_loading(p, 1, k)*exp(-p%kappa(k)*tau_a)*p%sigma(k)
            gb(k) = cp_loading(p, 2, k)*exp(-p%kappa(k)*tau_b)*p%sigma(k)
        end do
        s(1:kk, 1:kk) = p%corr(1:kk, 1:kk)
        cov = 0
        var_a = 0
        var_b = 0
        do k = 1, kk
            do l = 1, kk
                cov = cov + ga(k)*gb(l)*s(k, l)
                var_a = var_a + ga(k)*ga(l)*s(k, l)
                var_b = var_b + gb(k)*gb(l)*s(k, l)
            end do
        end do
    end subroutine cp_return_cov

    ! ---------------------------------------------------------------- filter

    subroutine cp_filter(p, panel, use, ll, ok, state, perr, pcov)
        type(cp_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: state(:, :), perr(:, :), pcov(:, :, :)
        integer :: kk, i, j, k, nobs, j1, cc
        real(dp) :: a(cp_max_k), pp(cp_max_k, cp_max_k), c(cp_max_k), tt(cp_max_k, cp_max_k), &
            q(cp_max_k, cp_max_k), d(panel%m), z(panel%m, cp_max_k), h(panel%m), v(panel%m), y(panel%m), lli
        logical :: good

        kk = cp_nfactors(p)
        ll = 0
        ok = valid(p)
        if (.not. ok) return
        h = p%me**2
        a = 0
        pp = 0
        do k = 1, kk
            if (cp_is_rw(p, k)) then
                cc = merge(1, 2, k == 1)
                if (cc == 1) then
                    j1 = findloc(.not. ieee_is_nan(panel%y(1, 1:p%ma)), .true., 1)
                else
                    j1 = p%ma + findloc(.not. ieee_is_nan(panel%y(1, p%ma + 1:)), .true., 1)
                end if
                a(k) = panel%y(1, j1) - cp_seasonal(p, cc, panel%tdel(1, j1))
                pp(k, k) = 1
            else
                pp(k, k) = p%sigma(k)**2/(2*p%kappa(k)) + 0.01_dp
            end if
        end do
        do i = 1, panel%n
            if (i > 1) then
                call cp_transition(p, panel%t(i) - panel%t(i - 1), c(1:kk), tt(1:kk, 1:kk), q(1:kk, 1:kk))
                call kalman_predict(a(1:kk), pp(1:kk, 1:kk), c(1:kk), tt(1:kk, 1:kk), q(1:kk, 1:kk))
            end if
            do j = 1, panel%m
                y(j) = panel%y(i, j)
                cc = merge(1, 2, j <= p%ma)
                if (ieee_is_nan(y(j))) then
                    d(j) = 0
                    z(j, 1:kk) = 0
                else
                    call cp_measurement(p, cc, panel%tau(i, j), panel%tdel(i, j), d(j), z(j, 1:kk))
                end if
                if (.not. use(j)) y(j) = nan()
            end do
            call kalman_update(a(1:kk), pp(1:kk, 1:kk), y, d, z(:, 1:kk), h, lli, nobs, v=v, ok=good)
            if (.not. good .or. lli /= lli) then
                ok = .false.
                ll = 0
                return
            end if
            if (i > 1) ll(i) = lli
            if (present(state)) state(1:kk, i) = a(1:kk)
            if (present(pcov)) pcov(1:kk, 1:kk, i) = pp(1:kk, 1:kk)
            if (present(perr)) then
                do j = 1, panel%m
                    perr(i, j) = panel%y(i, j) - d(j) - dot_product(z(j, 1:kk), a(1:kk))
                end do
            end if
        end do
    end subroutine cp_filter

    ! Predict the state h years ahead from the filtered mean a and covariance
    ! pc (cp_filter's state and pcov): a_h = c + T a, P_h = T P T' + Q. A
    ! forecast of any combination of the two curves (e.g. a crack spread
    ! ln F_B - ln F_A) follows from a_h, P_h and the loadings of
    ! cp_measurement at time to maturity tau - h.
    pure subroutine cp_predict_state(p, a, pc, h, ah, ph)
        type(cp_params), intent(in) :: p
        real(dp), intent(in) :: a(:), pc(:, :), h
        real(dp), intent(out) :: ah(:), ph(:, :)
        real(dp) :: cc(cp_max_k), tt(cp_max_k, cp_max_k), q(cp_max_k, cp_max_k)
        integer :: kk

        kk = cp_nfactors(p)
        call cp_transition(p, h, cc(1:kk), tt(1:kk, 1:kk), q(1:kk, 1:kk))
        ah(1:kk) = cc(1:kk) + matmul(tt(1:kk, 1:kk), a(1:kk))
        ph(1:kk, 1:kk) = matmul(tt(1:kk, 1:kk), matmul(pc(1:kk, 1:kk), transpose(tt(1:kk, 1:kk)))) + q(1:kk, 1:kk)
    end subroutine cp_predict_state

    ! Forecast h years ahead of ln F_c(t + h, T) for commodity c's contract
    ! with T - t = tau and delivery tdel, from the filtered state (a, pc):
    ! mean and s.d. (state and process uncertainty, no measurement error).
    ! NaN if the contract has expired by t + h.
    pure subroutine cp_forecast(p, c, a, pc, h, tau, tdel, mean, sd)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: c
        real(dp), intent(in) :: a(:), pc(:, :), h, tau, tdel
        real(dp), intent(out) :: mean, sd
        real(dp) :: ah(cp_max_k), ph(cp_max_k, cp_max_k), d, z(cp_max_k)
        integer :: kk

        if (h > tau .or. h < 0) then
            mean = nan()
            sd = nan()
            return
        end if
        kk = cp_nfactors(p)
        call cp_predict_state(p, a, pc, h, ah, ph)
        call cp_measurement(p, c, tau - h, tdel, d, z(1:kk))
        mean = d + dot_product(z(1:kk), ah(1:kk))
        sd = sqrt(max(dot_product(z(1:kk), matmul(ph(1:kk, 1:kk), z(1:kk))), 0.0_dp))
    end subroutine cp_forecast

    real(dp) function cp_loglik(p, panel, use) result(l)
        type(cp_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp) :: ll(panel%n)
        logical :: ok

        call cp_filter(p, panel, use, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function cp_loglik

    ! ----------------------------------------------------------------- fit

    subroutine cp_fit(panel, starts, use, res, max_iter)
        type(s97_panel), intent(in) :: panel
        type(cp_params), intent(in) :: starts(:)
        logical, intent(in) :: use(:)
        type(cp_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        real(dp), allocatable :: t0(:), v(:)
        real(dp) :: f, fbest
        integer :: k, it, limit, np
        logical :: conv
        logical, allocatable :: free(:)
        type(cp_params) :: tmpl

        limit = 3000
        if (present(max_iter)) limit = max_iter
        np = cp_size(starts(1))
        allocate(free(np))
        free = .true.
        free(np - panel%m + 1:) = use
        fbest = huge(1.0_dp)
        res%p = starts(1)
        do k = 1, size(starts)
            tmpl = starts(k)
            if (cp_loglik(tmpl, panel, use) <= -huge(1.0_dp)) cycle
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
        res%names = cp_names(res%p)
        res%loglik = cp_loglik(res%p, panel, use)
        res%nvalues = count(.not. ieee_is_nan(panel%y(2:, :)) .and. spread(use, 1, panel%n - 1))
        call standard_errors(panel, use, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l

            l = cp_loglik(from_theta(tmpl, unpack(vv, free, t0)), panel, use)
            ff = merge(huge(1.0_dp)/4, -l/panel%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine cp_fit

    subroutine standard_errors(panel, use, res)
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        type(cp_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: th(:), tp(:), tm(:), hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: f0, fpp, fpm, fmp, fmm, lp(panel%n), lm(panel%n)
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k, np
        logical :: ok

        res%value = cp_vector(res%p)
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
            jac(:, i) = (cp_vector(from_theta(res%p, tp)) - cp_vector(from_theta(res%p, tm)))/(2*hd)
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

            l = cp_loglik(from_theta(res%p, t), panel, use)
        end function ll_at

        subroutine per_date(t, l)
            real(dp), intent(in) :: t(:)
            real(dp), intent(out) :: l(:)
            logical :: good

            call cp_filter(from_theta(res%p, t), panel, use, l, good)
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
end module qf_commodity_pair

! Heteroskedasticity tests of the implied convenience yield, after Section 2
! of Liu and Tang (2011), "The stochastic behavior of commodity prices with
! heteroskedasticity in the convenience yield" (SSRN 1108594).
!
! usage: commodity_cy_het panel.txt [panel.txt ...] [--pairs 1:3,1:9,1:17]
!            [--start YYYY-MM-DD] [--end YYYY-MM-DD] [--keep-rolls] [--no-rate]
!            [--min-tau YEARS] [--lags L]
!
! Each panel is a futures_panel.py file (date t r tau_1 tdel_1 F_1 ...).
! For a pair i:j of tenors the implied convenience yield on a date is
!   delta = r - (ln F_j - ln F_i)/(tau_j - tau_i)            (paper's eq. 1)
! with r the continuously compounded 13-week T-bill rate (--no-rate: r = 0)
! and tau the years to the last trading day. With y_t = delta_t - delta_{t-1}
! and x_t = delta_{t-1}:
!   (2)  y = a + beta x + e                         (OLS)
!   (3)  Breusch-Pagan: e^2 = a + b x               (Newey-West t)
!   (4)  Glejser:       |e| = c + d x
!   (5)  GARCH11: h from a Gaussian GARCH(1,1) of e, then h = e0 + f x.
! Beyond the paper:
!   - b and d again with the previous day's EWMA variance of e (decay 0.94)
!     as a control (sqrt for Glejser), so that a high delta cannot stand in
!     for recent volatility;
!   - GARCH-X, h_t = omega exp(gamma z_t) + alpha e_{t-1}^2 + beta h_{t-1},
!     z the standardized x, by Gaussian QML: gamma (per s.d. of delta) with a
!     sandwich t, and the LR statistic against gamma = 0;
!   - Q1/Q3, Q5/Q3: mean e^2 when x is in its bottom and top quintiles,
!     over its mean in the middle quintile (a V shape gives both > 1).
! A change is used only when both dates price the same two contracts
! (same delivery months), so roll days are dropped; --keep-rolls keeps them,
! as the paper's generic series do. --min-tau drops dates whose tenor i has
! less than that many years to its last trade. The Newey-West lag is
! floor(4 (N/100)^(2/9)) unless --lags is given. delta is in annualized
! decimals and y is its daily change, as in the paper's Table 1.
module cy_het_lib
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    implicit none
    private
    public :: ols_nw, garch_path, garch_fit, sandwich_t, quintile_edges, inv

contains

    ! OLS of y on the columns of xx; Newey-West (Bartlett) t statistics.
    subroutine ols_nw(xx, y, lags, b, t, resid)
        real(dp), intent(in) :: xx(:, :), y(:)
        integer, intent(in) :: lags
        real(dp), allocatable, intent(out) :: b(:), t(:)
        real(dp), allocatable, intent(out), optional :: resid(:)
        real(dp), allocatable :: xtxi(:, :), u(:), g(:, :), s(:, :), vc(:, :)
        real(dp) :: w
        integer :: n, k, l, i

        n = size(y)
        k = size(xx, 2)
        xtxi = inv(matmul(transpose(xx), xx))
        b = matmul(xtxi, matmul(transpose(xx), y))
        u = y - matmul(xx, b)
        allocate(g(n, k))
        do i = 1, k
            g(:, i) = xx(:, i)*u
        end do
        s = matmul(transpose(g), g)
        do l = 1, lags
            w = 1 - l/(lags + 1.0_dp)
            s = s + w*(matmul(transpose(g(l + 1:n, :)), g(1:n - l, :)) + &
                matmul(transpose(g(1:n - l, :)), g(l + 1:n, :)))
        end do
        vc = matmul(xtxi, matmul(s, xtxi))
        allocate(t(k))
        do i = 1, k
            t(i) = b(i)/sqrt(vc(i, i))
        end do
        if (present(resid)) resid = u
    end subroutine ols_nw

    ! h_t = omega exp(gamma z_t) + alpha y_{t-1}^2 + beta h_{t-1}, h_1 = 1
    ! (y is standardized). th = (log omega, p2, p3, gamma) with
    ! (alpha, beta) = (e^p2, e^p3)/(1 + e^p2 + e^p3).
    pure subroutine garch_path(y, z, th, h)
        real(dp), intent(in) :: y(:), z(:), th(4)
        real(dp), intent(out) :: h(:)
        real(dp) :: om, al, be, sden
        integer :: t

        om = exp(th(1))
        sden = 1 + exp(th(2)) + exp(th(3))
        al = exp(th(2))/sden
        be = exp(th(3))/sden
        h(1) = 1
        do t = 2, size(y)
            h(t) = om*exp(th(4)*z(t)) + al*y(t - 1)**2 + be*h(t - 1)
        end do
    end subroutine garch_path

    pure subroutine garch_contrib(y, z, th, l)
        real(dp), intent(in) :: y(:), z(:), th(4)
        real(dp), intent(out) :: l(:)
        real(dp) :: h(size(y))

        call garch_path(y, z, th, h)
        l = -0.91893853320467274_dp - 0.5_dp*(log(h) + y**2/h)
    end subroutine garch_contrib

    subroutine garch_fit(y, z, with_x, th, ll)
        real(dp), intent(in) :: y(:), z(:)
        logical, intent(in) :: with_x
        real(dp), intent(out) :: th(:), ll
        real(dp), parameter :: ab(2, 3) = reshape([0.05_dp, 0.90_dp, 0.10_dp, 0.85_dp, 0.03_dp, 0.95_dp], [2, 3])
        real(dp), allocatable :: p(:), pbest(:)
        real(dp) :: f, fbest, sden
        integer :: k, it
        logical :: conv

        fbest = huge(1.0_dp)
        do k = 1, 3
            sden = 1 - ab(1, k) - ab(2, k)
            if (with_x) then
                p = [log(sden), log(ab(1, k)/sden), log(ab(2, k)/sden), 0.0_dp]
            else
                p = [log(sden), log(ab(1, k)/sden), log(ab(2, k)/sden)]
            end if
            call bfgs_minimize_fd(nll, p, 500, 1.0e-6_dp, f, it, conv)
            if (f < fbest) then
                fbest = f
                pbest = p
            end if
        end do
        th = pbest
        ll = -fbest*size(y)
    contains
        subroutine nll(pp, f)
            real(dp), intent(in) :: pp(:)
            real(dp), intent(out) :: f
            real(dp) :: l(size(y)), t4(4)

            t4 = 0
            t4(1:size(pp)) = pp
            call garch_contrib(y, z, t4, l)
            f = -sum(l)/size(y)
            if (f /= f) f = huge(1.0_dp)
        end subroutine nll
    end subroutine garch_fit

    ! Sandwich t statistic of th(4) = gamma: H and the outer product of the
    ! per-observation scores by central differences.
    real(dp) function sandwich_t(y, z, th) result(tg)
        real(dp), intent(in) :: y(:), z(:), th(4)
        real(dp) :: sc(size(y), 4), lp(size(y)), lm(size(y)), hs(4, 4), jj(4, 4), e(4), vc(4, 4), &
            fpp, fpm, fmp, fmm
        real(dp), parameter :: hd = 1.0e-4_dp
        integer :: a, b

        do a = 1, 4
            e = 0
            e(a) = hd
            call garch_contrib(y, z, th + e, lp)
            call garch_contrib(y, z, th - e, lm)
            sc(:, a) = (lp - lm)/(2*hd)
        end do
        jj = matmul(transpose(sc), sc)
        do a = 1, 4
            do b = a, 4
                fpp = total(th, a, b, hd, hd)
                fpm = total(th, a, b, hd, -hd)
                fmp = total(th, a, b, -hd, hd)
                fmm = total(th, a, b, -hd, -hd)
                hs(a, b) = (fpp - fpm - fmp + fmm)/(4*hd*hd)
                hs(b, a) = hs(a, b)
            end do
        end do
        hs = inv(-hs)
        vc = matmul(hs, matmul(jj, hs))
        tg = th(4)/sqrt(vc(4, 4))
    contains
        real(dp) function total(th, a, b, da, db)
            real(dp), intent(in) :: th(4), da, db
            integer, intent(in) :: a, b
            real(dp) :: t4(4), l(size(y))

            t4 = th
            t4(a) = t4(a) + da
            t4(b) = t4(b) + db
            call garch_contrib(y, z, t4, l)
            total = sum(l)
        end function total
    end function sandwich_t

    ! 20%, 80%, 40% and 60% points of x
    subroutine quintile_edges(x, lo, hi, m2, m3)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: lo, hi, m2, m3
        real(dp) :: s(size(x))
        integer :: n

        s = x
        n = size(s)
        call shell_sort(s)
        lo = s(max(1, nint(0.2_dp*n)))
        hi = s(min(n, nint(0.8_dp*n) + 1))
        m2 = s(max(1, nint(0.4_dp*n)))
        m3 = s(max(1, nint(0.6_dp*n)))
    end subroutine quintile_edges

    pure subroutine shell_sort(a)
        real(dp), intent(inout) :: a(:)
        integer :: n, gap, i, j
        real(dp) :: tmp

        n = size(a)
        gap = n/2
        do while (gap > 0)
            do i = gap + 1, n
                tmp = a(i)
                j = i
                do while (j > gap)
                    if (a(j - gap) <= tmp) exit
                    a(j) = a(j - gap)
                    j = j - gap
                end do
                a(j) = tmp
            end do
            gap = gap/2
        end do
    end subroutine shell_sort

    function inv(a) result(b)
        real(dp), intent(in) :: a(:, :)
        real(dp) :: b(size(a, 1), size(a, 1)), w(size(a, 1), 2*size(a, 1)), piv
        integer :: n, i, r, p

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do i = 1, n
            w(i, n + i) = 1
        end do
        do i = 1, n
            p = maxloc(abs(w(i:n, i)), 1) + i - 1
            if (p /= i) w([i, p], :) = w([p, i], :)
            piv = w(i, i)
            w(i, :) = w(i, :)/piv
            do r = 1, n
                if (r /= i) w(r, :) = w(r, :) - w(r, i)*w(i, :)
            end do
        end do
        b = w(:, n + 1:2*n)
    end function inv

end module cy_het_lib

program commodity_cy_het
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use cy_het_lib
    implicit none

    character(len=512), allocatable :: paths(:)
    character(len=512) :: arg
    character(len=10) :: first, last
    integer, allocatable :: pi(:), pj(:)
    integer :: nargs, k, np, lags_opt, ip
    real(dp), allocatable :: gaps(:)
    logical :: keep_rolls, no_rate
    real(dp) :: min_tau
    type(s97_panel) :: pn
    logical :: ok

    nargs = command_argument_count()
    allocate(paths(0))
    first = '0000-00-00'
    last = '9999-99-99'
    keep_rolls = .false.
    no_rate = .false.
    min_tau = 0
    lags_opt = -1
    call parse_pairs('1:3,1:9,1:17', pi, pj)
    allocate(gaps(0))
    k = 1
    do while (k <= nargs)
        call get_command_argument(k, arg)
        select case (trim(arg))
        case ('--pairs')
            k = k + 1
            call get_command_argument(k, arg)
            call parse_pairs(trim(arg), pi, pj)
        case ('--gaps')
            k = k + 1
            call get_command_argument(k, arg)
            call parse_gaps(trim(arg), gaps)
        case ('--start')
            k = k + 1
            call get_command_argument(k, first)
        case ('--end')
            k = k + 1
            call get_command_argument(k, last)
        case ('--keep-rolls')
            keep_rolls = .true.
        case ('--no-rate')
            no_rate = .true.
        case ('--min-tau')
            k = k + 1
            call get_command_argument(k, arg)
            read(arg, *) min_tau
        case ('--lags')
            k = k + 1
            call get_command_argument(k, arg)
            read(arg, *) lags_opt
        case default
            if (arg(1:2) == '--') then
                write(error_unit, '(a)') 'unknown option '//trim(arg)
                stop 1
            end if
            paths = [character(len=512) :: paths, arg]
        end select
        k = k + 1
    end do
    np = size(paths)
    if (np < 1) then
        write(error_unit, '(a)') 'usage: commodity_cy_het panel.txt [...] [--pairs 1:3,1:9 | --gaps 2,8,16] [--start D] [--end D] '// &
            '[--keep-rolls] [--no-rate] [--min-tau Y] [--lags L]'
        stop 1
    end if

    write(output_unit, '(a)') 'Convenience-yield heteroskedasticity (Liu and Tang 2011, Section 2)'
    write(output_unit, '(a)') 'sample '//first//' to '//last//merge('  rolls kept   ', '  rolls dropped', keep_rolls)// &
        merge('  r = 0', '       ', no_rate)
    write(output_unit, '(a)') 'beta: mean reversion of delta per day; b, d, f: paper''s B-P, Glejser and GARCH11 '// &
        'slopes on delta(t-1) (Newey-West t);'
    write(output_unit, '(a)') 'b|v, d|v: with the EWMA variance as a control; gamma: GARCH-X intercept loading '// &
        'per s.d. of delta (sandwich t), LR vs gamma = 0;'
    write(output_unit, '(a)') 'Q1/Q3, Q5/Q3: mean e^2 in the bottom and top quintiles of delta(t-1) over the middle one'
    write(output_unit, '(a)')
    write(output_unit, '(a)') 'panel        pair      N   gap  mean d  sd d   beta (t)          b (t)              '// &
        'd (t)             f (t)              b|v (t)            d|v (t)            gamma (t)       LR    Q1/Q3   Q5/Q3'
    do ip = 1, np
        call s97_read_panel(trim(paths(ip)), pn, ok, first, last)
        if (.not. ok) then
            write(error_unit, '(a)') 'cannot read '//trim(paths(ip))
            cycle
        end if
        if (size(gaps) > 0) then
            do k = 1, size(gaps)
                call run_pair(trim(base_name(paths(ip))), pn, 1, 0, gaps(k))
            end do
        else
            do k = 1, size(pi)
                if (pj(k) > pn%m .or. pi(k) >= pj(k)) cycle
                call run_pair(trim(base_name(paths(ip))), pn, pi(k), pj(k), 0.0_dp)
            end do
        end if
    end do

contains

    ! Tenor i against tenor j, or (g > 0) against the contract whose
    ! maturity is closest to g months beyond tenor i's, within
    ! max(1, g/4) months.
    subroutine run_pair(name, pn, i, j, g)
        character(len=*), intent(in) :: name
        type(s97_panel), intent(in) :: pn
        integer, intent(in) :: i, j
        real(dp), intent(in) :: g
        real(dp), allocatable :: dl(:), x(:), y(:), e(:), e2(:), ae(:), v(:), h(:), xx(:, :), bb(:), tt(:), &
            z(:), gx(:)
        real(dp) :: rr, gap, s, xm, xs, beta, tb, bp, tbp, gd, tgd, ff, tff, bpv, tbpv, gdv, tgdv, &
            gam, tgam, lr, q1, q5, ll0, ll1, ewma, th0(3), th1(4), qlo, qhi, q2, q3, e3
        integer :: t, n, nl, lags, ngap, jj, kk
        integer, allocatable :: jt(:)
        real(dp) :: dist, best
        logical, allocatable :: use(:)
        character(len=12) :: pair

        allocate(dl(pn%n), use(pn%n), jt(pn%n))
        dl = ieee_value(0.0_dp, ieee_quiet_nan)
        jt = 0
        gap = 0
        ngap = 0
        do t = 1, pn%n
            rr = pn%r(t)
            if (no_rate) rr = 0
            if (ieee_is_nan(rr) .or. ieee_is_nan(pn%y(t, i))) cycle
            if (pn%tau(t, i) < min_tau) cycle
            if (g > 0) then
                jj = 0
                best = max(1.0_dp, 0.25_dp*g)
                do kk = i + 1, pn%m
                    if (ieee_is_nan(pn%y(t, kk))) cycle
                    dist = abs(12*(pn%tau(t, kk) - pn%tau(t, i)) - g)
                    if (dist <= best) then
                        best = dist
                        jj = kk
                    end if
                end do
                if (jj == 0) cycle
            else
                jj = j
            end if
            if (ieee_is_nan(pn%y(t, jj)) .or. pn%tau(t, jj) <= pn%tau(t, i)) cycle
            jt(t) = jj
            dl(t) = rr - (pn%y(t, jj) - pn%y(t, i))/(pn%tau(t, jj) - pn%tau(t, i))
            gap = gap + 12*(pn%tau(t, jj) - pn%tau(t, i))
            ngap = ngap + 1
        end do
        use = .false.
        do t = 2, pn%n
            if (ieee_is_nan(dl(t)) .or. ieee_is_nan(dl(t - 1))) cycle
            if (.not. keep_rolls) then
                if (abs(pn%tdel(t, i) - pn%tdel(t - 1, i)) > 1.0e-6_dp .or. &
                    abs(pn%tdel(t, jt(t)) - pn%tdel(t - 1, jt(t - 1))) > 1.0e-6_dp) cycle
            end if
            use(t) = .true.
        end do
        n = count(use)
        if (n < 100) return
        gap = gap/max(ngap, 1)
        x = pack(eoshift(dl, -1), use)
        y = pack(dl, use) - x
        lags = lags_opt
        if (lags < 0) lags = int(4*(n/100.0_dp)**(2.0_dp/9))
        if (g > 0) then
            write(pair, '(i0,a,i0,a)') i, ':+', nint(g), 'm'
        else
            write(pair, '(i0,a,i0)') i, ':', j
        end if

        ! (2)
        allocate(xx(n, 3))
        xx(:, 1) = 1
        xx(:, 2) = x
        call ols_nw(xx(:, 1:2), y, lags, bb, tt, e)
        beta = bb(2)
        tb = tt(2)
        e2 = e**2
        ae = abs(e)
        ! (3), (4)
        call ols_nw(xx(:, 1:2), e2, lags, bb, tt)
        bp = bb(2)
        tbp = tt(2)
        call ols_nw(xx(:, 1:2), ae, lags, bb, tt)
        gd = bb(2)
        tgd = tt(2)
        ! EWMA control
        allocate(v(n))
        ewma = sum(e2(1:min(20, n)))/min(20, n)
        do t = 1, n
            v(t) = ewma
            ewma = 0.94_dp*ewma + 0.06_dp*e2(t)
        end do
        xx(:, 3) = v
        call ols_nw(xx, e2, lags, bb, tt)
        bpv = bb(2)
        tbpv = tt(2)
        xx(:, 3) = sqrt(v)
        call ols_nw(xx, ae, lags, bb, tt)
        gdv = bb(2)
        tgdv = tt(2)

        ! GARCH on e/s, s its standard deviation
        s = sqrt(sum(e2)/n)
        gx = e/s
        xm = sum(x)/n
        xs = sqrt(sum((x - xm)**2)/n)
        z = (x - xm)/xs
        call garch_fit(gx, z, .false., th0, ll0)
        allocate(h(n))
        call garch_path(gx, z, [th0, 0.0_dp], h)
        h = h*s**2
        call ols_nw(xx(:, 1:2), h, lags, bb, tt)
        ff = bb(2)
        tff = tt(2)
        call garch_fit(gx, z, .true., th1, ll1)
        if (ll1 < ll0) ll1 = ll0
        lr = 2*(ll1 - ll0)
        gam = th1(4)
        tgam = sandwich_t(gx, z, th1)

        ! quintiles of x
        call quintile_edges(x, qlo, qhi, q2, q3)
        nl = count(x > q2 .and. x <= q3)
        e3 = sum(e2, mask=x > q2 .and. x <= q3)/max(nl, 1)
        q1 = sum(e2, mask=x <= qlo)/max(count(x <= qlo), 1)/e3
        q5 = sum(e2, mask=x >= qhi)/max(count(x >= qhi), 1)/e3

        write(output_unit, '(a12,1x,a6,i7,f6.1,2f7.3,f9.4," (",f6.1,")",4(es11.3," (",f5.1,")"),'// &
            'es11.3," (",f5.1,")",f9.3," (",f5.1,")",f10.1,2f8.2)') &
            name, pair, n, gap, xm, xs, beta, tb, bp, tbp, gd, tgd, ff, tff, bpv, tbpv, gdv, tgdv, &
            gam, tgam, lr, q1, q5
    end subroutine run_pair

    subroutine parse_gaps(s, g)
        character(len=*), intent(in) :: s
        real(dp), allocatable, intent(out) :: g(:)
        integer :: a, b
        real(dp) :: v

        allocate(g(0))
        a = 1
        do while (a <= len(s))
            b = index(s(a:), ',')
            if (b == 0) then
                b = len(s) + 1
            else
                b = a + b - 1
            end if
            read(s(a:b - 1), *) v
            g = [g, v]
            a = b + 1
        end do
    end subroutine parse_gaps

    subroutine parse_pairs(s, pi, pj)
        character(len=*), intent(in) :: s
        integer, allocatable, intent(out) :: pi(:), pj(:)
        integer :: a, b, c, i1, i2

        allocate(pi(0), pj(0))
        a = 1
        do while (a <= len(s))
            b = index(s(a:), ',')
            if (b == 0) then
                b = len(s) + 1
            else
                b = a + b - 1
            end if
            c = index(s(a:b - 1), ':')
            if (c == 0) then
                write(error_unit, '(a)') 'bad pair in --pairs: '//s(a:b - 1)
                stop 1
            end if
            read(s(a:a + c - 2), *) i1
            read(s(a + c:b - 1), *) i2
            pi = [pi, i1]
            pj = [pj, i2]
            a = b + 1
        end do
    end subroutine parse_pairs

    function base_name(p) result(b)
        character(len=*), intent(in) :: p
        character(len=:), allocatable :: b
        integer :: k

        k = max(index(p, '/', back=.true.), index(p, '\', back=.true.))
        b = trim(p(k + 1:))
        k = index(b, '.', back=.true.)
        if (k > 1) b = b(1:k - 1)
    end function base_name

end program commodity_cy_het

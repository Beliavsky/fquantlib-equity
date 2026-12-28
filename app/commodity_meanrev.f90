! Are commodity prices mean-reverting? For each daily futures panel this
! separates mean reversion of the rolled (spliced) nearby price, which the
! roll can build in, from predictability of the returns a futures holder
! earns, and measures the mean reversion that the futures curve itself
! prices.
!
! usage: commodity_meanrev panel.txt [panel2.txt ...] [--tenor K] [--slope-col J] [--window W]
!            [--start YYYY-MM-DD] [--end YYYY-MM-DD] [--reps R] [--seed S] [--no-seasonal]
!
! The panels come from tools/futures_panel.py --daily (columns of nearby
! contracts with years to expiry tau and delivery time tdel). Weekly data
! keep each week's last date. Series:
!   spliced  log price of column K (default 2), switching contract at rolls;
!   excess   cumulative same-contract daily log returns of a position held in
!            column K's contract and rolled when the column changes contract
!            (on a roll day the old contract's return is used): the
!            excess-return index a futures holder earns;
!   slope    (ln F_1 - ln F_J)/(tau_J - tau_1), the annualized log slope
!            between column 1 and column J (default 4), > 0 in backwardation;
!   d        ln F_1 minus its trailing mean over W years (default 5;
!            expanding, from one year of history).
! Tests:
! 1. ADF of the spliced price (constant and, unless --no-seasonal, centered
!    delivery-month dummies) with the implied half-life; ADF of the excess
!    index with a constant and a trend (it drifts with the roll yield); BIC
!    lags; p-values from R (default 1000) simulated random walks.
! 2. Variance ratios VR(h) = Var(h-week sum)/(h Var(1 week)) of excess
!    returns and of spliced price changes, h = 4, 13, 26, 52, 104, 260 weeks
!    (overlapping sums, Lo-MacKinlay bias correction), with the lower-tail
!    p-value from a wild bootstrap (returns times random signs: keeps
!    volatility clustering, removes autocorrelation). VR < 1 means mean
!    reversion.
! 3. The term structure: slope on d (and the dummies), OLS with Newey-West
!    standard errors. If the curve expects ln F to revert at speed kappa,
!    slope is about kappa d plus carry, so the coefficient is the implied
!    kappa (per year) and ln 2/kappa the implied half-life.
program commodity_meanrev
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_dates, only: iso_day
    use qf_coint
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none

    integer, parameter :: nh = 6, hs(nh) = [4, 13, 26, 52, 104, 260]
    character(len=512) :: arg
    character(len=512), allocatable :: paths(:)
    character(len=10) :: dstart, dend
    integer :: na, i, ktenor, kslope, reps, iseed, np
    real(dp) :: window
    logical :: seasonal
    ! summary rows
    character(len=16), allocatable :: sname(:)
    real(dp), allocatable :: srow(:, :)

    na = command_argument_count()
    allocate(paths(0))
    ktenor = 2
    kslope = 4
    window = 5
    dstart = '0000-00-00'
    dend = '9999-99-99'
    reps = 1000
    iseed = 1
    seasonal = .true.
    i = 1
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--no-seasonal')
            seasonal = .false.
            i = i + 1
            cycle
        case ('--tenor')
            call get_command_argument(i + 1, arg)
            read(arg, *) ktenor
        case ('--slope-col')
            call get_command_argument(i + 1, arg)
            read(arg, *) kslope
        case ('--window')
            call get_command_argument(i + 1, arg)
            read(arg, *) window
        case ('--start')
            call get_command_argument(i + 1, dstart)
        case ('--end')
            call get_command_argument(i + 1, dend)
        case ('--reps')
            call get_command_argument(i + 1, arg)
            read(arg, *) reps
        case ('--seed')
            call get_command_argument(i + 1, arg)
            read(arg, *) iseed
        case default
            if (arg(1:2) == '--') then
                write(error_unit, '(2a)') 'unknown option ', trim(arg)
                error stop 1
            end if
            paths = [paths, arg]
            i = i + 1
            cycle
        end select
        i = i + 2
    end do
    np = size(paths)
    if (np == 0) then
        write(error_unit, '(a)') 'usage: commodity_meanrev panel.txt [panel2.txt ...] [--tenor K] [--slope-col J] ' &
            //'[--window W] [--start D] [--end D] [--reps R] [--seed S] [--no-seasonal]'
        error stop 1
    end if
    call coint_seed(iseed)
    allocate(sname(np), srow(np, 12))
    srow = ieee_value(0.0_dp, ieee_quiet_nan)
    do i = 1, np
        call study(trim(paths(i)), i)
    end do
    call summary()

contains

    subroutine study(path, ip)
        character(len=*), intent(in) :: path
        integer, intent(in) :: ip
        type(s97_panel) :: pn
        logical :: ok
        real(dp), allocatable :: xcum(:), dd(:), sl(:), csum(:)
        integer, allocatable :: ccnt(:)
        ! weekly
        real(dp), allocatable :: a(:), b(:), ws(:), wd(:), d(:, :), dt(:, :), sim(:), xr(:), xa(:)
        integer, allocatable :: wm(:), keep(:)
        character(len=10), allocatable :: wdate(:)
        integer :: n, i, j, jj, lo, nw, k, wk, wk2
        real(dp) :: r, hl, vr, p, bcoef, bse, r2
        type(adf_result) :: ra, rb
        character(len=16) :: root

        call s97_read_panel(path, pn, ok)
        if (.not. ok) then
            write(error_unit, '(2a)') 'cannot read ', path
            error stop 1
        end if
        if (pn%m < max(ktenor, kslope)) error stop 'the panel has too few columns'
        root = path(index(path, '/', back=.true.) + 1:)
        root = root(index(root, '\', back=.true.) + 1:)
        if (index(root, '_') > 0) root = root(1:index(root, '_') - 1)
        sname(ip) = root
        n = pn%n
        allocate(xcum(n), dd(n), sl(n), csum(0:n), ccnt(0:n))
        ! excess-return index of column ktenor
        xcum(1) = 0
        do i = 2, n
            r = 0
            if (.not. ieee_is_nan(pn%y(i - 1, ktenor))) then
                do j = 1, pn%m
                    if (ieee_is_nan(pn%y(i, j))) cycle
                    if (abs(pn%tdel(i, j) - pn%tdel(i - 1, ktenor)) < 1.0e-4_dp) then
                        r = pn%y(i, j) - pn%y(i - 1, ktenor)
                        exit
                    end if
                end do
            end if
            xcum(i) = xcum(i - 1) + r
        end do
        ! d: front log price minus its trailing mean; slope
        csum(0) = 0
        ccnt(0) = 0
        do i = 1, n
            csum(i) = csum(i - 1)
            ccnt(i) = ccnt(i - 1)
            if (.not. ieee_is_nan(pn%y(i, 1))) then
                csum(i) = csum(i) + pn%y(i, 1)
                ccnt(i) = ccnt(i) + 1
            end if
        end do
        lo = 1
        do i = 1, n
            do while (pn%t(lo) < pn%t(i) - window)
                lo = lo + 1
            end do
            dd(i) = ieee_value(0.0_dp, ieee_quiet_nan)
            if (pn%t(i) - pn%t(1) >= 1 .and. ccnt(i) - ccnt(lo - 1) > 0 .and. .not. ieee_is_nan(pn%y(i, 1))) &
                dd(i) = pn%y(i, 1) - (csum(i) - csum(lo - 1))/(ccnt(i) - ccnt(lo - 1))
            sl(i) = ieee_value(0.0_dp, ieee_quiet_nan)
            if (.not. ieee_is_nan(pn%y(i, 1)) .and. .not. ieee_is_nan(pn%y(i, kslope))) then
                if (pn%tau(i, kslope) > pn%tau(i, 1) + 1.0e-3_dp) &
                    sl(i) = (pn%y(i, 1) - pn%y(i, kslope))/(pn%tau(i, kslope) - pn%tau(i, 1))
            end if
        end do
        ! weekly sample: last valid date of each week
        allocate(keep(n))
        nw = 0
        do i = 1, n
            if (pn%date(i) < dstart .or. pn%date(i) > dend) cycle
            if (ieee_is_nan(pn%y(i, ktenor)) .or. ieee_is_nan(dd(i)) .or. ieee_is_nan(sl(i))) cycle
            wk = (iso_day(pn%date(i)) - 1)/7
            jj = i + 1
            do while (jj <= n)
                if (.not. (ieee_is_nan(pn%y(jj, ktenor)) .or. ieee_is_nan(dd(jj)) .or. ieee_is_nan(sl(jj)))) exit
                jj = jj + 1
            end do
            if (jj <= n) then
                wk2 = (iso_day(pn%date(jj)) - 1)/7
                if (wk2 == wk .and. pn%date(jj) <= dend) cycle
            end if
            nw = nw + 1
            keep(nw) = i
        end do
        if (nw < 200) then
            write(output_unit, '(3a)') '== ', trim(root), ': too few weeks'
            return
        end if
        a = pn%y(keep(1:nw), ktenor)
        b = xcum(keep(1:nw))
        ws = sl(keep(1:nw))
        wd = dd(keep(1:nw))
        allocate(wm(nw), wdate(nw))
        do k = 1, nw
            wm(k) = min(12, max(1, int(modulo(pn%tdel(keep(k), ktenor), 1.0_dp)*12) + 1))
            wdate(k) = pn%date(keep(k))
        end do
        d = dummies(wm, .true.)
        allocate(dt(nw, 2), sim(reps))
        dt(:, 1) = 1
        dt(:, 2) = [(real(k, dp)/nw, k = 1, nw)]
        write(output_unit, '(/,3a,i0,5a)') '== ', trim(root), ': ', nw, ' weeks, ', wdate(1), ' to ', wdate(nw), &
            '; column '//itoa(ktenor)//', slope column '//itoa(kslope)
        ! 1. ADF
        call coint_adf(a, d, pmax_for(nw), ra)
        call coint_adf_sim(nw, d, ra%p, reps, sim)
        p = coint_left_p(ra%t, sim)
        hl = -1
        if (ra%a < 0) hl = log(0.5_dp)/log(1 + ra%a)/52
        write(output_unit, '(a,f8.3,a,i0,a,f7.3,a,f8.2,a)') '  spliced price ADF t', ra%t, ' (lags ', ra%p, '), p', p, &
            ', half-life', hl, ' years'
        srow(ip, 1) = ra%t
        srow(ip, 2) = p
        srow(ip, 3) = hl
        call coint_adf(b, dt, pmax_for(nw), rb)
        call coint_adf_sim(nw, dt, rb%p, reps, sim)
        p = coint_left_p(rb%t, sim)
        write(output_unit, '(a,f8.3,a,i0,a,f7.3,a,f8.2,a)') '  excess index ADF t ', rb%t, ' (lags ', rb%p, '), p', p, &
            ' (constant and trend); mean excess return', 52*100*(b(nw) - b(1))/(nw - 1), '% a year'
        srow(ip, 4) = rb%t
        srow(ip, 5) = p
        ! 2. variance ratios
        xr = b(2:nw) - b(1:nw - 1)
        xa = a(2:nw) - a(1:nw - 1)
        write(output_unit, '(a)', advance='no') '  variance ratio (wild-bootstrap lower-tail p)   h ='
        do k = 1, nh
            write(output_unit, '(i14)', advance='no') hs(k)
        end do
        write(output_unit, '(/,a)', advance='no') '    excess returns                              '
        do k = 1, nh
            call vratio_test(xr, hs(k), vr, p)
            write(output_unit, '(f8.3,a,f4.2,a)', advance='no') vr, ' (', p, ')'
            if (hs(k) == 52) srow(ip, 6) = vr
            if (hs(k) == 52) srow(ip, 7) = p
            if (hs(k) == 260) srow(ip, 8) = vr
            if (hs(k) == 260) srow(ip, 9) = p
        end do
        write(output_unit, '(/,a)', advance='no') '    spliced price changes                       '
        do k = 1, nh
            call vratio_test(xa, hs(k), vr, p)
            write(output_unit, '(f8.3,a,f4.2,a)', advance='no') vr, ' (', p, ')'
        end do
        write(output_unit, '(a)') ''
        ! 3. term structure
        call slope_regression(ws, wd, d, bcoef, bse, r2)
        hl = -1
        if (bcoef > 0) hl = log(2.0_dp)/bcoef
        write(output_unit, '(a,f8.3,a,f6.2,a,f6.3,a,f7.2,a)') '  slope on d: coefficient (implied kappa/yr)', bcoef, &
            ' (NW t', bcoef/bse, '), R^2', r2, '; implied half-life', hl, ' years'
        srow(ip, 10) = bcoef
        srow(ip, 11) = bcoef/bse
        srow(ip, 12) = hl
    end subroutine study

    function itoa(k) result(s)
        integer, intent(in) :: k
        character(len=:), allocatable :: s
        character(len=12) :: t
        write(t, '(i0)') k
        s = trim(t)
    end function itoa

    integer function pmax_for(n) result(p)
        integer, intent(in) :: n
        p = int(12*(n/100.0_dp)**0.25_dp)
    end function pmax_for

    ! a constant (optional) and centered dummies for the months present (one dropped)
    function dummies(mo, const) result(d)
        integer, intent(in) :: mo(:)
        logical, intent(in) :: const
        real(dp), allocatable :: d(:, :)
        integer :: present_(12), c, m, j, n
        logical :: have(12)

        n = size(mo)
        have = .false.
        do j = 1, n
            have(mo(j)) = .true.
        end do
        c = 0
        present_ = 0
        if (seasonal) then
            do m = 1, 12
                if (have(m)) then
                    c = c + 1
                    present_(c) = m
                end if
            end do
            c = max(c - 1, 0)
        end if
        allocate(d(n, c + merge(1, 0, const)))
        j = merge(1, 0, const)
        if (const) d(:, 1) = 1
        do m = 1, c
            d(:, j + m) = merge(1.0_dp, 0.0_dp, mo == present_(m))
            d(:, j + m) = d(:, j + m) - sum(d(:, j + m))/n
        end do
    end function dummies

    ! Lo-MacKinlay variance ratio with overlapping sums and bias correction
    pure real(dp) function vratio(x, h) result(vr)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: h
        real(dp) :: mu, s1, sh, c(0:size(x)), mm
        integer :: n, t

        n = size(x)
        mu = sum(x)/n
        s1 = sum((x - mu)**2)/(n - 1)
        c(0) = 0
        do t = 1, n
            c(t) = c(t - 1) + x(t)
        end do
        sh = 0
        do t = h, n
            sh = sh + (c(t) - c(t - h) - h*mu)**2
        end do
        mm = h*(n - h + 1)*(1 - real(h, dp)/n)
        vr = sh/mm/s1
    end function vratio

    subroutine vratio_test(x, h, vr, p)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: h
        real(dp), intent(out) :: vr, p
        real(dp) :: xc(size(x)), u(size(x)), vs
        integer :: i_, cnt

        vr = vratio(x, h)
        xc = x - sum(x)/size(x)
        cnt = 0
        do i_ = 1, reps
            call random_number(u)
            vs = vratio(merge(xc, -xc, u < 0.5_dp), h)
            if (vs <= vr) cnt = cnt + 1
        end do
        p = (cnt + 1.0_dp)/(reps + 1)
    end subroutine vratio_test

    ! slope on [d, dummies with constant], Newey-West s.e. of the d coefficient
    subroutine slope_regression(y, x, dm, b1, se1, r2)
        real(dp), intent(in) :: y(:), x(:), dm(:, :)
        real(dp), intent(out) :: b1, se1, r2
        real(dp) :: xm(size(y), size(dm, 2) + 1), b(size(dm, 2) + 1), e(size(y)), se(size(dm, 2) + 1), &
            xx(size(dm, 2) + 1, size(dm, 2) + 1), xi(size(dm, 2) + 1, size(dm, 2) + 1), s(size(dm, 2) + 1, &
            size(dm, 2) + 1), g(size(dm, 2) + 1, size(y)), v(size(dm, 2) + 1, size(dm, 2) + 1), w
        integer :: n, k, l, lag, t
        logical :: okk

        n = size(y)
        k = size(dm, 2) + 1
        xm(:, 1) = x
        xm(:, 2:) = dm
        call coint_ols(xm, y, b, e, se, okk)
        b1 = b(1)
        r2 = 1 - sum(e**2)/sum((y - sum(y)/n)**2)
        xx = matmul(transpose(xm), xm)
        call inv(xx, xi)
        do t = 1, n
            g(:, t) = xm(t, :)*e(t)
        end do
        lag = int(4*(n/100.0_dp)**(2.0_dp/9))*4      ! longer for overlapping weekly slopes
        s = matmul(g, transpose(g))
        do l = 1, lag
            w = 1 - l/(lag + 1.0_dp)
            v = matmul(g(:, l + 1:n), transpose(g(:, 1:n - l)))
            s = s + w*(v + transpose(v))
        end do
        v = matmul(xi, matmul(s, xi))
        se1 = sqrt(max(v(1, 1), 0.0_dp))
    end subroutine slope_regression

    subroutine inv(a, ai)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ai(size(a, 1), size(a, 1))
        real(dp) :: w(size(a, 1), 2*size(a, 1)), t(2*size(a, 1)), piv
        integer :: n, c, r, p

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do c = 1, n
            w(c, n + c) = 1
        end do
        do c = 1, n
            p = c - 1 + maxloc(abs(w(c:n, c)), dim=1)
            if (p /= c) then
                t = w(c, :)
                w(c, :) = w(p, :)
                w(p, :) = t
            end if
            piv = w(c, c)
            w(c, :) = w(c, :)/piv
            do r = 1, n
                if (r /= c) w(r, :) = w(r, :) - w(r, c)*w(c, :)
            end do
        end do
        ai = w(:, n + 1:2*n)
    end subroutine inv

    subroutine summary()
        integer :: ip

        write(output_unit, '(/,a)') 'summary: spliced ADF t, p, half-life (yr) | excess ADF t, p | VR(52) p, VR(260) p ' &
            //'| slope on d: kappa/yr, NW t, implied half-life (yr)'
        do ip = 1, np
            write(output_unit, '(a6,f8.2,f7.3,f7.2,a,f7.2,f7.3,a,2(f7.2,f6.2),a,f7.2,f7.2,f7.2)') sname(ip), &
                srow(ip, 1:3), ' |', srow(ip, 4:5), ' |', srow(ip, 6:9), ' |', srow(ip, 10:12)
        end do
    end subroutine summary

end program commodity_meanrev

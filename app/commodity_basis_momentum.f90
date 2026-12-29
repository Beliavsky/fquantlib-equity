! Basis-momentum: the tests of Boons and Prado (2019), "Basis-momentum",
! Journal of Finance 74, 239-279 (SSRN 2587784), applied to our futures panels.
!
! usage: commodity_basis_momentum panel.txt[@YYYY-MM-DD] [panel2.txt ...] [--start YYYY-MM] [--end YYYY-MM]
!            [--skip K] [--min-n N] [--split YYYY-MM]
!
! The panels come from tools/futures_panel.py --daily with consecutive nearby
! columns (e.g. --tenors 1,2,3,4,5): years to last trade tau, delivery time
! tdel and price. An optional @YYYY-MM-DD after a path drops that panel's
! dates after the given day (unleaded gasoline before RBOB).
!
! Definitions (paper section I):
!   first nearby at the end of month t: the nearest contract whose last
!     trading day falls after month t+K (default K = 2: "expiration after
!     t+2", following Szymanowska et al. 2014) and that is still in the panel
!     at the end of month t+1; second and third nearby: the next two
!     contracts;
!   R1, R2: the month-(t+1) simple returns of the first and second nearby,
!     F(t+1)/F(t) - 1; nearby return R1, spreading return R1 - R2;
!   B  = F2/F1 - 1 and B2 = F3/F2 - 1 at the end of month t (basis, > 0 in
!     contango);
!   M  = prod(1 + R1) - 1 over months t-11..t (momentum), M2 likewise for R2;
!   BM = prod(1 + R1) - prod(1 + R2) over months t-11..t (basis-momentum);
!   Curv = sum of B2 - B over months t-11..t-1, Slope = B2(t-12) - B(t).
!
! Output, following the paper's tables:
!  1. High4, Mid and Low4 portfolios (four highest and lowest signals, equal
!     weights) on BM, B and M: annualized mean nearby and spreading returns in
!     %, t, Sharpe ratio (Table I); a month needs --min-n commodities (8);
!  2. pooled regressions of monthly nearby and spreading returns (in %) on
!     BM, B, M with time and commodity fixed effects, t from standard errors
!     clustered by month; model 7 also before and after --split (1986-01);
!     the decompositions into M and M2 and into Curv and Slope (Table II);
!  3. the factors (High4-minus-Low4 nearby returns on BM, B and M, the
!     spreading returns of BM High4-Low4 and of the B High4 and Low4
!     portfolios, the equal-weighted average nearby return) and the alphas
!     of the two BM factors against the Szymanowska et al. (2014) and Bakshi,
!     Gao and Rossi (2017) models, Newey-West t with one lag and the GRS test
!     (Table III);
!  4. High4-Low4 returns by decade (Internet Appendix Table IA.III).
program commodity_basis_momentum
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_dates, only: iso_day
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none

    integer, parameter :: maxc = 60
    character(len=512) :: arg
    character(len=512) :: paths(maxc)
    character(len=10) :: lastday(maxc)
    character(len=7) :: mstart, mend, msplit
    character(len=8) :: names(maxc)
    integer :: na, i, nc, minn, m0, nm, ms, me, mspl, kskip
    real(dp) :: nan
    ! (commodity, month): returns earned in month m, characteristics at the end of month m
    real(dp), allocatable :: r1(:, :), r2(:, :), bas(:, :), bas2(:, :), mom(:, :), mom2(:, :), bm(:, :), &
        curv(:, :), slope(:, :)

    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    na = command_argument_count()
    nc = 0
    mstart = '0000-00'
    mend = '9999-99'
    msplit = '1986-01'
    minn = 8
    kskip = 2
    i = 1
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--start')
            call get_command_argument(i + 1, arg)
            mstart = arg(1:7)
        case ('--end')
            call get_command_argument(i + 1, arg)
            mend = arg(1:7)
        case ('--split')
            call get_command_argument(i + 1, arg)
            msplit = arg(1:7)
        case ('--skip')
            call get_command_argument(i + 1, arg)
            read(arg, *) kskip
        case ('--min-n')
            call get_command_argument(i + 1, arg)
            read(arg, *) minn
        case default
            if (arg(1:2) == '--') then
                write(error_unit, '(2a)') 'unknown option ', trim(arg)
                error stop 1
            end if
            nc = nc + 1
            if (nc > maxc) error stop 'too many panels'
            lastday(nc) = '9999-99-99'
            if (index(arg, '@') > 0) then
                lastday(nc) = arg(index(arg, '@') + 1:)
                arg = arg(1:index(arg, '@') - 1)
            end if
            paths(nc) = arg
            i = i + 1
            cycle
        end select
        i = i + 2
    end do
    if (nc < 9) then
        write(error_unit, '(a)') 'usage: commodity_basis_momentum panel.txt[@YYYY-MM-DD] [panel2.txt ...] ' &
            //'(at least 9) [--start YYYY-MM] [--end YYYY-MM] [--skip K] [--min-n N] [--split YYYY-MM]'
        error stop 1
    end if
    m0 = 12*1900
    nm = 12*200
    allocate(r1(nc, nm), r2(nc, nm), bas(nc, nm), bas2(nc, nm), mom(nc, nm), mom2(nc, nm), bm(nc, nm), &
        curv(nc, nm), slope(nc, nm))
    r1 = nan
    r2 = nan
    bas = nan
    bas2 = nan
    mom = nan
    mom2 = nan
    bm = nan
    curv = nan
    slope = nan
    do i = 1, nc
        call load(i)
    end do
    ms = month_index(mstart, 13)
    me = month_index(mend, nm - 1)
    mspl = month_index(msplit, ms)
    write(output_unit, '(a)') 'Basis-momentum (Boons and Prado 2019) on the futures panels'
    write(output_unit, '(a,a7,a,a7,a,i0,a,i0)') 'formation months ', month_name(first_used()), ' to ', &
        month_name(last_used()), '; first nearby expires after month t+', kskip, '; commodities ', nc
    call sorts_and_factors()
    call pooled()

contains

    integer function month_index(s, dflt) result(k)
        character(len=*), intent(in) :: s
        integer, intent(in) :: dflt
        integer :: y, mo, io

        read(s(1:4), *, iostat=io) y
        if (io /= 0 .or. y < 1900 .or. y > 2099) then
            k = dflt
            return
        end if
        read(s(6:7), *, iostat=io) mo
        if (io /= 0) mo = 1
        k = 12*y + mo - 1 - m0 + 1
    end function month_index

    function month_name(k) result(s)
        integer, intent(in) :: k
        character(len=7) :: s
        integer :: mm

        mm = k - 1 + m0
        write(s, '(i4.4,a,i2.2)') mm/12, '-', mod(mm, 12) + 1
    end function month_name

    integer function day_month(d) result(k)
        integer, intent(in) :: d
        integer :: y, mo, dd

        call civil(d, y, mo, dd)
        k = 12*y + mo - 1 - m0 + 1
    end function day_month

    ! inverse of iso_day (day 1 = 0001-01-01)
    subroutine civil(d, y, mo, dd)
        integer, intent(in) :: d
        integer, intent(out) :: y, mo, dd
        integer :: z, era, doe, yoe, doy, mp

        z = d - 1 + 306              ! days since 0000-03-01
        era = z/146097
        doe = z - era*146097
        yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
        y = yoe + era*400
        doy = doe - (365*yoe + yoe/4 - yoe/100)
        mp = (5*doy + 2)/153
        dd = doy - (153*mp + 2)/5 + 1
        if (mp < 10) then
            mo = mp + 3
        else
            mo = mp - 9
        end if
        if (mo <= 2) y = y + 1
    end subroutine civil

    subroutine load(ic)
        integer, intent(in) :: ic
        type(s97_panel) :: pn
        logical :: ok
        integer, allocatable :: pos(:), mend_i(:)
        integer :: i, k, j, j2, jb, m, u, io, i2, d0, kk, s
        character(len=4096) :: line
        character(len=16) :: root
        real(dp) :: p1, p2, s1, s2

        call s97_read_panel(trim(paths(ic)), pn, ok, last=lastday(ic))
        if (.not. ok) then
            write(error_unit, '(2a)') 'cannot read ', trim(paths(ic))
            error stop 1
        end if
        allocate(pos(pn%m))
        pos = 0
        open(newunit=u, file=trim(paths(ic)), status='old', action='read')
        read(u, '(a)', iostat=io) line
        close(u)
        k = index(line, 'tenors')
        if (k > 0) read(line(k + 6:), *, iostat=io) pos
        do j = 1, pn%m
            if (pos(j) /= j) then
                write(error_unit, '(2a)') 'the columns must be nearby positions 1, 2, 3, ...: ', trim(paths(ic))
                error stop 1
            end if
        end do
        root = paths(ic)(index(paths(ic), '/', back=.true.) + 1:)
        root = root(index(root, '\', back=.true.) + 1:)
        if (index(root, '_') > 0) root = root(1:index(root, '_') - 1)
        names(ic) = root
        ! last date of each month with any price
        allocate(mend_i(nm))
        mend_i = 0
        do i = 1, pn%n
            if (all(ieee_is_nan(pn%y(i, :)))) cycle
            m = day_month(iso_day(pn%date(i)))
            if (m < 1 .or. m > nm) cycle
            mend_i(m) = i
        end do
        do m = 1, nm - 1
            i = mend_i(m)
            i2 = mend_i(m + 1)
            if (i == 0) cycle
            d0 = iso_day(pn%date(i))
            ! first nearby: expires after month m+K and is listed at the end of m+1
            jb = 0
            do j = 1, pn%m
                if (ieee_is_nan(pn%y(i, j))) cycle
                if (day_month(d0 + nint(pn%tau(i, j)*365.25_dp)) <= m + kskip) cycle
                if (i2 > 0) then
                    if (find(pn, i2, pn%tdel(i, j)) == 0) cycle
                end if
                jb = j
                exit
            end do
            if (jb == 0) cycle
            if (jb + 1 <= pn%m) then
                if (.not. ieee_is_nan(pn%y(i, jb + 1))) then
                    bas(ic, m) = exp(pn%y(i, jb + 1) - pn%y(i, jb)) - 1
                    if (jb + 2 <= pn%m) then
                        if (.not. ieee_is_nan(pn%y(i, jb + 2))) bas2(ic, m) = exp(pn%y(i, jb + 2) - pn%y(i, jb + 1)) - 1
                    end if
                end if
            end if
            if (i2 == 0) cycle
            j2 = find(pn, i2, pn%tdel(i, jb))
            r1(ic, m + 1) = exp(pn%y(i2, j2) - pn%y(i, jb)) - 1
            if (jb + 1 <= pn%m) then
                if (.not. ieee_is_nan(pn%y(i, jb + 1))) then
                    kk = find(pn, i2, pn%tdel(i, jb + 1))
                    if (kk > 0) r2(ic, m + 1) = exp(pn%y(i2, kk) - pn%y(i, jb + 1)) - 1
                end if
            end if
        end do
        do m = 13, nm
            if (any(ieee_is_nan(r1(ic, m - 11:m)))) cycle
            p1 = product(1 + r1(ic, m - 11:m))
            mom(ic, m) = p1 - 1
            if (any(ieee_is_nan(r2(ic, m - 11:m)))) cycle
            p2 = product(1 + r2(ic, m - 11:m))
            mom2(ic, m) = p2 - 1
            bm(ic, m) = p1 - p2
        end do
        do m = 13, nm
            if (ieee_is_nan(bas(ic, m)) .or. ieee_is_nan(bas2(ic, m - 12))) cycle
            if (any(ieee_is_nan(bas(ic, m - 11:m - 1))) .or. any(ieee_is_nan(bas2(ic, m - 11:m - 1)))) cycle
            s1 = sum(bas2(ic, m - 11:m - 1))
            s2 = sum(bas(ic, m - 11:m - 1))
            curv(ic, m) = s1 - s2
            slope(ic, m) = bas2(ic, m - 12) - bas(ic, m)
        end do
        s = 0
    end subroutine load

    integer function find(pn, i, td) result(j)
        type(s97_panel), intent(in) :: pn
        integer, intent(in) :: i
        real(dp), intent(in) :: td
        integer :: k

        j = 0
        do k = 1, pn%m
            if (ieee_is_nan(pn%y(i, k))) cycle
            if (abs(pn%tdel(i, k) - td) < 1.0e-4_dp) then
                j = k
                return
            end if
        end do
    end function find

    ! commodity c usable in formation month m: both next-month returns
    logical function has_ret(c, m)
        integer, intent(in) :: c, m

        has_ret = .false.
        if (m + 1 > nm) return
        has_ret = .not. (ieee_is_nan(r1(c, m + 1)) .or. ieee_is_nan(r2(c, m + 1)))
    end function has_ret

    real(dp) function signal(s, c, m) result(v)
        integer, intent(in) :: s, c, m

        select case (s)
        case (1)
            v = bm(c, m)
        case (2)
            v = bas(c, m)
        case default
            v = mom(c, m)
        end select
    end function signal

    integer function first_used() result(k)
        integer :: m, c, n

        k = ms
        do m = ms, me
            n = 0
            do c = 1, nc
                if (has_ret(c, m) .and. .not. ieee_is_nan(bm(c, m))) n = n + 1
            end do
            if (n >= minn) then
                k = m
                return
            end if
        end do
    end function first_used

    integer function last_used() result(k)
        integer :: m, c, n

        k = me
        do m = me, ms, -1
            n = 0
            do c = 1, nc
                if (has_ret(c, m) .and. .not. ieee_is_nan(bm(c, m))) n = n + 1
            end do
            if (n >= minn) then
                k = m
                return
            end if
        end do
    end function last_used

    ! ------------------------------------------------- sorts, factors, spanning

    ! High4/Mid/Low4 nearby and spreading returns (monthly, decimal) on signal s
    subroutine sort4(s, m, nb, sp)
        integer, intent(in) :: s, m
        real(dp), intent(out) :: nb(3), sp(3)
        real(dp) :: v(nc), a(nc), b(nc)
        integer :: idx(nc), n, c, i, j, t, g, cnt(3)

        nb = nan
        sp = nan
        n = 0
        do c = 1, nc
            if (.not. has_ret(c, m)) cycle
            if (ieee_is_nan(signal(s, c, m))) cycle
            n = n + 1
            v(n) = signal(s, c, m)
            a(n) = r1(c, m + 1)
            b(n) = r1(c, m + 1) - r2(c, m + 1)
        end do
        if (n < max(minn, 8)) return
        do i = 1, n
            idx(i) = i
        end do
        do i = 2, n
            t = idx(i)
            j = i - 1
            do while (j >= 1)
                if (v(idx(j)) <= v(t)) exit
                idx(j + 1) = idx(j)
                j = j - 1
            end do
            idx(j + 1) = t
        end do
        nb = 0
        sp = 0
        cnt = 0
        do i = 1, n
            if (i <= 4) then
                g = 3                     ! Low4
            else if (i > n - 4) then
                g = 1                     ! High4
            else
                g = 2
            end if
            nb(g) = nb(g) + a(idx(i))
            sp(g) = sp(g) + b(idx(i))
            cnt(g) = cnt(g) + 1
        end do
        nb = nb/max(cnt, 1)
        sp = sp/max(cnt, 1)
        if (cnt(2) == 0) then
            nb(2) = nan
            sp(2) = nan
        end if
    end subroutine sort4

    subroutine sorts_and_factors()
        character(len=14), parameter :: sname(3) = ['basis-momentum', 'basis         ', 'momentum      ']
        real(dp) :: nb(nm, 3, 3), sp(nm, 3, 3), avg(nm), x(nm), mb, tt, sh
        real(dp), allocatable :: f(:, :)
        integer :: s, m, g, c, n, d, dlo(7), dhi(7), k
        character(len=40) :: lab

        nb = nan
        sp = nan
        avg = nan
        do s = 1, 3
            do m = ms, me
                call sort4(s, m, nb(m, :, s), sp(m, :, s))
            end do
        end do
        do m = ms, me
            if (ieee_is_nan(nb(m, 1, 1))) cycle
            n = 0
            avg(m) = 0
            do c = 1, nc
                if (m + 1 > nm) cycle
                if (ieee_is_nan(r1(c, m + 1))) cycle
                avg(m) = avg(m) + r1(c, m + 1)
                n = n + 1
            end do
            avg(m) = avg(m)/n
        end do
        write(output_unit, '(/a)') '1. Portfolios sorted on the signal at the end of month t, returns in month t+1'
        write(output_unit, '(a)') '   (annualized mean %, t, annualized Sharpe ratio; High4 and Low4 = four highest ' &
            //'and lowest signals)'
        write(output_unit, '(a)') '                                   High4       Mid      Low4  High4-Low4' &
            //'          t    Sharpe   months'
        do k = 1, 2
            if (k == 1) then
                write(output_unit, '(a)') '   nearby returns'
            else
                write(output_unit, '(a)') '   spreading returns (first minus second nearby)'
            end if
            do s = 1, 3
                write(output_unit, '(5x,a14,10x)', advance='no') sname(s)
                do g = 1, 3
                    if (k == 1) then
                        call mean_t(nb(ms:me, g, s), 0, mb, tt, sh)
                    else
                        call mean_t(sp(ms:me, g, s), 0, mb, tt, sh)
                    end if
                    write(output_unit, '(f10.2)', advance='no') 1200*mb
                end do
                if (k == 1) then
                    x = nb(:, 1, s) - nb(:, 3, s)
                else
                    x = sp(:, 1, s) - sp(:, 3, s)
                end if
                call mean_t(x(ms:me), 0, mb, tt, sh)
                write(output_unit, '(f12.2,f11.2,f10.2,i9)') 1200*mb, tt, sh, count(.not. ieee_is_nan(x(ms:me)))
            end do
        end do
        write(output_unit, '(a)') '   (High4, Mid and Low4 t and Sharpe for basis-momentum:)'
        do k = 1, 2
            write(output_unit, '(5x,a14,10x)', advance='no') merge('nearby t      ', 'spreading t   ', k == 1)
            do g = 1, 3
                if (k == 1) then
                    call mean_t(nb(ms:me, g, 1), 0, mb, tt, sh)
                else
                    call mean_t(sp(ms:me, g, 1), 0, mb, tt, sh)
                end if
                write(output_unit, '(f10.2)', advance='no') tt
            end do
            write(output_unit, '(a)') ''
        end do

        ! factors: 1 BMnb, 2 BMspr, 3 Bnb, 4 Bspr High4, 5 Bspr Low4, 6 AVG, 7 Mnb
        allocate(f(nm, 7))
        f(:, 1) = nb(:, 1, 1) - nb(:, 3, 1)
        f(:, 2) = sp(:, 1, 1) - sp(:, 3, 1)
        f(:, 3) = nb(:, 1, 2) - nb(:, 3, 2)
        f(:, 4) = sp(:, 1, 2)
        f(:, 5) = sp(:, 3, 2)
        f(:, 6) = avg
        f(:, 7) = nb(:, 1, 3) - nb(:, 3, 3)
        call factor_tables(f)

        ! decades
        write(output_unit, '(/a)') '4. High4-Low4 returns by subperiod (annualized %, t in parentheses)'
        write(output_unit, '(a)') '                     basis-momentum              basis                   momentum'
        write(output_unit, '(a)') '                    nearby   spreading      nearby   spreading      nearby   spreading'
        dlo = [month_index('1960-01', 1), month_index('1970-01', 1), month_index('1980-01', 1), &
            month_index('1990-01', 1), month_index('2000-01', 1), month_index('2008-01', 1), month_index('2014-03', 1)]
        dhi = [month_index('1969-12', 1), month_index('1979-12', 1), month_index('1989-12', 1), &
            month_index('1999-12', 1), month_index('2007-12', 1), month_index('2014-02', 1), me]
        do d = 1, 7
            if (max(dlo(d), ms) > min(dhi(d), me)) cycle
            if (count(.not. ieee_is_nan(nb(max(dlo(d), ms):min(dhi(d), me), 1, 1))) < 24) cycle
            write(lab, '(a7,a,a7)') month_name(max(dlo(d), ms, first_used())), '-', month_name(min(dhi(d), me))
            write(output_unit, '(3x,a15)', advance='no') lab
            do s = 1, 3
                do k = 1, 2
                    if (k == 1) then
                        x = nb(:, 1, s) - nb(:, 3, s)
                    else
                        x = sp(:, 1, s) - sp(:, 3, s)
                    end if
                    call mean_t(x(max(dlo(d), ms):min(dhi(d), me)), 0, mb, tt, sh)
                    write(output_unit, '(f7.2,a,f5.1,a)', advance='no') 1200*mb, '(', tt, ')'
                end do
            end do
            write(output_unit, '(a)') ''
        end do
    end subroutine sorts_and_factors

    subroutine factor_tables(f)
        real(dp), intent(in) :: f(:, :)
        character(len=12), parameter :: fname(7) = ['BM nearby   ', 'BM spread   ', 'B nearby    ', &
            'B spr High4 ', 'B spr Low4  ', 'average     ', 'M nearby    ']
        integer, parameter :: models(3, 2) = reshape([3, 4, 5, 3, 6, 7], [3, 2])
        character(len=40), parameter :: mname(2) = ['Szymanowska et al. (2014): B nearby, B ', &
            'Bakshi, Gao and Rossi (2017): B nearby,']
        character(len=36), parameter :: mname2(2) = ['spreading High4, B spreading Low4   ', &
            'average, M nearby                   ']
        real(dp) :: y(size(f, 1), 2), x(size(f, 1), 4), b(4), t(4), r2, mb, sd, ac, cm(7, 7), alpha(2), &
            res(size(f, 1), 2), grs, pval
        integer :: k, j, n, m, md, i
        logical :: ok, keep(size(f, 1))

        keep = .false.
        do m = ms, me
            keep(m) = .not. any(ieee_is_nan(f(m, :)))
        end do
        n = count(keep)
        write(output_unit, '(/a,i0,a)') '3. Factors (annualized mean and s.d. %, monthly AR(1); ', n, ' months)'
        write(output_unit, '(a)') '                    mean      s.d.     AR(1)   correlations'
        do k = 1, 7
            mb = sum(pack(f(:, k), keep))/n
            sd = sqrt(sum((pack(f(:, k), keep) - mb)**2)/(n - 1))
            ac = sum((pack(f(2:, k), keep(2:) .and. keep(:size(f, 1) - 1)) - mb) &
                *(pack(f(:size(f, 1) - 1, k), keep(2:) .and. keep(:size(f, 1) - 1)) - mb))/(sd**2*(n - 1))
            write(output_unit, '(3x,a12,3f10.2)', advance='no') fname(k), 1200*mb, sqrt(12.0_dp)*100*sd, ac
            do j = 1, k - 1
                write(output_unit, '(f7.2)', advance='no') corr(pack(f(:, k), keep), pack(f(:, j), keep))
            end do
            write(output_unit, '(a)') ''
        end do
        cm = 0
        write(output_unit, '(/a)') '   alphas of the basis-momentum factors (annualized %, Newey-West t with 1 lag)'
        do md = 1, 2
            write(output_unit, '(3x,a,a)') trim(mname(md)), ' '//trim(mname2(md))
            do k = 1, 2
                n = 0
                do m = ms, me
                    if (.not. keep(m)) cycle
                    n = n + 1
                    y(n, k) = f(m, k)
                    x(n, 1) = 1
                    do j = 1, 3
                        x(n, j + 1) = f(m, models(j, md))
                    end do
                end do
                call ols_nw(x(1:n, 1:4), y(1:n, k), 1, b, t, r2, ok, res(1:n, k))
                alpha(k) = b(1)
                write(output_unit, '(5x,a12,a,f8.2,a,f6.2,a,3(f7.2,a,f5.1,a),a,f5.2)') fname(k), ' alpha', 1200*b(1), &
                    ' (', t(1), ')   betas', (b(i), '(', t(i), ')', i = 2, 4), '  R2', r2
            end do
            call grs_test(res(1:n, :), x(1:n, 2:4), alpha, grs, pval)
            write(output_unit, '(5x,a,f8.2,a,es9.2)') 'GRS F', grs, '   p', pval
        end do
    end subroutine factor_tables

    real(dp) function corr(a, b) result(r)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: ma, mb

        ma = sum(a)/size(a)
        mb = sum(b)/size(b)
        r = sum((a - ma)*(b - mb))/sqrt(sum((a - ma)**2)*sum((b - mb)**2))
    end function corr

    ! Gibbons, Ross and Shanken (1989): N alphas, L factors, T months
    subroutine grs_test(e, fac, alpha, f, p)
        real(dp), intent(in) :: e(:, :), fac(:, :), alpha(:)
        real(dp), intent(out) :: f, p
        real(dp) :: sig(size(e, 2), size(e, 2)), si(size(e, 2), size(e, 2)), om(size(fac, 2), size(fac, 2)), &
            oi(size(fac, 2), size(fac, 2)), mu(size(fac, 2)), d(size(fac, 1), size(fac, 2)), q1, q2
        integer :: t, nn, l
        logical :: ok

        t = size(e, 1)
        nn = size(e, 2)
        l = size(fac, 2)
        sig = matmul(transpose(e), e)/(t - l - 1)
        mu = sum(fac, 1)/t
        do nn = 1, l
            d(:, nn) = fac(:, nn) - mu(nn)
        end do
        nn = size(e, 2)
        om = matmul(transpose(d), d)/(t - 1)
        call inv(sig, si, ok)
        call inv(om, oi, ok)
        q1 = dot_product(alpha, matmul(si, alpha))
        q2 = dot_product(mu, matmul(oi, mu))
        f = real(t - nn - l, dp)/nn*q1/(1 + q2)
        p = fdist_upper(f, real(nn, dp), real(t - nn - l, dp))
    end subroutine grs_test

    ! upper tail of the F distribution via the regularized incomplete beta
    real(dp) function fdist_upper(f, d1, d2) result(p)
        real(dp), intent(in) :: f, d1, d2

        p = betai(d2/2, d1/2, d2/(d2 + d1*f))
    end function fdist_upper

    real(dp) function betai(a, b, x) result(r)
        real(dp), intent(in) :: a, b, x
        real(dp) :: bt

        if (x <= 0) then
            r = 0
            return
        else if (x >= 1) then
            r = 1
            return
        end if
        bt = exp(log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a*log(x) + b*log(1 - x))
        if (x < (a + 1)/(a + b + 2)) then
            r = bt*betacf(a, b, x)/a
        else
            r = 1 - bt*betacf(b, a, 1 - x)/b
        end if
    end function betai

    real(dp) function betacf(a, b, x) result(h)
        real(dp), intent(in) :: a, b, x
        real(dp), parameter :: fpmin = 1.0e-300_dp, eps = 1.0e-15_dp
        real(dp) :: qab, qap, qam, c, d, aa, del
        integer :: m, m2

        qab = a + b
        qap = a + 1
        qam = a - 1
        c = 1
        d = 1 - qab*x/qap
        if (abs(d) < fpmin) d = fpmin
        d = 1/d
        h = d
        do m = 1, 1000
            m2 = 2*m
            aa = m*(b - m)*x/((qam + m2)*(a + m2))
            d = 1 + aa*d
            if (abs(d) < fpmin) d = fpmin
            c = 1 + aa/c
            if (abs(c) < fpmin) c = fpmin
            d = 1/d
            h = h*d*c
            aa = -(a + m)*(qab + m)*x/((a + m2)*(qap + m2))
            d = 1 + aa*d
            if (abs(d) < fpmin) d = fpmin
            c = 1 + aa/c
            if (abs(c) < fpmin) c = fpmin
            d = 1/d
            del = d*c
            h = h*del
            if (abs(del - 1) < eps) exit
        end do
    end function betacf

    ! mean of a series with NaN gaps, its t (Newey-West with lag nl; 0 = iid), annualized Sharpe
    subroutine mean_t(x, nl, mb, t, sh)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: nl
        real(dp), intent(out) :: mb, t, sh
        real(dp) :: y(size(x)), s, g
        integer :: n, i, l

        n = 0
        do i = 1, size(x)
            if (ieee_is_nan(x(i))) cycle
            n = n + 1
            y(n) = x(i)
        end do
        if (n < 12) then
            mb = nan
            t = nan
            sh = nan
            return
        end if
        mb = sum(y(1:n))/n
        y(1:n) = y(1:n) - mb
        s = sum(y(1:n)**2)/n
        sh = mb/sqrt(sum(y(1:n)**2)/(n - 1))*sqrt(12.0_dp)
        do l = 1, min(nl, n - 1)
            g = sum(y(l + 1:n)*y(1:n - l))/n
            s = s + 2*(1 - l/(nl + 1.0_dp))*g
        end do
        if (nl == 0) s = s*n/(n - 1)
        t = mb/sqrt(s/n)
    end subroutine mean_t

    ! OLS with Newey-West t (nl lags), R2 and residuals
    subroutine ols_nw(x, y, nl, b, t, r2, ok, e)
        real(dp), intent(in) :: x(:, :), y(:)
        integer, intent(in) :: nl
        real(dp), intent(out) :: b(size(x, 2)), t(size(x, 2)), r2, e(size(y))
        logical, intent(out) :: ok
        real(dp) :: xi(size(x, 2), size(x, 2)), g(size(x, 2), size(y)), s(size(x, 2), size(x, 2)), &
            v(size(x, 2), size(x, 2)), w
        integer :: n, k, l, i

        n = size(y)
        k = size(x, 2)
        call inv(matmul(transpose(x), x), xi, ok)
        if (.not. ok) return
        b = matmul(xi, matmul(transpose(x), y))
        e = y - matmul(x, b)
        r2 = 1 - sum(e**2)/sum((y - sum(y)/n)**2)
        do i = 1, n
            g(:, i) = x(i, :)*e(i)
        end do
        s = matmul(g, transpose(g))
        do l = 1, min(nl, n - 1)
            w = 1 - l/(nl + 1.0_dp)
            v = matmul(g(:, l + 1:n), transpose(g(:, 1:n - l)))
            s = s + w*(v + transpose(v))
        end do
        v = matmul(xi, matmul(s, xi))
        do i = 1, k
            t(i) = b(i)/sqrt(max(v(i, i), 1.0e-300_dp))
        end do
    end subroutine ols_nw

    ! ---------------------------------------------------- pooled regressions

    subroutine pooled()
        ! regressor sets: 1 BM, 2 B, 3 M, 4 M2, 5 Curv, 6 Slope
        integer, parameter :: nmod = 11
        logical, parameter :: use(6, nmod) = reshape([ &
            .true., .false., .false., .false., .false., .false., &   ! (1)
            .true., .false., .false., .false., .false., .false., &   ! (2) time FE
            .true., .false., .false., .false., .false., .false., &   ! (3) commodity FE
            .true., .false., .false., .false., .false., .false., &   ! (4) both
            .false., .true., .false., .false., .false., .false., &   ! (5)
            .false., .false., .true., .false., .false., .false., &   ! (6)
            .true., .true., .true., .false., .false., .false., &     ! (7)
            .true., .true., .true., .false., .false., .false., &     ! (7a) before split
            .true., .true., .true., .false., .false., .false., &     ! (7b) after split
            .false., .false., .true., .true., .false., .false., &    ! C: M, M2
            .false., .false., .false., .false., .true., .true.], [6, nmod])
        logical, parameter :: tfe(nmod) = [.false., .true., .false., .true., .true., .true., .true., .true., &
            .true., .true., .true.]
        logical, parameter :: cfe(nmod) = [.false., .false., .true., .true., .true., .true., .true., .true., &
            .true., .true., .true.]
        character(len=6), parameter :: vname(6) = ['BM    ', 'B     ', 'M     ', 'M2    ', 'Curv  ', 'Slope ']
        character(len=6), parameter :: mlab(nmod) = ['(1)   ', '(2)   ', '(3)   ', '(4)   ', '(5)   ', '(6)   ', &
            '(7)   ', '(7a)  ', '(7b)  ', 'C: M  ', 'C: Cv ']
        real(dp) :: est(6, nmod), tst(6, nmod), r2(nmod), sdv(6)
        integer :: h, k, v, lo, hi, nobs(nmod)

        write(output_unit, '(/a)') '2. Pooled regressions of month-(t+1) returns (in %) on characteristics at t'
        write(output_unit, '(a)') '   (t from standard errors clustered by month; fixed effects as marked)'
        do h = 1, 2
            est = nan
            tst = nan
            r2 = nan
            do k = 1, nmod
                lo = ms
                hi = me
                if (k == 8) hi = mspl - 1
                if (k == 9) lo = mspl
                call panel_reg(h, use(:, k), tfe(k), cfe(k), lo, hi, est(:, k), tst(:, k), r2(k), nobs(k))
            end do
            if (h == 1) then
                write(output_unit, '(/a)') '   nearby returns'
            else
                write(output_unit, '(/a)') '   spreading returns'
            end if
            write(output_unit, '(9x,11a9)') mlab
            do v = 1, 6
                if (all(ieee_is_nan(est(v, :)))) cycle
                write(output_unit, '(3x,a6)', advance='no') vname(v)
                do k = 1, nmod
                    if (ieee_is_nan(est(v, k))) then
                        write(output_unit, '(a9)', advance='no') ''
                    else
                        write(output_unit, '(f9.2)', advance='no') est(v, k)
                    end if
                end do
                write(output_unit, '(a)') ''
                write(output_unit, '(9x)', advance='no')
                do k = 1, nmod
                    if (ieee_is_nan(tst(v, k))) then
                        write(output_unit, '(a9)', advance='no') ''
                    else
                        write(output_unit, '(2x,a,f5.2,a)', advance='no') '(', tst(v, k), ')'
                    end if
                end do
                write(output_unit, '(a)') ''
            end do
            write(output_unit, '(3x,a6,11(6x,a3))') 'time  ', (merge('Yes', 'No ', tfe(k)), k = 1, nmod)
            write(output_unit, '(3x,a6,11(6x,a3))') 'comm. ', (merge('Yes', 'No ', cfe(k)), k = 1, nmod)
            write(output_unit, '(3x,a6,11f9.2)') 'R2    ', r2
            write(output_unit, '(3x,a6,11i9)') 'obs   ', nobs
        end do
        call char_sd(sdv)
        write(output_unit, '(/a,6(1x,a,f7.4))') '   pooled s.d. of the characteristics:', &
            (trim(vname(v)), sdv(v), v = 1, 6)
    end subroutine pooled

    subroutine char_sd(sdv)
        real(dp), intent(out) :: sdv(6)
        real(dp) :: z(nc*nm)
        integer :: v, c, m, n

        do v = 1, 6
            n = 0
            do c = 1, nc
                do m = ms, me
                    if (.not. has_ret(c, m)) cycle
                    if (ieee_is_nan(charv(v, c, m))) cycle
                    n = n + 1
                    z(n) = charv(v, c, m)
                end do
            end do
            sdv(v) = sqrt(sum((z(1:n) - sum(z(1:n))/n)**2)/(n - 1))
        end do
    end subroutine char_sd

    real(dp) function charv(v, c, m) result(x)
        integer, intent(in) :: v, c, m

        select case (v)
        case (1)
            x = bm(c, m)
        case (2)
            x = bas(c, m)
        case (3)
            x = mom(c, m)
        case (4)
            x = mom2(c, m)
        case (5)
            x = curv(c, m)
        case default
            x = slope(c, m)
        end select
    end function charv

    ! pooled OLS with optional two-way fixed effects (alternating projections),
    ! standard errors clustered by month; returns in %
    subroutine panel_reg(h, use, tfe, cfe, lo, hi, est, tst, rsq, nobs)
        integer, intent(in) :: h, lo, hi
        logical, intent(in) :: use(6), tfe, cfe
        real(dp), intent(out) :: est(6), tst(6), rsq
        integer, intent(out) :: nobs
        real(dp), allocatable :: y(:), x(:, :), y0(:)
        integer, allocatable :: gt(:), gc(:)
        real(dp) :: xi(6, 6), s(6, 6), v(6, 6), b(6), sc(6), ssr, sst
        integer :: k, n, c, m, j, i, it, cap
        logical :: ok

        est = nan
        tst = nan
        rsq = nan
        k = count(use)
        cap = nc*(hi - lo + 1)
        allocate(y(cap), x(cap, 6), gt(cap), gc(cap))
        n = 0
        do m = lo, hi
            do c = 1, nc
                if (.not. has_ret(c, m)) cycle
                j = 0
                ok = .true.
                do i = 1, 6
                    if (.not. use(i)) cycle
                    j = j + 1
                    x(n + 1, j) = charv(i, c, m)
                    if (ieee_is_nan(x(n + 1, j))) ok = .false.
                end do
                if (.not. ok) cycle
                n = n + 1
                if (h == 1) then
                    y(n) = 100*r1(c, m + 1)
                else
                    y(n) = 100*(r1(c, m + 1) - r2(c, m + 1))
                end if
                gt(n) = m
                gc(n) = c
            end do
        end do
        nobs = n
        if (n < 50) return
        y0 = y(1:n)
        sst = sum((y0 - sum(y0)/n)**2)
        ! demean
        if (.not. tfe .and. .not. cfe) then
            y(1:n) = y(1:n) - sum(y(1:n))/n
            do j = 1, k
                x(1:n, j) = x(1:n, j) - sum(x(1:n, j))/n
            end do
        else
            do it = 1, 1000
                sc(1) = 0
                if (tfe) call demean(y(1:n), gt(1:n), lo, hi, sc(1))
                if (cfe) call demean(y(1:n), gc(1:n), 1, nc, sc(1))
                do j = 1, k
                    if (tfe) call demean(x(1:n, j), gt(1:n), lo, hi, sc(1))
                    if (cfe) call demean(x(1:n, j), gc(1:n), 1, nc, sc(1))
                end do
                if (.not. (tfe .and. cfe)) exit
                if (sc(1) < 1.0e-14_dp) exit
            end do
        end if
        call inv(matmul(transpose(x(1:n, 1:k)), x(1:n, 1:k)), xi(1:k, 1:k), ok)
        if (.not. ok) return
        b(1:k) = matmul(xi(1:k, 1:k), matmul(transpose(x(1:n, 1:k)), y(1:n)))
        y(1:n) = y(1:n) - matmul(x(1:n, 1:k), b(1:k))      ! residuals
        ssr = sum(y(1:n)**2)
        rsq = 1 - ssr/sst
        ! clustered by month
        s = 0
        i = 1
        do m = lo, hi
            sc(1:k) = 0
            do j = 1, n
                if (gt(j) == m) sc(1:k) = sc(1:k) + x(j, 1:k)*y(j)
            end do
            do j = 1, k
                s(j, 1:k) = s(j, 1:k) + sc(j)*sc(1:k)
            end do
        end do
        v(1:k, 1:k) = matmul(xi(1:k, 1:k), matmul(s(1:k, 1:k), xi(1:k, 1:k)))
        j = 0
        do i = 1, 6
            if (.not. use(i)) cycle
            j = j + 1
            est(i) = b(j)
            tst(i) = b(j)/sqrt(max(v(j, j), 1.0e-300_dp))
        end do
    end subroutine panel_reg

    ! subtract group means; adds the largest absolute change to dmax
    subroutine demean(z, g, glo, ghi, dmax)
        real(dp), intent(inout) :: z(:)
        integer, intent(in) :: g(:), glo, ghi
        real(dp), intent(inout) :: dmax
        real(dp) :: sm(glo:ghi)
        integer :: cnt(glo:ghi), i

        sm = 0
        cnt = 0
        do i = 1, size(z)
            sm(g(i)) = sm(g(i)) + z(i)
            cnt(g(i)) = cnt(g(i)) + 1
        end do
        where (cnt > 0) sm = sm/cnt
        do i = 1, size(z)
            z(i) = z(i) - sm(g(i))
        end do
        dmax = max(dmax, maxval(abs(sm), mask=cnt > 0))
    end subroutine demean

    subroutine inv(a, ai, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ai(size(a, 1), size(a, 1))
        logical, intent(out) :: ok
        real(dp) :: w(size(a, 1), 2*size(a, 1)), t(2*size(a, 1)), piv, sc
        integer :: n, c, r, p

        n = size(a, 1)
        ok = .false.
        sc = maxval(abs(a))
        if (.not. sc > 0) return
        w = 0
        w(:, 1:n) = a
        do c = 1, n
            w(c, n + c) = 1
        end do
        do c = 1, n
            p = c - 1 + maxloc(abs(w(c:n, c)), dim=1)
            if (abs(w(p, c)) < 1.0e-13_dp*sc) return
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
        ok = .true.
    end subroutine inv

end program commodity_basis_momentum

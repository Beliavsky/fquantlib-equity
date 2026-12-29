! Relative basis and the expected returns of commodity futures: the rule of
! Gu, Kang, Lou and Tang (2024), "Relative Basis and the Expected Returns of
! Commodity Futures" (SSRN 3404561), applied to our futures panels.
!
! usage: commodity_relbasis panel.txt[@YYYY-MM-DD] [panel2.txt ...] [--start YYYY-MM] [--end YYYY-MM]
!            [--min-n N] [--deseason]
!
! The panels come from tools/futures_panel.py --daily: columns of nearby
! contracts (positions in the header line "tenors 1 2 3 ..."; the first three
! must be positions 1, 2, 3) with years to last trade tau, delivery time tdel
! and price. The panels already roll out of a contract before its delivery
! period, which defines which contracts are listed. An optional @YYYY-MM-DD
! after a path drops that panel's dates after the given day (e.g. unleaded
! gasoline before RBOB starts).
!
! At the end of each month t (the panel's last date in the month with the
! first three columns priced):
!   TradtBasis = (ln F1 - ln F2)/(T2 - T1)                         (paper eq. 2)
!   RelatBasis = TradtBasis - (ln F2 - ln F3)/(T3 - T2)            (paper eq. 3)
!   ResidBasis = intercept + residual of the month's cross-sectional
!                regression of TradtBasis on RelatBasis            (paper eq. 4)
! with T in years. The return of month t+1 is that of the nearest contract
! that is still listed at the end of month t+1 (the paper's "nearest contract
! that does not expire in month t+1", with the panel's roll as expiry),
! F(t+1)/F(t) - 1; the next-quarter return compounds months t+1..t+3 of this
! rolled position. Momentum is the compounded return of the rolled position
! over months t-11..t; BasisMom is Momentum minus the same for the next
! deferred contract (Boons and Prado 2019). The paper's smoothed hedging
! pressure (CFTC positions) and inventory tests are not reproduced.
!
! Output, following the paper's tables:
!  1. by commodity: months, means and s.d. of RelatBasis, TradtBasis and the
!     monthly return, AR(1) of the two bases and the share of RelatBasis
!     variance explained by calendar-month dummies (the curve's seasonal);
!     average cross-sectional correlations; pooled autocorrelations (lags
!     1-6) of the within-commodity demeaned bases (Table 1);
!  2. Fama-MacBeth regressions of next-month and next-quarter returns on the
!     bases with Momentum and BasisMom, Newey-West t with 12 lags (Table 3);
!  3. equal-weighted tercile portfolios on each basis, P3-P1 (Table 4);
!  4. alphas of the P3-P1 portfolios on the market (equal-weighted average
!     return), momentum and basis-momentum tercile factors and the other
!     bases' P3-P1 portfolios (Table 5).
! --deseason (a diagnostic, not in the paper) subtracts from each commodity's
! RelatBasis and TradtBasis their mean in that calendar month over the
! sample, removing the part of the curve's shape that the delivery calendar
! fixes in advance (in-sample means, so it is not a tradable rule).
! A month enters a cross-section only with at least --min-n commodities
! (default 6), and a regression only with two more commodities than
! coefficients.
program commodity_relbasis
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_dates, only: iso_day
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none

    integer, parameter :: maxc = 40, nlag = 12
    character(len=512) :: arg
    character(len=512) :: paths(maxc)
    character(len=10) :: lastday(maxc)
    character(len=7) :: mstart, mend
    character(len=8) :: names(maxc)
    integer :: na, i, nc, minn, m0, m1, nm, ms, me
    logical :: deseason
    real(dp) :: nan
    ! (commodity, month) arrays; month index 1..nm from m0
    real(dp), allocatable :: rb(:, :), tb(:, :), rd(:, :), mom(:, :), bmom(:, :), r1(:, :), rq(:, :), &
        ret(:, :), ret2(:, :)

    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    na = command_argument_count()
    nc = 0
    mstart = '0000-00'
    mend = '9999-99'
    minn = 6
    deseason = .false.
    i = 1
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--deseason')
            deseason = .true.
            i = i + 1
            cycle
        case ('--start')
            call get_command_argument(i + 1, arg)
            mstart = arg(1:7)
        case ('--end')
            call get_command_argument(i + 1, arg)
            mend = arg(1:7)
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
    if (nc < 3) then
        write(error_unit, '(a)') 'usage: commodity_relbasis panel.txt[@YYYY-MM-DD] [panel2.txt ...] ' &
            //'[--start YYYY-MM] [--end YYYY-MM] [--min-n N] [--deseason]'
        error stop 1
    end if

    ! month grid 1900-01 .. 2099-12, trimmed later
    m0 = 12*1900
    m1 = 12*2100 - 1
    nm = m1 - m0 + 1
    allocate(rb(nc, nm), tb(nc, nm), rd(nc, nm), mom(nc, nm), bmom(nc, nm), r1(nc, nm), rq(nc, nm), &
        ret(nc, nm), ret2(nc, nm))
    rb = nan
    tb = nan
    rd = nan
    mom = nan
    bmom = nan
    r1 = nan
    rq = nan
    ret = nan
    ret2 = nan
    do i = 1, nc
        call load(i)
    end do
    ms = month_index(mstart, 1)
    me = month_index(mend, nm)
    if (deseason) call remove_seasonal()
    call residual_basis()
    write(output_unit, '(a)') 'Relative basis (Gu, Kang, Lou and Tang 2024) on the futures panels'
    if (deseason) write(output_unit, '(a)') 'bases net of each commodity''s calendar-month means (--deseason)'
    write(output_unit, '(a,a7,a,a7,a)') 'formation months ', month_name(ms), ' to ', month_name(me), &
        ' (returns through the following month or quarter)'
    call table1()
    call table3()
    call table45()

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

    ! month index of the calendar month containing iso day d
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
        integer :: i, k, j, j2, m, u, io, kk, i2
        character(len=4096) :: line
        character(len=16) :: root
        real(dp) :: r, cum1, cum2
        logical :: all12

        call s97_read_panel(trim(paths(ic)), pn, ok, last=lastday(ic))
        if (.not. ok) then
            write(error_unit, '(2a)') 'cannot read ', trim(paths(ic))
            error stop 1
        end if
        ! contract positions from the header
        allocate(pos(pn%m))
        pos = 0
        open(newunit=u, file=trim(paths(ic)), status='old', action='read')
        read(u, '(a)', iostat=io) line
        close(u)
        k = index(line, 'tenors')
        if (k > 0) then
            read(line(k + 6:), *, iostat=io) pos
        end if
        if (any(pos(1:min(3, pn%m)) /= [1, 2, 3]) .or. pn%m < 3) then
            write(error_unit, '(2a)') 'the first three columns must be nearby positions 1, 2, 3: ', trim(paths(ic))
            error stop 1
        end if
        root = paths(ic)(index(paths(ic), '/', back=.true.) + 1:)
        root = root(index(root, '\', back=.true.) + 1:)
        if (index(root, '_') > 0) root = root(1:index(root, '_') - 1)
        names(ic) = root
        ! last date of each month with the first three columns priced
        allocate(mend_i(nm))
        mend_i = 0
        do i = 1, pn%n
            if (any(ieee_is_nan(pn%y(i, 1:3)))) cycle
            m = day_month(iso_day(pn%date(i)))
            if (m < 1 .or. m > nm) cycle
            mend_i(m) = i
        end do
        do m = 1, nm
            i = mend_i(m)
            if (i == 0) cycle
            if (pn%tau(i, 2) > pn%tau(i, 1) + 1.0e-3_dp .and. pn%tau(i, 3) > pn%tau(i, 2) + 1.0e-3_dp) then
                tb(ic, m) = (pn%y(i, 1) - pn%y(i, 2))/(pn%tau(i, 2) - pn%tau(i, 1))
                rb(ic, m) = tb(ic, m) - (pn%y(i, 2) - pn%y(i, 3))/(pn%tau(i, 3) - pn%tau(i, 2))
            end if
            if (m == nm) cycle
            i2 = mend_i(m + 1)
            if (i2 == 0) cycle
            ! nearest contract still listed at the end of month t+1
            do j = 1, pn%m
                if (ieee_is_nan(pn%y(i, j))) cycle
                j2 = find(pn, i2, pn%tdel(i, j))
                if (j2 == 0) cycle
                ret(ic, m + 1) = exp(pn%y(i2, j2) - pn%y(i, j)) - 1
                ! the next deferred contract, if it is the adjacent position
                if (j < pn%m) then
                    if (pos(j + 1) == pos(j) + 1 .and. .not. ieee_is_nan(pn%y(i, j + 1))) then
                        kk = find(pn, i2, pn%tdel(i, j + 1))
                        if (kk > 0) ret2(ic, m + 1) = exp(pn%y(i2, kk) - pn%y(i, j + 1)) - 1
                    end if
                end if
                exit
            end do
        end do
        ! forward returns and momentum aligned to the formation month
        do m = 1, nm
            if (m + 1 <= nm) r1(ic, m) = ret(ic, m + 1)
            if (m + 3 <= nm) then
                if (.not. any(ieee_is_nan(ret(ic, m + 1:m + 3)))) &
                    rq(ic, m) = product(1 + ret(ic, m + 1:m + 3)) - 1
            end if
            if (m >= 12) then
                all12 = .not. any(ieee_is_nan(ret(ic, m - 11:m)))
                if (all12) then
                    cum1 = product(1 + ret(ic, m - 11:m)) - 1
                    mom(ic, m) = cum1
                    if (.not. any(ieee_is_nan(ret2(ic, m - 11:m)))) then
                        cum2 = product(1 + ret2(ic, m - 11:m)) - 1
                        bmom(ic, m) = cum1 - cum2
                    end if
                end if
            end if
        end do
        r = 0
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

    ! commodities usable in month m: both bases, the next-month return
    logical function usable(c, m)
        integer, intent(in) :: c, m

        usable = .not. (ieee_is_nan(rb(c, m)) .or. ieee_is_nan(tb(c, m)) .or. ieee_is_nan(r1(c, m)))
    end function usable

    subroutine remove_seasonal()
        integer :: c, m, mo, cnt(12)
        real(dp) :: sr(12), st(12)

        do c = 1, nc
            cnt = 0
            sr = 0
            st = 0
            do m = ms, me
                if (.not. usable(c, m)) cycle
                mo = mod(m - 1 + m0, 12) + 1
                cnt(mo) = cnt(mo) + 1
                sr(mo) = sr(mo) + rb(c, m)
                st(mo) = st(mo) + tb(c, m)
            end do
            do m = 1, nm
                mo = mod(m - 1 + m0, 12) + 1
                if (cnt(mo) == 0) then
                    rb(c, m) = nan
                    tb(c, m) = nan
                else
                    rb(c, m) = rb(c, m) - sr(mo)/cnt(mo)
                    tb(c, m) = tb(c, m) - st(mo)/cnt(mo)
                end if
            end do
        end do
    end subroutine remove_seasonal

    subroutine residual_basis()
        integer :: m, c, n
        real(dp) :: xb, yb, sxy, sxx, b

        do m = 1, nm
            n = 0
            xb = 0
            yb = 0
            do c = 1, nc
                if (ieee_is_nan(rb(c, m)) .or. ieee_is_nan(tb(c, m))) cycle
                n = n + 1
                xb = xb + rb(c, m)
                yb = yb + tb(c, m)
            end do
            if (n < 3) cycle
            xb = xb/n
            yb = yb/n
            sxy = 0
            sxx = 0
            do c = 1, nc
                if (ieee_is_nan(rb(c, m)) .or. ieee_is_nan(tb(c, m))) cycle
                sxy = sxy + (rb(c, m) - xb)*(tb(c, m) - yb)
                sxx = sxx + (rb(c, m) - xb)**2
            end do
            if (sxx <= 0) cycle
            b = sxy/sxx
            do c = 1, nc
                if (ieee_is_nan(rb(c, m)) .or. ieee_is_nan(tb(c, m))) cycle
                rd(c, m) = tb(c, m) - b*rb(c, m)      ! intercept + residual
            end do
        end do
    end subroutine residual_basis

    ! ---------------------------------------------------------------- Table 1

    subroutine table1()
        integer :: c, m, n, k, l, nn(6), mo
        real(dp) :: x(nm), y(nm), z(nm), mb, sb, mt, st, mr, sr, a1r, a1t, seas, ac(3, 6), &
            cor(10), ncor, v(5, nc), cm(5, 5), d(3, nc, nm), num(3, 6), den(3), mbar
        logical :: okm(nm)
        integer :: cnt(12)
        real(dp) :: msum(12)

        write(output_unit, '(/a)') '1. Summary by commodity (bases annualized, returns monthly)'
        write(output_unit, '(a)') '   commodity  months  first    last     RelatB mean    s.d.  TradtB mean    s.d.' &
            //'  return mean    s.d.  AR1 RelatB  AR1 TradtB  RelatB seasonal R2'
        do c = 1, nc
            n = 0
            do m = ms, me
                if (.not. usable(c, m)) cycle
                n = n + 1
                x(n) = rb(c, m)
                y(n) = tb(c, m)
                z(n) = r1(c, m)
            end do
            if (n < 24) cycle
            call meansd(x(1:n), mb, sb)
            call meansd(y(1:n), mt, st)
            call meansd(z(1:n), mr, sr)
            a1r = ar1(rb(c, ms:me))
            a1t = ar1(tb(c, ms:me))
            ! calendar-month dummies: share of variance of the monthly means
            cnt = 0
            msum = 0
            do m = ms, me
                if (.not. usable(c, m)) cycle
                mo = mod(m - 1 + m0, 12) + 1
                cnt(mo) = cnt(mo) + 1
                msum(mo) = msum(mo) + rb(c, m)
            end do
            seas = 0
            do m = ms, me
                if (.not. usable(c, m)) cycle
                mo = mod(m - 1 + m0, 12) + 1
                seas = seas + (msum(mo)/cnt(mo) - mb)**2
            end do
            seas = seas/(sb**2*(n - 1))
            write(output_unit, '(3x,a8,i8,2x,a7,2x,a7,2(f13.3,f8.3),f13.4,f8.4,2f12.2,f16.2)') names(c), n, &
                month_name(first_month(c)), month_name(last_month(c)), mb, sb, mt, st, mr, sr, a1r, a1t, seas
        end do
        ! average cross-sectional correlations: RelatB, TradtB, ResidB, Mom, BasisMom
        cor = 0
        ncor = 0
        do m = ms, me
            n = 0
            do c = 1, nc
                if (.not. usable(c, m)) cycle
                if (ieee_is_nan(rd(c, m)) .or. ieee_is_nan(mom(c, m)) .or. ieee_is_nan(bmom(c, m))) cycle
                n = n + 1
                v(:, n) = [rb(c, m), tb(c, m), rd(c, m), mom(c, m), bmom(c, m)]
            end do
            if (n < minn) cycle
            call corrmat(v(:, 1:n), cm)
            if (any(ieee_is_nan(cm))) cycle
            k = 0
            do l = 1, 4
                do n = l + 1, 5
                    k = k + 1
                    cor(k) = cor(k) + cm(l, n)
                end do
            end do
            ncor = ncor + 1
        end do
        write(output_unit, '(/a,i0,a)') '   average cross-sectional correlations (', nint(ncor), ' months)'
        write(output_unit, '(a)') '                TradtB  ResidB     Mom  BasisMom'
        write(output_unit, '(a,4f8.2)') '   RelatB    ', cor(1:4)/ncor
        write(output_unit, '(a,8x,3f8.2)') '   TradtB    ', cor(5:7)/ncor
        write(output_unit, '(a,16x,2f8.2)') '   ResidB    ', cor(8:9)/ncor
        write(output_unit, '(a,24x,f8.2)') '   Mom       ', cor(10)/ncor
        ! pooled autocorrelations of within-commodity demeaned bases
        d = nan
        do c = 1, nc
            do k = 1, 3
                okm = .false.
                mbar = 0
                n = 0
                do m = ms, me
                    y(1) = pick(k, c, m)
                    if (ieee_is_nan(y(1))) cycle
                    okm(m) = .true.
                    mbar = mbar + y(1)
                    n = n + 1
                end do
                if (n < 24) cycle
                mbar = mbar/n
                do m = ms, me
                    if (okm(m)) d(k, c, m) = pick(k, c, m) - mbar
                end do
            end do
        end do
        num = 0
        den = 0
        nn = 0
        do k = 1, 3
            do c = 1, nc
                do m = ms, me
                    if (ieee_is_nan(d(k, c, m))) cycle
                    den(k) = den(k) + d(k, c, m)**2
                    do l = 1, 6
                        if (m - l < ms) cycle
                        if (ieee_is_nan(d(k, c, m - l))) cycle
                        num(k, l) = num(k, l) + d(k, c, m)*d(k, c, m - l)
                    end do
                end do
            end do
            ac(k, :) = num(k, :)/den(k)
        end do
        write(output_unit, '(/a)') '   pooled autocorrelations (within-commodity demeaned)'
        write(output_unit, '(a)') '               lag 1   lag 2   lag 3   lag 4   lag 5   lag 6'
        write(output_unit, '(a,6f8.2)') '   RelatB    ', ac(1, :)
        write(output_unit, '(a,6f8.2)') '   TradtB    ', ac(2, :)
        write(output_unit, '(a,6f8.2)') '   ResidB    ', ac(3, :)
    end subroutine table1

    real(dp) function pick(k, c, m) result(v)
        integer, intent(in) :: k, c, m

        select case (k)
        case (1)
            v = rb(c, m)
        case (2)
            v = tb(c, m)
        case default
            v = rd(c, m)
        end select
        if (.not. usable(c, m)) v = nan
    end function pick

    integer function first_month(c) result(k)
        integer, intent(in) :: c
        integer :: m

        k = 0
        do m = ms, me
            if (usable(c, m)) then
                k = m
                return
            end if
        end do
    end function first_month

    integer function last_month(c) result(k)
        integer, intent(in) :: c
        integer :: m

        k = 0
        do m = me, ms, -1
            if (usable(c, m)) then
                k = m
                return
            end if
        end do
    end function last_month

    real(dp) function ar1(x) result(a)
        real(dp), intent(in) :: x(:)
        real(dp) :: mb, s0, s1
        integer :: i, n

        n = 0
        mb = 0
        do i = 1, size(x)
            if (ieee_is_nan(x(i))) cycle
            n = n + 1
            mb = mb + x(i)
        end do
        mb = mb/max(n, 1)
        s0 = 0
        s1 = 0
        do i = 1, size(x)
            if (ieee_is_nan(x(i))) cycle
            s0 = s0 + (x(i) - mb)**2
            if (i > 1) then
                if (.not. ieee_is_nan(x(i - 1))) s1 = s1 + (x(i) - mb)*(x(i - 1) - mb)
            end if
        end do
        a = s1/s0
    end function ar1

    subroutine meansd(x, mb, sd)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: mb, sd

        mb = sum(x)/size(x)
        sd = sqrt(sum((x - mb)**2)/(size(x) - 1))
    end subroutine meansd

    subroutine corrmat(v, cm)
        real(dp), intent(in) :: v(:, :)
        real(dp), intent(out) :: cm(size(v, 1), size(v, 1))
        real(dp) :: w(size(v, 1), size(v, 2)), s(size(v, 1))
        integer :: k, n

        n = size(v, 2)
        do k = 1, size(v, 1)
            w(k, :) = v(k, :) - sum(v(k, :))/n
            s(k) = sqrt(sum(w(k, :)**2))
        end do
        if (any(s <= 0)) then
            cm = nan
            return
        end if
        cm = matmul(w, transpose(w))
        do k = 1, size(v, 1)
            cm(k, :) = cm(k, :)/(s(k)*s)
        end do
    end subroutine corrmat

    ! ---------------------------------------------------------------- Table 3

    subroutine table3()
        integer, parameter :: nspec = 8
        ! regressors: 1 RelatB, 2 ResidB, 3 TradtB, 4 Mom, 5 BasisMom
        logical, parameter :: use(5, nspec) = reshape([ &
            .true., .false., .false., .false., .false., &
            .false., .true., .false., .false., .false., &
            .false., .false., .true., .false., .false., &
            .true., .false., .false., .true., .true., &
            .false., .true., .false., .true., .true., &
            .false., .false., .true., .true., .true., &
            .true., .true., .false., .true., .true., &
            .true., .false., .true., .true., .true.], [5, nspec])
        character(len=8), parameter :: vname(5) = ['RelatB  ', 'ResidB  ', 'TradtB  ', 'Mom     ', 'BasisMom']
        integer :: h, s, m, c, n, k, j, nmon(nspec)
        real(dp), allocatable :: coef(:, :, :)
        real(dp) :: xm(nc, 6), yv(nc), b(6), r2a, ar2(nspec), est(5, nspec), tst(5, nspec), mb, tt
        real(dp) :: allv(5)
        logical :: ok

        allocate(coef(nm, 5, nspec))
        do h = 1, 2
            if (h == 1) then
                write(output_unit, '(/a)') '2. Fama-MacBeth regressions: next-month return (Newey-West t, 12 lags)'
            else
                write(output_unit, '(/a)') '   next-quarter return (overlapping; Newey-West t, 12 lags)'
            end if
            coef = nan
            ar2 = 0
            nmon = 0
            do s = 1, nspec
                k = 1 + count(use(:, s))
                do m = ms, me
                    n = 0
                    do c = 1, nc
                        if (.not. usable(c, m)) cycle
                        if (h == 1) then
                            yv(n + 1) = r1(c, m)
                        else
                            yv(n + 1) = rq(c, m)
                        end if
                        if (ieee_is_nan(yv(n + 1))) cycle
                        allv = [rb(c, m), rd(c, m), tb(c, m), mom(c, m), bmom(c, m)]
                        if (any(ieee_is_nan(pack(allv, use(:, s))))) cycle
                        n = n + 1
                        xm(n, 1) = 1
                        xm(n, 2:k) = pack(allv, use(:, s))
                    end do
                    if (n < max(minn, k + 2)) cycle
                    call ols(xm(1:n, 1:k), yv(1:n), b(1:k), r2a, ok)
                    if (.not. ok) cycle
                    nmon(s) = nmon(s) + 1
                    ar2(s) = ar2(s) + r2a
                    j = 1
                    do c = 1, 5
                        if (.not. use(c, s)) cycle
                        j = j + 1
                        coef(m, c, s) = b(j)
                    end do
                end do
                do c = 1, 5
                    est(c, s) = nan
                    tst(c, s) = nan
                    if (.not. use(c, s)) cycle
                    call nw_mean(coef(ms:me, c, s), mb, tt)
                    est(c, s) = mb
                    tst(c, s) = tt
                end do
                ar2(s) = ar2(s)/max(nmon(s), 1)
            end do
            write(output_unit, '(a,8(5x,i3,4x))') '              ', (s, s = 1, nspec)
            do c = 1, 5
                write(output_unit, '(3x,a8,3x)', advance='no') vname(c)
                do s = 1, nspec
                    if (ieee_is_nan(est(c, s))) then
                        write(output_unit, '(a12)', advance='no') ''
                    else
                        write(output_unit, '(f12.4)', advance='no') est(c, s)
                    end if
                end do
                write(output_unit, '(a)') ''
                write(output_unit, '(14x)', advance='no')
                do s = 1, nspec
                    if (ieee_is_nan(tst(c, s))) then
                        write(output_unit, '(a12)', advance='no') ''
                    else
                        write(output_unit, '(3x,a,f7.2,a)', advance='no') '(', tst(c, s), ')'
                    end if
                end do
                write(output_unit, '(a)') ''
            end do
            write(output_unit, '(3x,a,3x,8(f11.1,a))') 'adj R2 %', (100*ar2(s), ' ', s = 1, nspec)
            write(output_unit, '(3x,a,3x,8(i11,1x))') 'months  ', nmon
        end do
    end subroutine table3

    ! OLS with adjusted R2
    subroutine ols(x, y, b, r2a, ok)
        real(dp), intent(in) :: x(:, :), y(:)
        real(dp), intent(out) :: b(size(x, 2)), r2a
        logical, intent(out) :: ok
        real(dp) :: xx(size(x, 2), size(x, 2)), xi(size(x, 2), size(x, 2)), e(size(y)), sst
        integer :: n, k

        n = size(y)
        k = size(x, 2)
        xx = matmul(transpose(x), x)
        call inv(xx, xi, ok)
        if (.not. ok) return
        b = matmul(xi, matmul(transpose(x), y))
        e = y - matmul(x, b)
        sst = sum((y - sum(y)/n)**2)
        if (sst <= 0) then
            ok = .false.
            return
        end if
        r2a = 1 - (sum(e**2)/(n - k))/(sst/(n - 1))
    end subroutine ols

    ! mean of a series with NaN gaps and its Newey-West t (12 lags, gaps dropped)
    subroutine nw_mean(x, mb, t)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: mb, t
        real(dp) :: y(size(x)), s, g
        integer :: n, i, l

        n = 0
        do i = 1, size(x)
            if (ieee_is_nan(x(i))) cycle
            n = n + 1
            y(n) = x(i)
        end do
        if (n < 24) then
            mb = nan
            t = nan
            return
        end if
        mb = sum(y(1:n))/n
        y(1:n) = y(1:n) - mb
        s = sum(y(1:n)**2)/n
        do l = 1, min(nlag, n - 1)
            g = sum(y(l + 1:n)*y(1:n - l))/n
            s = s + 2*(1 - l/(nlag + 1.0_dp))*g
        end do
        t = mb/sqrt(max(s, 1.0e-300_dp)/n)
    end subroutine nw_mean

    ! ------------------------------------------------------------ Tables 4, 5

    subroutine table45()
        ! sort variables: 1 RelatB, 2 TradtB, 3 ResidB, 4 Mom, 5 BasisMom
        character(len=8), parameter :: sname(5) = ['RelatB  ', 'TradtB  ', 'ResidB  ', 'Mom     ', 'BasisMom']
        real(dp) :: pm(nm, 3, 5), pq(nm, 3, 5), mkt(nm), mb(4), tt(4), sp(nm), ahm(6), aht(6)
        integer :: s, m, k, h

        pm = nan
        pq = nan
        mkt = nan
        do s = 1, 5
            do m = ms, me
                call terciles(s, m, pm(m, :, s), pq(m, :, s))
            end do
        end do
        do m = ms, me
            call market(m, mkt(m))
        end do
        write(output_unit, '(/a)') '3. Equal-weighted tercile portfolios, % (Newey-West t, 12 lags)'
        write(output_unit, '(a)') '   sorted by              P1        P2        P3     P3-P1       t   months'
        do s = 1, 3
            do h = 1, 2
                do k = 1, 3
                    if (h == 1) then
                        call nw_mean(pm(ms:me, k, s), mb(k), tt(k))
                    else
                        call nw_mean(pq(ms:me, k, s), mb(k), tt(k))
                    end if
                end do
                if (h == 1) then
                    call nw_mean(pm(ms:me, 3, s) - pm(ms:me, 1, s), mb(4), tt(4))
                    write(output_unit, '(3x,a8,a,4f10.2,f8.2,i9)') sname(s), ' month  ', 100*mb, tt(4), &
                        count(.not. ieee_is_nan(pm(ms:me, 1, s)))
                else
                    call nw_mean(pq(ms:me, 3, s) - pq(ms:me, 1, s), mb(4), tt(4))
                    write(output_unit, '(3x,a8,a,4f10.2,f8.2,i9)') '        ', ' quarter', 100*mb, tt(4), &
                        count(.not. ieee_is_nan(pq(ms:me, 1, s)))
                end if
            end do
        end do
        ! P3-P1 by month ahead: formation at t, return of month t+k
        write(output_unit, '(/a)') '   P3-P1 by month ahead (return of month t+k, % ; Newey-West t)'
        write(output_unit, '(a)') '   sorted by        k=1       k=2       k=3       k=4       k=5       k=6'
        do s = 1, 3
            do k = 1, 6
                call ahead(s, k, sp)
                call nw_mean(sp(ms:me), mb(1), tt(1))
                ahm(k) = 100*mb(1)
                aht(k) = tt(1)
            end do
            write(output_unit, '(3x,a8,1x,6f10.2)') sname(s), ahm
            write(output_unit, '(12x,6(4x,a,f5.2,a))') ('(', aht(k), ')', k = 1, 6)
        end do
        call table5(pm, mkt)
    end subroutine table45

    ! P3-P1 tercile spread of the return of month t+k on sort variable s at t
    subroutine ahead(s, k, sp)
        integer, intent(in) :: s, k
        real(dp), intent(out) :: sp(nm)
        real(dp) :: v(nc), rr(nc), p1, p3
        integer :: idx(nc), m, c, n, i, j, t, nlo

        sp = nan
        do m = ms, me
            if (m + k > nm) cycle
            n = 0
            do c = 1, nc
                if (.not. usable(c, m)) cycle
                if (ieee_is_nan(ret(c, m + k))) cycle
                select case (s)
                case (1)
                    v(n + 1) = rb(c, m)
                case (2)
                    v(n + 1) = tb(c, m)
                case default
                    v(n + 1) = rd(c, m)
                end select
                if (ieee_is_nan(v(n + 1))) cycle
                n = n + 1
                rr(n) = ret(c, m + k)
            end do
            if (n < minn) cycle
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
            nlo = nint(n/3.0_dp)
            p1 = sum(rr(idx(1:nlo)))/nlo
            p3 = sum(rr(idx(n - nlo + 1:n)))/nlo
            sp(m) = p3 - p1
        end do
    end subroutine ahead

    subroutine terciles(s, m, pmo, pqu)
        integer, intent(in) :: s, m
        real(dp), intent(out) :: pmo(3), pqu(3)
        real(dp) :: v(nc), rm(nc), rqq(nc)
        integer :: idx(nc), n, c, k, g, nlo, i, j, t, cnt(3), cntq(3)

        pmo = nan
        pqu = nan
        n = 0
        do c = 1, nc
            if (ieee_is_nan(r1(c, m))) cycle
            select case (s)
            case (1)
                v(n + 1) = rb(c, m)
            case (2)
                v(n + 1) = tb(c, m)
            case (3)
                v(n + 1) = rd(c, m)
            case (4)
                v(n + 1) = mom(c, m)
            case default
                v(n + 1) = bmom(c, m)
            end select
            if (s <= 3 .and. .not. usable(c, m)) cycle
            if (ieee_is_nan(v(n + 1))) cycle
            n = n + 1
            rm(n) = r1(c, m)
            rqq(n) = rq(c, m)
        end do
        if (n < minn) return
        do i = 1, n
            idx(i) = i
        end do
        do i = 2, n                                   ! insertion sort by v
            t = idx(i)
            j = i - 1
            do while (j >= 1)
                if (v(idx(j)) <= v(t)) exit
                idx(j + 1) = idx(j)
                j = j - 1
            end do
            idx(j + 1) = t
        end do
        nlo = nint(n/3.0_dp)
        pmo = 0
        pqu = 0
        cnt = 0
        cntq = 0
        do k = 1, n
            if (k <= nlo) then
                g = 1
            else if (k > n - nlo) then
                g = 3
            else
                g = 2
            end if
            pmo(g) = pmo(g) + rm(idx(k))
            cnt(g) = cnt(g) + 1
            if (.not. ieee_is_nan(rqq(idx(k)))) then
                pqu(g) = pqu(g) + rqq(idx(k))
                cntq(g) = cntq(g) + 1
            end if
        end do
        do g = 1, 3
            pmo(g) = pmo(g)/max(cnt(g), 1)
            if (cntq(g) > 0) then
                pqu(g) = pqu(g)/cntq(g)
            else
                pqu(g) = nan
            end if
        end do
    end subroutine terciles

    subroutine market(m, r)
        integer, intent(in) :: m
        real(dp), intent(out) :: r
        integer :: c, n

        r = 0
        n = 0
        do c = 1, nc
            if (ieee_is_nan(r1(c, m))) cycle
            r = r + r1(c, m)
            n = n + 1
        end do
        if (n < minn) then
            r = nan
        else
            r = r/n
        end if
    end subroutine market

    subroutine table5(pm, mkt)
        real(dp), intent(in) :: pm(nm, 3, 5), mkt(nm)
        integer, parameter :: nspec = 7
        ! dependent: 1 RelatB, 2 TradtB, 3 ResidB long-short; regressors: RelatB LS, ResidB LS, TradtB LS,
        ! MKT, MOM, BMOM
        integer, parameter :: dep(nspec) = [1, 1, 1, 2, 2, 3, 3]
        logical, parameter :: use(6, nspec) = reshape([ &
            .false., .false., .false., .true., .true., .true., &
            .false., .true., .false., .true., .true., .true., &
            .false., .false., .true., .true., .true., .true., &
            .false., .false., .false., .true., .true., .true., &
            .true., .false., .false., .true., .true., .true., &
            .false., .false., .false., .true., .true., .true., &
            .true., .false., .false., .true., .true., .true.], [6, nspec])
        character(len=10), parameter :: rname(6) = ['RelatB LS ', 'ResidB LS ', 'TradtB LS ', 'market    ', &
            'momentum  ', 'basis mom ']
        real(dp) :: ls(nm, 5), f(nm, 6), y(nm), x(nm, 7), b(7), tb7(7), r2a, est(7, nspec), tst(7, nspec), &
            ar2(nspec), allv(6)
        integer :: s, m, n, k, j, i, nobs(nspec)
        logical :: ok

        do i = 1, 5
            ls(:, i) = pm(:, 3, i) - pm(:, 1, i)
        end do
        f(:, 1) = ls(:, 1)
        f(:, 2) = ls(:, 3)
        f(:, 3) = ls(:, 2)
        f(:, 4) = mkt
        f(:, 5) = ls(:, 4)
        f(:, 6) = ls(:, 5)
        est = nan
        tst = nan
        ar2 = nan
        do s = 1, nspec
            k = 1 + count(use(:, s))
            n = 0
            do m = ms, me
                select case (dep(s))
                case (1)
                    y(n + 1) = ls(m, 1)
                case (2)
                    y(n + 1) = ls(m, 2)
                case default
                    y(n + 1) = ls(m, 3)
                end select
                allv = f(m, :)
                if (ieee_is_nan(y(n + 1)) .or. any(ieee_is_nan(pack(allv, use(:, s))))) cycle
                n = n + 1
                x(n, 1) = 1
                x(n, 2:k) = pack(allv, use(:, s))
            end do
            nobs(s) = n
            if (n < 36) cycle
            call ols_nw(x(1:n, 1:k), y(1:n), b(1:k), tb7(1:k), r2a, ok)
            if (.not. ok) cycle
            ar2(s) = r2a
            est(1, s) = 100*b(1)
            tst(1, s) = tb7(1)
            j = 1
            do i = 1, 6
                if (.not. use(i, s)) cycle
                j = j + 1
                est(i + 1, s) = b(j)
                tst(i + 1, s) = tb7(j)
            end do
        end do
        write(output_unit, '(/a)') '4. Alphas of the P3-P1 portfolios (% per month; Newey-West t, 12 lags)'
        write(output_unit, '(a)') '   dependent           RelatB LS   RelatB LS   RelatB LS   TradtB LS   TradtB LS' &
            //'   ResidB LS   ResidB LS'
        do i = 1, 7
            if (i == 1) then
                write(output_unit, '(3x,a16)', advance='no') 'alpha %'
            else
                write(output_unit, '(3x,a16)', advance='no') rname(i - 1)
            end if
            do s = 1, nspec
                if (ieee_is_nan(est(i, s))) then
                    write(output_unit, '(a12)', advance='no') ''
                else
                    write(output_unit, '(f12.3)', advance='no') est(i, s)
                end if
            end do
            write(output_unit, '(a)') ''
            write(output_unit, '(19x)', advance='no')
            do s = 1, nspec
                if (ieee_is_nan(tst(i, s))) then
                    write(output_unit, '(a12)', advance='no') ''
                else
                    write(output_unit, '(3x,a,f7.2,a)', advance='no') '(', tst(i, s), ')'
                end if
            end do
            write(output_unit, '(a)') ''
        end do
        write(output_unit, '(3x,a16,7f12.1)') 'adj R2 %', 100*ar2
        write(output_unit, '(3x,a16,7i12)') 'months', nobs
    end subroutine table5

    ! OLS with Newey-West (12 lags) t statistics and adjusted R2
    subroutine ols_nw(x, y, b, t, r2a, ok)
        real(dp), intent(in) :: x(:, :), y(:)
        real(dp), intent(out) :: b(size(x, 2)), t(size(x, 2)), r2a
        logical, intent(out) :: ok
        real(dp) :: xi(size(x, 2), size(x, 2)), e(size(y)), g(size(x, 2), size(y)), s(size(x, 2), size(x, 2)), &
            v(size(x, 2), size(x, 2)), w
        integer :: n, k, l, i

        n = size(y)
        k = size(x, 2)
        call inv(matmul(transpose(x), x), xi, ok)
        if (.not. ok) return
        b = matmul(xi, matmul(transpose(x), y))
        e = y - matmul(x, b)
        r2a = 1 - (sum(e**2)/(n - k))/(sum((y - sum(y)/n)**2)/(n - 1))
        do i = 1, n
            g(:, i) = x(i, :)*e(i)
        end do
        s = matmul(g, transpose(g))
        do l = 1, min(nlag, n - 1)
            w = 1 - l/(nlag + 1.0_dp)
            v = matmul(g(:, l + 1:n), transpose(g(:, 1:n - l)))
            s = s + w*(v + transpose(v))
        end do
        v = matmul(xi, matmul(s, xi))
        do i = 1, k
            t(i) = b(i)/sqrt(max(v(i, i), 1.0e-300_dp))
        end do
    end subroutine ols_nw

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
            if (abs(w(p, c)) < 1.0e-12_dp*sc) return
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

end program commodity_relbasis

! spx_spy: price American SPY options from the European SPX surface and
! compare with SPY quotes from the same snapshot.
!
!   spx_spy DIR [--csv out.csv] [--nx 200] [--nt 200] [--expense 0.000945]
!
! DIR is a tools/yahoo_daily_snapshot.py folder (info.txt, levels.csv,
! spx.csv, spy.csv). Time is calendar days / 365 from the session date.
!
! 1. SPX. For every expiry (PM-settled SPXW, or the AM-settled SPX monthly
!    where no SPXW is listed) a weighted regression of call-minus-put mids on
!    the strike, over pairs within a band that widens with maturity, gives
!    the forward F_x and discount D. Free fits of 30 days or more near their
!    median define a linear rate curve r(t), and every forward is refitted
!    with that discount. Black volatilities of the out-of-the-money mid, bid
!    and ask are interpolated linearly in total variance against log(K/F_x).
! 2. SPY forward projected from SPX. SPY is q SPX shares plus cash A_t from
!    index dividends accrued since the last ex-date, less the 0.0945 percent
!    expense, paid out on the quarterly ex-dates (the SPX monthly expiries of
!    March, June, September and December). The SPX forwards give the index
!    dividends (present value S_x - D F_x, nominal amounts by dividing by D
!    at the payment time); q is pinned by SPY put-call parity on the first,
!    one-day expiry. Then F_y(T) = q F_x(T) + A_T, and the dividend paid at
!    ex-date t_i is A_{t_i}.
! 3. SPY forward from SPY calls. Calls are European when no ex-date precedes
!    expiry, so the SPY forward is also fitted to the SPY calls within 10
!    percent of the money, priced with the SPX volatility at the same forward
!    moneyness (plus the model premium after an ex-date). It is compared with
!    the projection and with put-call parity after removing the model premia.
! 4. SPY options. K is mapped to the SPX strike K F_x/F_y. The European value
!    is Black on F_y with the SPX volatility; the early-exercise premium is
!    the finite-difference American minus European value with the cash
!    dividends (spot-jump model, dividends the evening before the ex-date,
!    spot chosen so the model forward is F_y). Model = European + premium,
!    with a band from the SPX bid and ask volatilities. Reported per expiry:
!    the share of SPY quotes containing the model, the median model minus
!    SPY mid, the European-equivalent SPY volatility minus the SPX volatility,
!    and the model early-exercise premium against the market's (SPY put mid
!    minus the European value from SPX).
program spx_spy
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, black_price, bsm_implied_vol, iv_result
    use qf_fd, only: finite_difference_price, fd_result, cash_dividends, make_cash_dividends
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit
    implicit none

    type :: chain_t
        character(len=10) :: date = ''
        integer :: day = 0
        real(dp) :: t = 0, f = 0, d = 0
        logical :: pm = .true., ok = .false.
        integer :: n = 0
        real(dp), allocatable :: k(:), cb(:), ca(:), pb(:), pa(:), vm(:), vb(:), va(:)
    end type chain_t

    type :: raw_t
        integer :: day = 0, side = 0
        logical :: pm = .true.
        real(dp) :: k = 0, bid = 0, ask = 0
    end type raw_t

    real(dp), parameter :: ann = 365.0_dp
    character(len=512) :: dir, csvout, arg
    character(len=10) :: session
    integer :: nx, nt, narg, i, val_day, nxc, nyc, j, u
    real(dp) :: expense, sx_close, sy_close, nan
    type(chain_t), allocatable :: xc(:), yc(:)
    ! dividend model
    real(dp), allocatable :: node_t(:), node_d(:), node_pv(:), ex_t(:), ex_amt(:)
    real(dp) :: q, fy0, t_prev, nav

    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    dir = '.'
    csvout = ''
    nx = 200
    nt = 200
    expense = 0.000945_dp
    narg = command_argument_count()
    i = 1
    do while (i <= narg)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--csv')
            i = i + 1
            call get_command_argument(i, csvout)
        case ('--nx')
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) nx
        case ('--nt')
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) nt
        case ('--expense')
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) expense
        case default
            dir = arg
        end select
        i = i + 1
    end do

    call read_info(trim(dir)//'/info.txt', session)
    val_day = civil_day(session)
    call read_levels(trim(dir)//'/levels.csv', session, sx_close, sy_close)
    write(output_unit, '(5a,f10.2,a,f8.2)') 'spx_spy: ', trim(dir), ', session ', session, ', SPX close', sx_close, &
        ', SPY close', sy_close
    call load_chains(trim(dir)//'/spx.csv', .true., xc)
    call load_chains(trim(dir)//'/spy.csv', .false., yc)
    nxc = size(xc)
    nyc = size(yc)
    call spx_section()
    call dividend_section()
    if (len_trim(csvout) > 0) then
        open(newunit=u, file=trim(csvout), status='replace', action='write')
        write(u, '(a)') 'expiry,t,side,strike,bid,ask,spx_strike,vol_spx,vol_spx_bid,vol_spx_ask,european,premium,'// &
            'model,model_projected,model_low,model_high,vol_spy_eq'
    else
        u = -1
    end if
    call spy_section(u)
    if (u > 0) close(u)

contains

    ! ------------------------------------------------------------- utilities

    pure integer function civil_day(s) result(dn)
        character(len=*), intent(in) :: s
        integer :: y, m, d, era, yoe, doy, doe
        read(s(1:4), *) y
        read(s(6:7), *) m
        read(s(9:10), *) d
        if (m <= 2) y = y - 1
        era = y/400
        yoe = y - era*400
        doy = (153*(m + merge(-3, 9, m > 2)) + 2)/5 + d - 1
        doe = yoe*365 + yoe/4 - yoe/100 + doy
        dn = era*146097 + doe - 719468
    end function civil_day

    subroutine read_info(file, s)
        character(len=*), intent(in) :: file
        character(len=10), intent(out) :: s
        character(len=256) :: line
        integer :: uu, io
        s = ''
        open(newunit=uu, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'spx_spy: cannot open info.txt'
        do
            read(uu, '(a)', iostat=io) line
            if (io /= 0) exit
            if (line(1:8) == 'session ') s = line(9:18)
        end do
        close(uu)
        if (len_trim(s) < 10) error stop 'spx_spy: no session date in info.txt'
    end subroutine read_info

    subroutine read_levels(file, s, sx, sy)
        character(len=*), intent(in) :: file, s
        real(dp), intent(out) :: sx, sy
        character(len=512) :: line
        character(len=32) :: f(8)
        integer :: uu, io, nf
        sx = nan
        sy = nan
        open(newunit=uu, file=file, status='old', action='read', iostat=io)
        if (io /= 0) return
        do
            read(uu, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, f, nf)
            if (nf < 7) cycle
            if (f(1)(1:10) /= s) cycle
            if (trim(f(7)) == '^SPX') read(f(5), *) sx
            if (trim(f(7)) == 'SPY') read(f(5), *) sy
        end do
        close(uu)
    end subroutine read_levels

    subroutine split(line, f, nf)
        character(len=*), intent(in) :: line
        character(len=*), intent(out) :: f(:)
        integer, intent(out) :: nf
        integer :: i0, i1
        nf = 0
        i0 = 1
        f = ''
        do
            i1 = index(line(i0:), ',')
            nf = nf + 1
            if (nf > size(f)) then
                nf = size(f)
                return
            end if
            if (i1 == 0) then
                f(nf) = adjustl(line(i0:))
                return
            end if
            f(nf) = adjustl(line(i0:i0 + i1 - 2))
            i0 = i0 + i1
        end do
    end subroutine split

    ! read a Yahoo chain file into one chain per expiry; for SPX keep SPXW
    ! (PM) and, for dates without SPXW, the AM-settled SPX monthlies
    subroutine load_chains(file, is_spx, ch)
        character(len=*), intent(in) :: file
        logical, intent(in) :: is_spx
        type(chain_t), allocatable, intent(out) :: ch(:)
        character(len=512) :: line
        character(len=40) :: f(16)
        type(raw_t), allocatable :: r(:), tmp(:)
        integer :: uu, io, nf, nr, i, j, m, nd
        integer, allocatable :: days(:)
        logical, allocatable :: haspm(:)
        real(dp) :: k, b, a
        logical :: pm

        allocate(r(20000))
        nr = 0
        open(newunit=uu, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'spx_spy: cannot open a chain file'
        read(uu, '(a)', iostat=io) line
        do
            read(uu, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, f, nf)
            if (nf < 16) cycle
            if (is_spx) then
                if (f(1)(1:4) == 'SPXW') then
                    pm = .true.
                else if (f(1)(1:4) == 'SPX2') then
                    pm = .false.
                else
                    cycle
                end if
            else
                if (f(1)(1:3) /= 'SPY') cycle
                pm = .true.
            end if
            read(f(3), *, iostat=io) k
            if (io /= 0) cycle
            read(f(5), *, iostat=io) b
            if (io /= 0) cycle
            read(f(6), *, iostat=io) a
            if (io /= 0) cycle
            if (.not. (b > 0 .and. a > b)) cycle
            if (civil_day(f(16)) <= val_day) cycle
            nr = nr + 1
            if (nr > size(r)) then
                allocate(tmp(2*size(r)))
                tmp(:size(r)) = r
                call move_alloc(tmp, r)
            end if
            r(nr)%day = civil_day(f(16))
            r(nr)%pm = pm
            r(nr)%k = k
            r(nr)%bid = b
            r(nr)%ask = a
            r(nr)%side = merge(qf_call, qf_put, f(15)(1:1) == 'c')
        end do
        close(uu)
        ! expiry days
        allocate(days(0), haspm(0))
        do i = 1, nr
            if (.not. any(days == r(i)%day)) then
                days = [days, r(i)%day]
                haspm = [haspm, .false.]
            end if
        end do
        do i = 1, nr
            if (r(i)%pm) then
                where (days == r(i)%day) haspm = .true.
            end if
        end do
        call sort_int(days, haspm)
        nd = size(days)
        allocate(ch(nd))
        do j = 1, nd
            ch(j)%day = days(j)
            ch(j)%pm = haspm(j)
            ch(j)%t = (days(j) - val_day)/ann
            ch(j)%date = date_of(days(j))
            ! strikes
            block
                real(dp), allocatable :: ks(:)
                allocate(ks(0))
                do i = 1, nr
                    if (r(i)%day /= days(j) .or. (r(i)%pm .neqv. haspm(j))) cycle
                    if (.not. any(ks == r(i)%k)) ks = [ks, r(i)%k]
                end do
                call sort_real(ks)
                m = size(ks)
                ch(j)%n = m
                allocate(ch(j)%k(m), ch(j)%cb(m), ch(j)%ca(m), ch(j)%pb(m), ch(j)%pa(m), ch(j)%vm(m), ch(j)%vb(m), &
                    ch(j)%va(m))
                ch(j)%k = ks
                ch(j)%cb = nan
                ch(j)%ca = nan
                ch(j)%pb = nan
                ch(j)%pa = nan
                ch(j)%vm = nan
                ch(j)%vb = nan
                ch(j)%va = nan
                do i = 1, nr
                    if (r(i)%day /= days(j) .or. (r(i)%pm .neqv. haspm(j))) cycle
                    m = findloc(ks, r(i)%k, 1)
                    if (r(i)%side == qf_call) then
                        ch(j)%cb(m) = r(i)%bid
                        ch(j)%ca(m) = r(i)%ask
                    else
                        ch(j)%pb(m) = r(i)%bid
                        ch(j)%pa(m) = r(i)%ask
                    end if
                end do
            end block
        end do
    end subroutine load_chains

    function date_of(dn) result(s)
        integer, intent(in) :: dn
        character(len=10) :: s
        integer :: z, era, doe, yoe, y, doy, mp, d, m
        z = dn + 719468
        era = z/146097
        doe = z - era*146097
        yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
        y = yoe + era*400
        doy = doe - (365*yoe + yoe/4 - yoe/100)
        mp = (5*doy + 2)/153
        d = doy - (153*mp + 2)/5 + 1
        m = mp + merge(3, -9, mp < 10)
        if (m <= 2) y = y + 1
        write(s, '(i4.4,a,i2.2,a,i2.2)') y, '-', m, '-', d
    end function date_of

    subroutine sort_int(a, b)
        integer, intent(inout) :: a(:)
        logical, intent(inout) :: b(:)
        integer :: i, j, t
        logical :: tb
        do i = 2, size(a)
            t = a(i)
            tb = b(i)
            j = i - 1
            do while (j >= 1)
                if (a(j) <= t) exit
                a(j + 1) = a(j)
                b(j + 1) = b(j)
                j = j - 1
            end do
            a(j + 1) = t
            b(j + 1) = tb
        end do
    end subroutine sort_int

    subroutine sort_real(a)
        real(dp), intent(inout) :: a(:)
        integer :: i, j
        real(dp) :: t
        do i = 2, size(a)
            t = a(i)
            j = i - 1
            do while (j >= 1)
                if (a(j) <= t) exit
                a(j + 1) = a(j)
                j = j - 1
            end do
            a(j + 1) = t
        end do
    end subroutine sort_real

    pure logical function good(b, a)
        real(dp), intent(in) :: b, a
        good = b > 0 .and. a > b
    end function good

    real(dp) function black_vol(side, f, k, d, t, price) result(v)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, d, t, price
        type(iv_result) :: iv
        v = nan
        if (.not. (price > 0)) return
        iv = bsm_implied_vol(side, d*f, k, t, -log(d)/t, 0.0_dp, price)
        if (iv%status == qf_ok) v = iv%vol
    end function black_vol

    pure real(dp) function median(x) result(m)
        real(dp), intent(in) :: x(:)
        real(dp) :: s(size(x)), t
        integer :: i, j, n
        n = size(x)
        m = ieee_value(0.0_dp, ieee_quiet_nan)
        if (n == 0) return
        s = x
        do i = 2, n
            t = s(i)
            j = i - 1
            do while (j >= 1)
                if (s(j) <= t) exit
                s(j + 1) = s(j)
                j = j - 1
            end do
            s(j + 1) = t
        end do
        if (mod(n, 2) == 1) then
            m = s((n + 1)/2)
        else
            m = 0.5_dp*(s(n/2) + s(n/2 + 1))
        end if
    end function median

    ! ------------------------------------------------------------ forwards

    ! weighted regression of C - P = D F - D K over the 20 valid pairs nearest
    ! the money; with dfix > 0 only F is estimated
    subroutine fit_forward(c, dfix)
        type(chain_t), intent(inout) :: c
        real(dp), intent(in) :: dfix
        real(dp), allocatable :: y(:), w(:), kk(:), dist(:)
        integer, allocatable :: idx(:)
        integer :: i, m, j
        real(dp) :: f0, s0, s1, s2, t0, t1, det, a, b

        c%ok = .false.
        allocate(idx(0))
        do i = 1, c%n
            if (good(c%cb(i), c%ca(i)) .and. good(c%pb(i), c%pa(i))) idx = [idx, i]
        end do
        m = size(idx)
        if (m < 4) return
        allocate(y(m), w(m), kk(m), dist(m))
        do j = 1, m
            i = idx(j)
            kk(j) = c%k(i)
            y(j) = 0.5_dp*(c%cb(i) + c%ca(i)) - 0.5_dp*(c%pb(i) + c%pa(i))
            w(j) = 1/((c%ca(i) - c%cb(i)) + (c%pa(i) - c%pb(i)))**2
        end do
        j = minloc(abs(y), 1)
        f0 = kk(j) + y(j)
        ! pairs within a band that widens with maturity (the discount is the
        ! slope, so a wide strike range identifies it; wide in-the-money
        ! spreads get small weights); at least the 6 nearest
        dist = abs(log(kk/f0))
        where (dist > max(0.03_dp, 0.15_dp*sqrt(c%t))) w = 0
        if (count(w > 0) < 6) then
            do j = 1, m
                i = idx(j)
                w(j) = 1/((c%ca(i) - c%cb(i)) + (c%pa(i) - c%pb(i)))**2
            end do
            do j = 1, m - 6
                i = maxloc(dist, 1)
                w(i) = 0
                dist(i) = -1
            end do
        end if
        if (dfix > 0) then
            c%d = dfix
            c%f = sum(w*(kk + y/dfix))/sum(w)
        else
            s0 = sum(w)
            s1 = sum(w*kk)
            s2 = sum(w*kk*kk)
            t0 = sum(w*y)
            t1 = sum(w*y*kk)
            ! y = a - b K
            det = s0*s2 - s1*s1
            if (det <= 0) return
            a = (t0*s2 - t1*s1)/det
            b = -(s0*t1 - s1*t0)/det
            if (b <= 0.5_dp .or. b > 1.0_dp) return
            c%d = b
            c%f = a/b
        end if
        c%ok = .true.
    end subroutine fit_forward

    subroutine fit_vols(c)
        type(chain_t), intent(inout) :: c
        integer :: i
        do i = 1, c%n
            if (c%k(i) >= c%f) then
                if (.not. good(c%cb(i), c%ca(i))) cycle
                c%vm(i) = black_vol(qf_call, c%f, c%k(i), c%d, c%t, 0.5_dp*(c%cb(i) + c%ca(i)))
                c%vb(i) = black_vol(qf_call, c%f, c%k(i), c%d, c%t, c%cb(i))
                c%va(i) = black_vol(qf_call, c%f, c%k(i), c%d, c%t, c%ca(i))
            else
                if (.not. good(c%pb(i), c%pa(i))) cycle
                c%vm(i) = black_vol(qf_put, c%f, c%k(i), c%d, c%t, 0.5_dp*(c%pb(i) + c%pa(i)))
                c%vb(i) = black_vol(qf_put, c%f, c%k(i), c%d, c%t, c%pb(i))
                c%va(i) = black_vol(qf_put, c%f, c%k(i), c%d, c%t, c%pa(i))
            end if
        end do
    end subroutine fit_vols

    ! volatility at strike kx, linear in total variance against log(K/F);
    ! which = 0 mid, 1 bid, 2 ask
    pure real(dp) function interp(x, y, t) result(v)
        real(dp), intent(in) :: x(:), y(:), t
        integer :: i
        do i = 2, size(x) - 1
            if (x(i) >= t) exit
        end do
        i = min(i, size(x))
        v = y(i - 1) + (y(i) - y(i - 1))*(t - x(i - 1))/(x(i) - x(i - 1))
    end function interp

    real(dp) function vol_at(c, kx, which) result(v)
        type(chain_t), intent(in) :: c
        real(dp), intent(in) :: kx
        integer, intent(in) :: which
        real(dp) :: vv(c%n), x, x0, x1, w0, w1
        integer :: i, lo, hi
        v = nan
        select case (which)
        case (0)
            vv = c%vm
        case (1)
            vv = c%vb
        case default
            vv = c%va
        end select
        lo = 0
        hi = 0
        do i = 1, c%n
            if (ieee_is_nan(vv(i))) cycle
            if (c%k(i) <= kx) lo = i
            if (c%k(i) >= kx .and. hi == 0) hi = i
        end do
        if (lo == 0 .or. hi == 0) return
        if (lo == hi) then
            v = vv(lo)
            return
        end if
        ! reject gaps wider than 3 percent of the forward
        if (c%k(hi) - c%k(lo) > 0.03_dp*c%f) return
        x = log(kx/c%f)
        x0 = log(c%k(lo)/c%f)
        x1 = log(c%k(hi)/c%f)
        w0 = vv(lo)**2
        w1 = vv(hi)**2
        v = sqrt(w0 + (w1 - w0)*(x - x0)/(x1 - x0))
    end function vol_at

    subroutine spx_section()
        integer :: j, na
        real(dp) :: rmed, r, pv
        real(dp), allocatable :: ta(:), ra(:), rr(:)
        logical, allocatable :: acc(:)
        write(output_unit, '(/,a)') '1. SPX forwards and discount factors (weighted put-call parity regression; smooth rate curve)'
        do j = 1, nxc
            call fit_forward(xc(j), -1.0_dp)
        end do
        ! rate curve: free fits of 60 days or more within 0.5 percent of their
        ! median are accepted; every other expiry is refitted with the discount
        ! interpolated linearly in the rate (flat beyond the ends)
        allocate(rr(0))
        do j = 1, nxc
            if (xc(j)%ok .and. xc(j)%t >= 30/ann) rr = [rr, -log(xc(j)%d)/xc(j)%t]
        end do
        if (size(rr) < 2) error stop 'spx_spy: too few SPX expiries of 30 days or more'
        rmed = median(rr)
        allocate(acc(nxc), ta(0), ra(0))
        acc = .false.
        do j = 1, nxc
            if (.not. (xc(j)%ok .and. xc(j)%t >= 30/ann)) cycle
            r = -log(xc(j)%d)/xc(j)%t
            if (abs(r - rmed) < 0.005_dp) then
                acc(j) = .true.
                ta = [ta, xc(j)%t]
                ra = [ra, r]
            end if
        end do
        na = size(ta)
        ! smooth curve r(t) = a + b t by least squares over the accepted fits,
        ! used for every expiry
        block
            real(dp) :: mt, mr, a, b
            mt = sum(ta)/na
            mr = sum(ra)/na
            b = sum((ta - mt)*(ra - mr))/max(sum((ta - mt)**2), tiny(1.0_dp))
            a = mr - b*mt
            do j = 1, nxc
                r = a + b*xc(j)%t
                call fit_forward(xc(j), exp(-r*xc(j)%t))
            end do
            write(output_unit, '(a,f7.3,a,i0,a,f7.3,a,f7.3,a,f6.3,a)') '   median rate of free fits of 30 days or more: ', &
                100*rmed, ' percent; ', na, ' within 0.5 of it give r(t) = ', 100*a, ' + ', 100*b, ' t percent (residual sd ', &
                100*sqrt(sum((ra - a - b*ta)**2)/max(na - 2, 1)), ')'
        end block
        do j = 1, nxc
            if (xc(j)%ok) call fit_vols(xc(j))
        end do
        ! nodes of the discount and dividend curves
        allocate(node_t(0), node_d(0), node_pv(0))
        node_t = [0.0_dp]
        node_d = [1.0_dp]
        node_pv = [0.0_dp]
        write(output_unit, '(a)') '   expiry      set    days   forward   discount  rate pct  div PV  div yld pct  ATM vol'
        do j = 1, nxc
            if (.not. xc(j)%ok) then
                write(output_unit, '(3x,a10,2x,a2,i8,a)') xc(j)%date, merge('PM', 'AM', xc(j)%pm), xc(j)%day - val_day, &
                    '   (forward fit failed)'
                cycle
            end if
            pv = xc(1)%d*xc(1)%f - xc(j)%d*xc(j)%f
            write(output_unit, '(3x,a10,2x,a2,i8,f10.2,f11.6,f10.3,f8.2,f13.3,f9.3)') xc(j)%date, merge('PM', 'AM', xc(j)%pm), &
                xc(j)%day - val_day, xc(j)%f, xc(j)%d, -100*log(xc(j)%d)/xc(j)%t, pv, &
                100*pv/(xc(1)%d*xc(1)%f)/xc(j)%t, 100*vol_at(xc(j), xc(j)%f, 0)
            ! curve nodes at least 20 days apart (and the last expiry): daily
            ! expiries are too close to separate dividends from quote noise
            if (xc(j)%t >= node_t(size(node_t)) + 20/ann .or. j == nxc) then
                node_t = [node_t, xc(j)%t]
                node_d = [node_d, xc(j)%d]
                node_pv = [node_pv, pv]
            end if
        end do
    end subroutine spx_section

    ! --------------------------------------------------- dividend model

    real(dp) function disc_at(t) result(d)
        real(dp), intent(in) :: t
        integer :: i
        if (t <= 0) then
            d = 1
            return
        end if
        do i = 2, size(node_t)
            if (node_t(i) >= t) exit
        end do
        i = min(i, size(node_t))
        ! log-linear
        d = exp(log(node_d(i - 1)) + (log(node_d(i)) - log(node_d(i - 1)))*(t - node_t(i - 1))/(node_t(i) - node_t(i - 1)))
    end function disc_at

    ! present-value density of index dividends (index points per year) at t
    real(dp) function pv_density(t) result(g)
        real(dp), intent(in) :: t
        integer :: i
        do i = 2, size(node_t) - 1
            if (node_t(i) >= t) exit
        end do
        i = min(i, size(node_t))
        g = (node_pv(i) - node_pv(i - 1))/(node_t(i) - node_t(i - 1))
    end function pv_density

    ! nominal index dividends paid in (a, b], daily steps; times before 0 use
    ! the first density
    real(dp) function div_nominal(a, b) result(s)
        real(dp), intent(in) :: a, b
        integer :: n, i
        real(dp) :: h, tm
        s = 0
        if (b <= a) return
        n = max(1, nint((b - a)*ann))
        h = (b - a)/n
        do i = 1, n
            tm = a + (i - 0.5_dp)*h
            s = s + pv_density(max(tm, 0.0_dp))/disc_at(tm)*h
        end do
    end function div_nominal

    ! SPX forward at t: (S* - PV(dividends to t))/D(t)
    real(dp) function fx_at(t) result(f)
        real(dp), intent(in) :: t
        integer :: i
        real(dp) :: pv
        do i = 2, size(node_t)
            if (node_t(i) >= t) exit
        end do
        i = min(i, size(node_t))
        pv = node_pv(i - 1) + (node_pv(i) - node_pv(i - 1))*(t - node_t(i - 1))/(node_t(i) - node_t(i - 1))
        f = (xc(1)%d*xc(1)%f - pv)/disc_at(t)
    end function fx_at

    ! last ex-date at or before t (t_prev if none)
    real(dp) function last_ex(t) result(te)
        real(dp), intent(in) :: t
        integer :: i
        te = t_prev
        do i = 1, size(ex_t)
            if (ex_t(i) <= t + 1.0e-9_dp) te = ex_t(i)
        end do
    end function last_ex

    real(dp) function accrued(t) result(a)
        real(dp), intent(in) :: t
        real(dp) :: te
        te = last_ex(t)
        a = q*div_nominal(te, t) - expense*nav*(t - te)
    end function accrued

    ! SPY forward on the first SPY expiry from put-call parity (10 nearest pairs)
    real(dp) function spy_parity(c, d) result(f)
        type(chain_t), intent(in) :: c
        real(dp), intent(in) :: d
        real(dp), allocatable :: est(:), dist(:), w(:)
        integer :: i, m, j
        allocate(est(0), dist(0), w(0))
        do i = 1, c%n
            if (.not. (good(c%cb(i), c%ca(i)) .and. good(c%pb(i), c%pa(i)))) cycle
            est = [est, c%k(i) + (0.5_dp*(c%cb(i) + c%ca(i)) - 0.5_dp*(c%pb(i) + c%pa(i)))/d]
            dist = [dist, abs(0.5_dp*(c%cb(i) + c%ca(i)) - 0.5_dp*(c%pb(i) + c%pa(i)))]
            w = [w, 1/((c%ca(i) - c%cb(i)) + (c%pa(i) - c%pb(i)))**2]
        end do
        m = size(est)
        do j = 1, max(0, m - 10)
            i = maxloc(dist, 1)
            w(i) = 0
            dist(i) = -1
        end do
        f = sum(w*est)/sum(w)
    end function spy_parity

    subroutine dividend_section()
        integer :: j, jx, i, y, m, prevday
        real(dp) :: t0, a0
        integer, allocatable :: exd(:)
        logical, allocatable :: fl(:)
        ! ex-dates: SPX AM monthlies in March, June, September, December
        allocate(exd(0))
        do j = 1, nxc
            if (xc(j)%pm) cycle
            read(xc(j)%date(6:7), *) m
            if (mod(m, 3) == 0) exd = [exd, xc(j)%day]
        end do
        ! the AM monthlies may be hidden where SPXW trades the same day: add the
        ! third Fridays of quarter months up to the last SPY expiry
        do y = 2000, 2100
            do m = 3, 12, 3
                i = third_friday(y, m)
                if (i <= val_day .or. i > yc(nyc)%day) cycle
                if (any(abs(exd - i) <= 1)) cycle
                exd = [exd, i]
            end do
        end do
        allocate(fl(size(exd)))
        fl = .false.
        call sort_int(exd, fl)
        ex_t = (exd - val_day)/ann
        ! the previous quarterly ex-date
        prevday = val_day
        do y = 2000, 2100
            do m = 3, 12, 3
                i = third_friday(y, m)
                if (i <= val_day) prevday = i
            end do
        end do
        t_prev = (prevday - val_day)/ann
        ! SPX chain matching the first SPY expiry
        jx = 0
        do j = 1, nxc
            if (xc(j)%day == yc(1)%day .and. xc(j)%ok) jx = j
        end do
        if (jx == 0) error stop 'spx_spy: no SPX expiry matches the first SPY expiry'
        fy0 = spy_parity(yc(1), xc(jx)%d)
        nav = fy0
        t0 = yc(1)%t
        q = (fy0 + expense*nav*(t0 - t_prev))/(xc(jx)%f + div_nominal(t_prev, t0))
        allocate(ex_amt(size(ex_t)))
        do i = 1, size(ex_t)
            if (i == 1) then
                ex_amt(i) = q*div_nominal(t_prev, ex_t(1)) - expense*nav*(ex_t(1) - t_prev)
            else
                ex_amt(i) = q*div_nominal(ex_t(i - 1), ex_t(i)) - expense*nav*(ex_t(i) - ex_t(i - 1))
            end if
        end do
        a0 = accrued(0.0_dp)
        write(output_unit, '(/,a)') '2. SPY forward and dividends implied by the SPX forwards'
        write(output_unit, '(a,a10,a,f10.4,a,f10.2)') '   first SPY expiry ', yc(1)%date, ': SPY parity forward ', fy0, &
            ', SPX forward ', xc(jx)%f
        write(output_unit, '(a,f12.8,a,f7.4,3a)') '   q = ', q, ' SPX per SPY share; accrued cash today ', a0, &
            ' (since ', date_of(prevday), ')'
        write(output_unit, '(a,f8.3,a,f8.3,a)') '   implied SPY spot ', q*xc(1)%d*xc(1)%f + a0, ' against the close ', sy_close, &
            ' (4 pm close; options quote to 4:15)'
        write(output_unit, '(a)') '   ex-date       dividend    SPX index dividends in the quarter'
        do i = 1, size(ex_t)
            write(output_unit, '(3x,a10,f12.4,f14.2)') date_of(exd(i)), ex_amt(i), (ex_amt(i) + expense*nav* &
                (ex_t(i) - merge(t_prev, ex_t(max(i - 1, 1)), i == 1)))/q
        end do
    end subroutine dividend_section

    integer function third_friday(y, m) result(dn)
        integer, intent(in) :: y, m
        character(len=10) :: s
        integer :: wd
        write(s, '(i4.4,a,i2.2,a)') y, '-', m, '-01'
        dn = civil_day(s)
        ! weekday with Monday = 0 (1970-01-01, day 0, was a Thursday)
        wd = modulo(dn + 3, 7)
        dn = dn + modulo(4 - wd, 7) + 14
    end function third_friday

    ! ------------------------------------------------------------------ SPY

    ! SPX chain matching SPY expiry j (0 if none)
    integer function match_x(j) result(jx)
        integer, intent(in) :: j
        integer :: i
        jx = 0
        do i = 1, nxc
            if (xc(i)%day == yc(j)%day .and. xc(i)%ok) jx = i
        end do
    end function match_x

    ! cash dividends before t (the evening before each ex-date) and the spot
    ! that makes the model forward equal fwd
    subroutine setup_expiry(t, d, fwd, amt, nd, divs, sy)
        real(dp), intent(in) :: t, d, fwd, amt(:)
        integer, intent(out) :: nd
        type(cash_dividends), intent(out) :: divs
        real(dp), intent(out) :: sy
        real(dp), allocatable :: tt(:), am(:)
        integer :: i, st
        allocate(tt(0), am(0))
        do i = 1, size(ex_t)
            if (ex_t(i) <= t + 1.0e-9_dp .and. ex_t(i) > 0.5_dp/ann) then
                tt = [tt, ex_t(i) - 0.5_dp/ann]
                am = [am, max(amt(i), 0.0_dp)]
            end if
        end do
        nd = size(tt)
        sy = d*fwd
        do i = 1, nd
            sy = sy + disc_at(tt(i))*am(i)
        end do
        if (nd > 0) call make_cash_dividends(tt, am, divs, st)
    end subroutine setup_expiry

    ! early-exercise premium: FD American minus FD European
    real(dp) function premium(side, sy, k, t, r, vm, nd, divs) result(p)
        integer, intent(in) :: side, nd
        real(dp), intent(in) :: sy, k, t, r, vm
        type(cash_dividends), intent(in) :: divs
        type(fd_result) :: fa, fe
        if (side == qf_call .and. nd == 0) then
            p = 0
            return
        end if
        if (nd > 0) then
            fa = finite_difference_price(side, sy, k, t, r, 0.0_dp, vm, nx, nt, american=.true., dividends=divs, &
                concentrated=.true.)
            fe = finite_difference_price(side, sy, k, t, r, 0.0_dp, vm, nx, nt, american=.false., dividends=divs, &
                concentrated=.true.)
        else
            fa = finite_difference_price(side, sy, k, t, r, 0.0_dp, vm, nx, nt, american=.true., concentrated=.true.)
            fe = finite_difference_price(side, sy, k, t, r, 0.0_dp, vm, nx, nt, american=.false., concentrated=.true.)
        end if
        p = max(0.0_dp, fa%price - fe%price)
        if (fa%status /= qf_ok .or. fe%status /= qf_ok) p = nan
    end function premium

    ! SPY forward from the call-put pairs within 2 percent of fguess, model
    ! premia removed, weighted by the inverse squared spread
    real(dp) function spy_forward(j, jx, fguess, amt, rate, raw) result(f)
        integer, intent(in) :: j, jx
        real(dp), intent(in) :: fguess, amt(:)
        real(dp), intent(in), optional :: rate
        real(dp), intent(out), optional :: raw
        real(dp) :: t, d, r, sy, k, vm, pc, pp, sw, swf, w, swr
        type(cash_dividends) :: divs
        integer :: i, nd
        t = yc(j)%t
        d = xc(jx)%d
        r = -log(d)/t
        if (present(rate)) then
            r = rate
            d = exp(-r*t)
        end if
        swr = 0
        call setup_expiry(t, d, fguess, amt, nd, divs, sy)
        sw = 0
        swf = 0
        do i = 1, yc(j)%n
            k = yc(j)%k(i)
            if (.not. (good(yc(j)%cb(i), yc(j)%ca(i)) .and. good(yc(j)%pb(i), yc(j)%pa(i)))) cycle
            if (abs(k/fguess - 1) > 0.02_dp) cycle
            vm = vol_at(xc(jx), k*xc(jx)%f/fguess, 0)
            if (ieee_is_nan(vm)) cycle
            pc = premium(qf_call, sy, k, t, r, vm, nd, divs)
            pp = premium(qf_put, sy, k, t, r, vm, nd, divs)
            if (ieee_is_nan(pc) .or. ieee_is_nan(pp)) cycle
            w = 1/((yc(j)%ca(i) - yc(j)%cb(i)) + (yc(j)%pa(i) - yc(j)%pb(i)))**2
            sw = sw + w
            swf = swf + w*(k + ((0.5_dp*(yc(j)%cb(i) + yc(j)%ca(i)) - pc) - (0.5_dp*(yc(j)%pb(i) + yc(j)%pa(i)) - pp))/d)
            swr = swr + w*(k + (0.5_dp*(yc(j)%cb(i) + yc(j)%ca(i)) - 0.5_dp*(yc(j)%pb(i) + yc(j)%pa(i)))/d)
        end do
        f = nan
        if (sw > 0) f = swf/sw
        if (present(raw)) then
            raw = nan
            if (sw > 0) raw = swr/sw
        end if
    end function spy_forward

    ! SPY forward from the calls alone: calls within 10 percent of the money
    ! (European when no ex-date precedes expiry, otherwise with the model
    ! premium) are matched to D Black(F, K, vol_SPX(K F_x/F)) by weighted least
    ! squares in F (golden section over fguess -/+ 4)
    real(dp) function call_forward(j, jx, fguess, amt) result(f)
        integer, intent(in) :: j, jx
        real(dp), intent(in) :: fguess, amt(:)
        real(dp), parameter :: gr = 0.6180339887498949_dp
        real(dp), allocatable :: prem(:)
        real(dp) :: t, d, r, sy, a, b, x1, x2, f1, f2
        type(cash_dividends) :: divs
        integer :: i, nd, it
        t = yc(j)%t
        d = xc(jx)%d
        r = -log(d)/t
        call setup_expiry(t, d, fguess, amt, nd, divs, sy)
        allocate(prem(yc(j)%n))
        prem = 0
        do i = 1, yc(j)%n
            if (.not. good(yc(j)%cb(i), yc(j)%ca(i))) cycle
            if (abs(log(yc(j)%k(i)/fguess)) > 0.1_dp) cycle
            if (nd > 0) prem(i) = premium(qf_call, sy, yc(j)%k(i), t, r, vol_at(xc(jx), yc(j)%k(i)*xc(jx)%f/fguess, 0), &
                nd, divs)
        end do
        a = fguess - 4
        b = fguess + 4
        x1 = b - gr*(b - a)
        x2 = a + gr*(b - a)
        f1 = call_sse(j, jx, fguess, d, t, prem, x1)
        f2 = call_sse(j, jx, fguess, d, t, prem, x2)
        do it = 1, 60
            if (f1 < f2) then
                b = x2
                x2 = x1
                f2 = f1
                x1 = b - gr*(b - a)
                f1 = call_sse(j, jx, fguess, d, t, prem, x1)
            else
                a = x1
                x1 = x2
                f1 = f2
                x2 = a + gr*(b - a)
                f2 = call_sse(j, jx, fguess, d, t, prem, x2)
            end if
            if (b - a < 1.0e-5_dp) exit
        end do
        f = 0.5_dp*(a + b)
        if (f < fguess - 3.99_dp .or. f > fguess + 3.99_dp) f = nan
    end function call_forward

    real(dp) function call_sse(j, jx, fguess, d, t, prem, fy) result(e)
        integer, intent(in) :: j, jx
        real(dp), intent(in) :: fguess, d, t, prem(:), fy
        real(dp) :: v, m, w
        integer :: ii, n
        e = 0
        n = 0
        do ii = 1, yc(j)%n
            if (.not. good(yc(j)%cb(ii), yc(j)%ca(ii))) cycle
            if (abs(log(yc(j)%k(ii)/fguess)) > 0.1_dp) cycle
            if (ieee_is_nan(prem(ii))) cycle
            v = vol_at(xc(jx), yc(j)%k(ii)*xc(jx)%f/fy, 0)
            if (ieee_is_nan(v)) cycle
            m = black_price(qf_call, fy, yc(j)%k(ii), d, v*sqrt(t)) + prem(ii)
            w = 1/(yc(j)%ca(ii) - yc(j)%cb(ii))**2
            e = e + w*(m - 0.5_dp*(yc(j)%cb(ii) + yc(j)%ca(ii)))**2
            n = n + 1
        end do
        if (n < 3) e = huge(1.0_dp)
    end function call_sse

    subroutine spy_section(uout)
        integer, intent(in) :: uout
        integer, parameter :: nbk = 5
        real(dp), parameter :: edges(0:nbk) = [0.0_dp, 0.01_dp, 0.03_dp, 0.06_dp, 0.12_dp, 0.31_dp]
        real(dp), allocatable :: fproj(:), fmkt(:), amkt(:), aproj(:), ex_mkt(:), err1(:), err2(:), dvo(:), pc(:), pp(:)
        real(dp), allocatable :: berr(:, :), bspr(:, :), fraw(:), fpar(:), pmk(:), pmd(:)
        integer, allocatable :: bn(:, :), bin(:, :)
        integer, allocatable :: jxs(:)
        real(dp) :: t, d, r, fx, sy, kx, vm, vb, va, eu1, eu2, eul, euh, prem, m1, m2, mid, bid, ask, veq, k, x
        real(dp) :: sstar, a0m, pvd, drec, tau, sxy, sxx, t0, t1, tpmd, tpmk, tpmk1
        integer :: j, jx, i, side, nd, nn, nin1, nin2, ninb, nall, nall1, nall2, ib, io
        type(cash_dividends) :: divs
        character(len=1) :: sc
        character(len=12) :: rec

        allocate(fproj(nyc), fmkt(nyc), amkt(nyc), aproj(nyc), jxs(nyc), fraw(nyc), fpar(nyc))
        fraw = nan
        fpar = nan
        fproj = nan
        fmkt = nan
        amkt = nan
        aproj = nan
        do j = 1, nyc
            jxs(j) = match_x(j)
            jx = jxs(j)
            if (jx == 0) cycle
            aproj(j) = accrued(yc(j)%t)
            fproj(j) = q*xc(jx)%f + aproj(j)
            fpar(j) = spy_forward(j, jx, fproj(j), ex_amt, raw=fraw(j))
            fmkt(j) = call_forward(j, jx, fproj(j), ex_amt)
            amkt(j) = fmkt(j) - q*xc(jx)%f
        end do
        ! SPY-implied dividends: accrued cash rises linearly from each ex-date
        ! (least squares through zero over the expiries of the quarter)
        allocate(ex_mkt(size(ex_t)))
        do i = 1, size(ex_t)
            t0 = t_prev
            if (i > 1) t0 = ex_t(i - 1)
            t1 = ex_t(i)
            sxy = 0
            sxx = 0
            io = 0
            do j = 1, nyc
                if (ieee_is_nan(amkt(j))) cycle
                if (yc(j)%t <= t0 + 20/ann .or. yc(j)%t >= t1 - 1.0e-9_dp) cycle
                tau = yc(j)%t - t0
                sxy = sxy + amkt(j)*tau
                sxx = sxx + tau*tau
                io = io + 1
            end do
            if (io >= 2) then
                ex_mkt(i) = sxy/sxx*(t1 - t0)
            else
                ex_mkt(i) = ex_amt(i)
            end if
        end do
        ! reconciling discount: before the first ex-date the index dividends
        ! paid by T are (A_T - A_0 + expenses)/q, so D(T) = (S* - PV)/F_x(T)
        sstar = xc(1)%d*xc(1)%f
        a0m = amkt(1)
        write(output_unit, '(/,a)') '3. SPY forwards: projected from SPX (q F_x + accrued dividends) against SPY quotes'
        write(output_unit, '(a)') '   F_y calls: SPY calls matched to SPX vols (used below); F_y parity: SPY put-call parity'// &
            ' with the model'
        write(output_unit, '(a)') '   premia removed; F_y raw: parity without removing them; A = F_y - q F_x, accrued cash;'// &
            ' rate rec: SPX'
        write(output_unit, '(a)') '   discount rate reconciling A calls with the SPX dividends (before the first ex-date)'
        write(output_unit, '(a)') '   expiry      days   F_x        F_y proj  F_y calls F_y parity  F_y raw   A proj  A calls'// &
            '  SPX rate  rate rec'
        do j = 1, nyc
            jx = jxs(j)
            if (jx == 0) then
                write(output_unit, '(3x,a10,a)') yc(j)%date, '  (no SPX expiry)'
                cycle
            end if
            rec = ''
            if (yc(j)%t < ex_t(1) - 1.0e-9_dp .and. j > 1) then
                pvd = (amkt(j) - a0m + expense*nav*(yc(j)%t - yc(1)%t))/q
                drec = (sstar - pvd)/xc(jx)%f
                write(rec, '(f9.3)') -100*log(drec)/yc(j)%t
            end if
            write(output_unit, '(3x,a10,i6,f11.2,4f10.3,2f8.3,f9.3,a)') yc(j)%date, yc(j)%day - val_day, xc(jx)%f, &
                fproj(j), fmkt(j), fpar(j), fraw(j), aproj(j), amkt(j), -100*log(xc(jx)%d)/yc(j)%t, rec
        end do
        write(output_unit, '(a)') '   ex-date     dividend: SPX projection   SPY calls (quarters with 2+ expiries'// &
            ' 20+ days after the last ex-date)'
        do i = 1, size(ex_t)
            write(output_unit, '(3x,a10,f20.4,f20.4)') date_of(val_day + nint(ex_t(i)*ann)), ex_amt(i), ex_mkt(i)
        end do

        ! pricing
        write(output_unit, '(/,a,i0,a,i0,a)') '4. SPY options priced with SPX volatilities (FD ', nx, ' x ', nt, &
            ', spot-jump cash dividends)'
        write(output_unit, '(a)') '   A: SPY forward from SPY calls; P: SPY forward projected from SPX alone.'
        write(output_unit, '(a)') '   in: share with SPY bid <= model <= ask; band: SPY mid within the model band from the'// &
            ' SPX bid/ask vols (A)'
        write(output_unit, '(a)') '   dmid: median model - SPY mid, cents; dvol: median SPY European-equivalent vol - SPX'// &
            ' vol, OTM (A)'
        write(output_unit, '(a)') '   prem: model early-exercise premium in cents, mean / max over calls and over puts (A);'// &
            ' put prem'
        write(output_unit, '(a)') '   model / market: mean over puts within 6 percent of F_y of the model premium and of SPY'// &
            ' mid minus'
        write(output_unit, '(a)') '   the European value from SPX (cents), and their ratio'
        write(output_unit, '(a)') '   expiry      days    n  in A  in P  band  dmid A  dmid P  dvol   calls prem    puts prem'// &
            '  put prem model/market ratio'
        allocate(bn(nbk, 2), bin(nbk, 2), berr(nbk, 2), bspr(nbk, 2))
        bn = 0
        bin = 0
        berr = 0
        bspr = 0
        nall = 0
        nall1 = 0
        nall2 = 0
        tpmd = 0
        tpmk = 0
        tpmk1 = 0
        do j = 1, nyc
            jx = jxs(j)
            if (jx == 0 .or. ieee_is_nan(fmkt(j))) cycle
            t = yc(j)%t
            d = xc(jx)%d
            r = -log(d)/t
            fx = xc(jx)%f
            call setup_expiry(t, d, fmkt(j), ex_mkt, nd, divs, sy)
            allocate(err1(0), err2(0), dvo(0), pc(0), pp(0), pmk(0), pmd(0))
            nn = 0
            nin1 = 0
            nin2 = 0
            ninb = 0
            do i = 1, yc(j)%n
                k = yc(j)%k(i)
                do side = -1, 1, 2
                    if (side == qf_call) then
                        bid = yc(j)%cb(i)
                        ask = yc(j)%ca(i)
                    else
                        bid = yc(j)%pb(i)
                        ask = yc(j)%pa(i)
                    end if
                    if (.not. good(bid, ask)) cycle
                    x = log(k/fmkt(j))
                    if (abs(x) > edges(nbk)) cycle
                    kx = k*fx/fmkt(j)
                    vm = vol_at(xc(jx), kx, 0)
                    if (ieee_is_nan(vm)) cycle
                    vb = vol_at(xc(jx), kx, 1)
                    va = vol_at(xc(jx), kx, 2)
                    prem = premium(side, sy, k, t, r, vm, nd, divs)
                    if (ieee_is_nan(prem)) cycle
                    eu2 = black_price(side, fmkt(j), k, d, vm*sqrt(t))
                    ! projected: SPX forward mapping with the projected SPY forward
                    eu1 = black_price(side, fproj(j), k, d, vol_at(xc(jx), k*fx/fproj(j), 0)*sqrt(t))
                    eul = eu2
                    euh = eu2
                    if (.not. ieee_is_nan(vb)) eul = black_price(side, fmkt(j), k, d, vb*sqrt(t))
                    if (.not. ieee_is_nan(va)) euh = black_price(side, fmkt(j), k, d, va*sqrt(t))
                    m2 = eu2 + prem
                    m1 = eu1 + prem
                    mid = 0.5_dp*(bid + ask)
                    nn = nn + 1
                    if (m2 >= bid - 1.0e-9_dp .and. m2 <= ask + 1.0e-9_dp) nin2 = nin2 + 1
                    if (.not. ieee_is_nan(m1)) then
                        if (m1 >= bid - 1.0e-9_dp .and. m1 <= ask + 1.0e-9_dp) nin1 = nin1 + 1
                        err1 = [err1, 100*(m1 - mid)]
                    end if
                    if (mid >= eul + prem - 1.0e-9_dp .and. mid <= euh + prem + 1.0e-9_dp) ninb = ninb + 1
                    err2 = [err2, 100*(m2 - mid)]
                    veq = black_vol(side, fmkt(j), k, d, t, mid - prem)
                    io = 2
                    if ((side == qf_call .and. k >= fmkt(j)) .or. (side == qf_put .and. k < fmkt(j))) then
                        io = 1
                        if (.not. ieee_is_nan(veq)) dvo = [dvo, 100*(veq - vm)]
                    end if
                    do ib = 1, nbk
                        if (abs(x) <= edges(ib)) exit
                    end do
                    ib = min(ib, nbk)
                    bn(ib, io) = bn(ib, io) + 1
                    if (m2 >= bid - 1.0e-9_dp .and. m2 <= ask + 1.0e-9_dp) bin(ib, io) = bin(ib, io) + 1
                    berr(ib, io) = berr(ib, io) + abs(m2 - mid)
                    bspr(ib, io) = bspr(ib, io) + (ask - bid)
                    if (side == qf_call) then
                        pc = [pc, 100*prem]
                    else
                        pp = [pp, 100*prem]
                        if (abs(x) <= 0.06_dp) then
                            pmk = [pmk, 100*(mid - eu2)]
                            pmd = [pmd, 100*prem]
                            if (yc(j)%t >= 20/ann .and. .not. ieee_is_nan(eu1)) tpmk1 = tpmk1 + 100*(mid - eu1)
                        end if
                    end if
                    if (uout > 0) then
                        sc = merge('C', 'P', side == qf_call)
                        write(uout, '(a,",",f0.6,",",a,",",f0.2,2(",",f0.4),",",f0.3,3(",",f0.5),",",f0.4,",",f0.5,'// &
                            '4(",",f0.4),",",f0.5)') yc(j)%date, t, sc, k, bid, ask, kx, vm, vb, va, eu2, prem, m2, m1, &
                            eul + prem, euh + prem, veq
                    end if
                end do
            end do
            nall = nall + nn
            nall1 = nall1 + nin1
            nall2 = nall2 + nin2
            if (nn > 0) write(output_unit, '(3x,a10,i6,i5,3f6.1,2f8.1,f7.2,2(f8.2,f7.1),2f8.2,f7.2)') yc(j)%date, &
                yc(j)%day - val_day, nn, 100.0_dp*nin2/nn, 100.0_dp*nin1/nn, 100.0_dp*ninb/nn, median(err2), median(err1), &
                median(dvo), sum(pc)/max(size(pc), 1), maxval([0.0_dp, pc]), sum(pp)/max(size(pp), 1), maxval([0.0_dp, pp]), &
                sum(pmd)/max(size(pmd), 1), sum(pmk)/max(size(pmk), 1), sum(pmk)/max(sum(pmd), tiny(1.0_dp))
            if (yc(j)%t >= 20/ann) then
                tpmd = tpmd + sum(pmd)
                tpmk = tpmk + sum(pmk)
            end if
            deallocate(err1, err2, dvo, pc, pp, pmk, pmd)
        end do
        if (nall > 0) write(output_unit, '(a,i0,a,f6.1,a,f6.1,a)') '   all: ', nall, ' options; model inside the SPY quote: ', &
            100.0_dp*nall2/nall, ' percent (A), ', 100.0_dp*nall1/nall, ' percent (P)'
        write(output_unit, '(a,f6.3,a,f6.3,a)') '   market / model put premium, puts within 6 percent, expiries of 20 days'// &
            ' or more: ', tpmk/max(tpmd, tiny(1.0_dp)), ' (A), ', tpmk1/max(tpmd, tiny(1.0_dp)), ' (P)'
        write(output_unit, '(/,a)') '   by |log(K/F_y)| (A):        out of the money                 in the money'
        write(output_unit, '(a)') '   range            n   in pct  mean |err|  spread       n   in pct  mean |err|  spread'
        do ib = 1, nbk
            write(output_unit, '(3x,f5.2,a,f5.2,2(i8,f8.1,2f10.3))') edges(ib - 1), ' -', edges(ib), &
                (bn(ib, io), 100.0_dp*bin(ib, io)/max(bn(ib, io), 1), berr(ib, io)/max(bn(ib, io), 1), &
                bspr(ib, io)/max(bn(ib, io), 1), io = 1, 2)
        end do
        write(output_unit, '(a)') '   (mean |err| and spread in dollars)'
    end subroutine spy_section

end program spx_spy

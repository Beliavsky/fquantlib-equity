! Does daily OHLC information improve a daily NAGARCH for ETFs?
!
!   garch_ohlc_fit prices_ohlc.csv [--split YYYY-MM-DD] [--rv rv.csv] [--symbols SPY,EFA]
!
! prices_ohlc.csv is a Yahoo-style wide file (as in garch-bfgs): a row
! "symbol,SPY,SPY,...", a row "field,Open,High,Low,Close,Adj Close,...", a
! row "Date,,,..." and then one row per date. Open, high and low are put on
! the dividend basis of Adj Close by the day's Adj Close / Close, so the
! overnight return ln(O_t/C_{t-1}) and the close-to-close return y_t =
! ln(A_t/A_{t-1}) share it. For each symbol (all, or --symbols) the models,
! all with normal shocks, are
!   NAGARCH                       h_t = omega + alpha (y - theta sqrt h)^2 + beta h
!   NAGARCH-range, x = ...        the same + gamma x_{t-1}
! with x the range-based variance of the day (qf_garch_fit ohlc_variance):
! Parkinson alone (intraday), the squared overnight return alone, and the
! squared overnight return plus Parkinson, Garman-Klass or Rogers-Satchell.
! A day without a usable bar uses y^2. Reported, in sample: the
! log-likelihood, AIC, a Vuong statistic against NAGARCH (Newey-West), gamma,
! theta and the persistence alpha (1 + theta^2) + beta + gamma mean(x)/mean(y^2);
! out of sample (parameters fitted on the dates before --split, default
! 2019-01-01, variances run over the whole sample): the mean QLIKE
! log h + y^2/h after the split, its difference from NAGARCH and the
! Newey-West t of that difference (< 0 favors the row). With --rv (a file of
! date and rk, as from tools/spy_realized.py, for the first symbol) it also
! reports, over the common dates, corr(log h_t, log rk_t) and the QLIKE
! against rk.
program garch_ohlc_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use iso_fortran_env, only: output_unit, error_unit
    use qf_equity, only: dp, qf_ok
    use qf_garch_fit
    implicit none
    integer, parameter :: nx = 5, nmod = nx + 1
    character(len=24), parameter :: mname(nmod) = [character(len=24) :: 'NAGARCH', 'x = Parkinson', &
        'x = overnight^2', 'x = ov^2 + Parkinson', 'x = ov^2 + Garman-Klass', 'x = ov^2 + Rogers-Satchell']
    character(len=1024) :: path, arg, rvpath, symlist
    character(len=10) :: split_date
    character(len=16), allocatable :: syms(:), fields(:)
    character(len=10), allocatable :: dates(:), rdate(:)
    real(dp), allocatable :: tab(:, :), rk(:)
    integer :: na, i, nrow, ncol, isym
    logical :: first

    na = command_argument_count()
    if (na < 1) then
        write(error_unit, '(a)') 'usage: garch_ohlc_fit prices_ohlc.csv [--split YYYY-MM-DD] [--rv rv.csv] [--symbols S1,S2]'
        error stop 1
    end if
    call get_command_argument(1, path)
    split_date = '2019-01-01'
    rvpath = ''
    symlist = ''
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--split')
            call get_command_argument(i + 1, arg)
            split_date = arg(1:10)
        case ('--rv')
            call get_command_argument(i + 1, rvpath)
        case ('--symbols')
            call get_command_argument(i + 1, symlist)
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    call read_wide(trim(path))
    if (len_trim(rvpath) > 0) call read_rv(trim(rvpath))
    write(output_unit, '(5a,i0,a)') 'file ', trim(path), ', ', dates(1)//' to '//dates(nrow), ', ', nrow, ' dates'
    first = .true.
    do isym = 1, size(syms)
        if (len_trim(syms(isym)) == 0) cycle
        if (count(syms(1:isym) == syms(isym)) > 1) cycle
        if (len_trim(symlist) > 0) then
            if (index(','//trim(symlist)//',', ','//trim(syms(isym))//',') == 0) cycle
        end if
        call one_symbol(syms(isym), first .and. len_trim(rvpath) > 0)
        first = .false.
    end do

contains

    subroutine one_symbol(sym, use_rv)
        character(len=*), intent(in) :: sym
        logical, intent(in) :: use_rv
        integer :: io_, ih, il, ic, ia, k, n, m, ntr, nfall
        real(dp), allocatable :: y(:), x(:, :), o(:), hi(:), lo(:), cl(:), cp(:), h(:, :), lt(:, :)
        character(len=10), allocatable :: dt(:)
        logical, allocatable :: good(:)
        type(nagarch_fit_result) :: f0
        type(nagarch_range_fit_result) :: fr(nx), ft(nx)
        type(nagarch_fit_result) :: f0t
        real(dp) :: ll(nmod), pers(nmod), gam(nmod), th(nmod), aal(nmod), q(nmod), qd(nmod), qt(nmod), vz(nmod), fac
        real(dp) :: cr(nmod), qrk(nmod)
        integer :: npar(nmod), status(nmod), nrk
        integer, allocatable :: irk(:)

        io_ = col(sym, 'Open')
        ih = col(sym, 'High')
        il = col(sym, 'Low')
        ic = col(sym, 'Close')
        ia = col(sym, 'Adj Close')
        if (min(io_, ih, il, ic, ia) == 0) then
            write(output_unit, '(3a)') 'skipping ', trim(sym), ': missing a field'
            return
        end if
        allocate(good(nrow))
        good = .true.
        do k = 1, nrow
            good(k) = all(ieee_is_finite(tab(k, [io_, ih, il, ic, ia]))) .and. all(tab(k, [io_, ih, il, ic, ia]) > 0)
        end do
        n = 0
        do k = 2, nrow
            if (good(k) .and. good(k - 1)) n = n + 1
        end do
        allocate(y(n), x(n, nx), o(n), hi(n), lo(n), cl(n), cp(n), dt(n), h(n, nmod), lt(n, nmod))
        m = 0
        nfall = 0
        do k = 2, nrow
            if (.not. (good(k) .and. good(k - 1))) cycle
            m = m + 1
            fac = tab(k, ia)/tab(k, ic)
            o(m) = tab(k, io_)*fac
            hi(m) = tab(k, ih)*fac
            lo(m) = tab(k, il)*fac
            cl(m) = tab(k, ia)
            cp(m) = tab(k - 1, ia)
            y(m) = log(cl(m)/cp(m))
            dt(m) = dates(k)
        end do
        x(:, 1) = ohlc_variance(o, hi, lo, cl, cp, 1, .false.)
        x(:, 2) = log(o/cp)**2
        x(:, 3) = ohlc_variance(o, hi, lo, cl, cp, 1, .true.)
        x(:, 4) = ohlc_variance(o, hi, lo, cl, cp, 2, .true.)
        x(:, 5) = ohlc_variance(o, hi, lo, cl, cp, 3, .true.)
        nfall = count(.not. ieee_is_finite(x(:, 3)))
        do k = 1, nx
            where (.not. ieee_is_finite(x(:, k))) x(:, k) = y**2
        end do
        ntr = count(dt < split_date)

        write(output_unit, '(/,a,a,5a,i0,a,i0,3a)') trim(sym), ':', ' ', dt(1), ' to ', dt(n), ', ', n, &
            ' returns (', ntr, ' before ', split_date, ' for the out-of-sample fits)'
        write(output_unit, '(a,f8.4,a,5f8.4,a,i0)') '  annualized vol: close to close', sqrt(252*sum(y**2)/n), &
            ';  x/y^2 means (P, ov, ov+P, ov+GK, ov+RS):', [(sum(x(:, k))/sum(y**2), k = 1, nx)], &
            ';  bad bars ', nfall

        ! full sample
        f0 = nagarch_fit(y)
        call nagarch_range_path(y, y, f0%omega, f0%alpha, 0.0_dp, f0%beta, f0%theta, h(:, 1))
        ll(1) = f0%loglik
        npar(1) = 4
        gam(1) = 0
        th(1) = f0%theta
        aal(1) = f0%alpha*(1 + f0%theta**2)
        pers(1) = f0%alpha*(1 + f0%theta**2) + f0%beta
        status(1) = f0%status
        do k = 1, nx
            fr(k) = nagarch_range_fit(y, x(:, k))
            call nagarch_range_path(y, x(:, k), fr(k)%omega, fr(k)%alpha, fr(k)%gamma, fr(k)%beta, fr(k)%theta, &
                h(:, k + 1))
            ll(k + 1) = fr(k)%loglik
            npar(k + 1) = 5
            gam(k + 1) = fr(k)%gamma
            th(k + 1) = fr(k)%theta
            aal(k + 1) = fr(k)%alpha*(1 + fr(k)%theta**2)
            pers(k + 1) = fr(k)%alpha*(1 + fr(k)%theta**2) + fr(k)%beta + fr(k)%gamma*sum(x(:, k))/sum(y**2)
            status(k + 1) = fr(k)%status
        end do
        do k = 1, nmod
            lt(:, k) = -0.9189385332046727_dp - 0.5_dp*(log(h(:, k)) + y**2/h(:, k))
            vz(k) = nw_t(lt(:, k) - lt(:, 1))
        end do

        ! out of sample: fit before the split, run the variance over all dates
        f0t = nagarch_fit(y(1:ntr))
        call nagarch_range_path(y, y, f0t%omega, f0t%alpha, 0.0_dp, f0t%beta, f0t%theta, h(:, 1))
        do k = 1, nx
            ft(k) = nagarch_range_fit(y(1:ntr), x(1:ntr, k))
            call nagarch_range_path(y, x(:, k), ft(k)%omega, ft(k)%alpha, ft(k)%gamma, ft(k)%beta, ft(k)%theta, &
                h(:, k + 1))
        end do
        do k = 1, nmod
            lt(:, k) = log(h(:, k)) + y**2/h(:, k)          ! QLIKE
        end do
        do k = 1, nmod
            q(k) = sum(lt(ntr + 1:, k))/(n - ntr)
            qd(k) = q(k) - q(1)
            qt(k) = nw_t(lt(ntr + 1:, k) - lt(ntr + 1:, 1))
        end do

        write(output_unit, '(a)') '  model                        loglik  k          AIC   Vuong  a(1+t^2)     gamma    theta  ' &
            //'persist |  OOS QLIKE   diff  NW t'
        do k = 1, nmod
            write(output_unit, '(2x,a26,f12.2,i3,f13.2,f8.2,2f10.4,f9.3,f9.4,a,f11.4,f8.4,f6.2,a)') mname(k), ll(k), &
                npar(k), -2*ll(k) + 2*npar(k), vz(k), aal(k), gam(k), th(k), pers(k), ' |', q(k), qd(k), qt(k), &
                merge('    ', '  NC', status(k) == qf_ok)
        end do

        if (use_rv) then
            allocate(irk(n))
            irk = 0
            do k = 1, n
                do m = 1, size(rdate)
                    if (rdate(m) == dt(k)) then
                        irk(k) = m
                        exit
                    end if
                end do
            end do
            nrk = count(irk > 0)
            if (nrk > 20) then
                ! full-sample variances
                call nagarch_range_path(y, y, f0%omega, f0%alpha, 0.0_dp, f0%beta, f0%theta, h(:, 1))
                do k = 1, nx
                    call nagarch_range_path(y, x(:, k), fr(k)%omega, fr(k)%alpha, fr(k)%gamma, fr(k)%beta, &
                        fr(k)%theta, h(:, k + 1))
                end do
                do k = 1, nmod
                    cr(k) = corr(pack(log(h(:, k)), irk > 0), log(rk(pack(irk, irk > 0))))
                    qrk(k) = sum(pack(log(h(:, k)), irk > 0) + rk(pack(irk, irk > 0))/pack(h(:, k), irk > 0))/nrk
                end do
                write(output_unit, '(a,i0,a)') '  against the realized kernel rk (open to close) on ', nrk, &
                    ' common dates, full-sample fits: corr(log h_t, log rk_t), QLIKE(rk; h)'
                do k = 1, nmod
                    write(output_unit, '(2x,a26,2f10.4)') mname(k), cr(k), qrk(k)
                end do
            end if
        end if
    end subroutine one_symbol

    ! Newey-West t statistic of the mean of d (Bartlett, lag floor(4 (T/100)^(2/9)))
    pure real(dp) function nw_t(d) result(t)
        real(dp), intent(in) :: d(:)
        real(dp) :: mu, s
        integer :: n, lag, k

        n = size(d)
        t = 0
        if (n < 3) return
        mu = sum(d)/n
        lag = int(4*(n/100.0_dp)**(2.0_dp/9))
        s = sum((d - mu)**2)/n
        do k = 1, min(lag, n - 1)
            s = s + 2*(1 - k/(lag + 1.0_dp))*sum((d(k + 1:) - mu)*(d(:n - k) - mu))/n
        end do
        if (s > 0) t = mu/sqrt(s/n)
    end function nw_t

    pure real(dp) function corr(a, b) result(c)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: ma, mb

        ma = sum(a)/size(a)
        mb = sum(b)/size(b)
        c = sum((a - ma)*(b - mb))/sqrt(sum((a - ma)**2)*sum((b - mb)**2))
    end function corr

    integer function col(sym, field) result(j)
        character(len=*), intent(in) :: sym, field
        integer :: k

        j = 0
        do k = 1, ncol
            if (trim(syms(k)) == sym .and. trim(fields(k)) == field) then
                j = k
                return
            end if
        end do
    end function col

    ! split a CSV line into tokens, keeping empty ones
    subroutine split_csv(line, tok, nt)
        character(len=*), intent(in) :: line
        character(len=*), intent(out) :: tok(:)
        integer, intent(out) :: nt
        integer :: a, b

        tok = ''
        nt = 0
        a = 1
        do
            b = index(line(a:), ',')
            nt = nt + 1
            if (nt > size(tok)) exit
            if (b == 0) then
                tok(nt) = adjustl(line(a:len_trim(line)))
                exit
            end if
            tok(nt) = adjustl(line(a:a + b - 2))
            a = a + b
        end do
        nt = min(nt, size(tok))
    end subroutine split_csv

    subroutine read_wide(file)
        character(len=*), intent(in) :: file
        character(len=65536) :: line
        character(len=32) :: tok(2048)
        integer :: u, io, nt, k, cap
        real(dp), allocatable :: tmp(:, :)
        character(len=10), allocatable :: dtmp(:)

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the prices file'
        read(u, '(a)') line
        call split_csv(line, tok, nt)
        if (tok(1) /= 'symbol') error stop 'first row must start with symbol'
        ncol = nt - 1
        allocate(syms(ncol), fields(ncol))
        syms = tok(2:nt)
        read(u, '(a)') line
        call split_csv(line, tok, nt)
        if (tok(1) /= 'field') error stop 'second row must start with field'
        fields = tok(2:ncol + 1)
        cap = 32768
        allocate(tab(cap, ncol), dates(cap))
        nrow = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split_csv(line, tok, nt)
            if (tok(1) == 'Date' .or. len_trim(tok(1)) < 10) cycle
            nrow = nrow + 1
            if (nrow > cap) then
                allocate(tmp(2*cap, ncol), dtmp(2*cap))
                tmp(1:cap, :) = tab
                dtmp(1:cap) = dates
                call move_alloc(tmp, tab)
                call move_alloc(dtmp, dates)
                cap = 2*cap
            end if
            dates(nrow) = tok(1)(1:10)
            do k = 1, ncol
                tab(nrow, k) = ieee_value(0.0_dp, ieee_quiet_nan)
                if (k + 1 <= nt) then
                    if (len_trim(tok(k + 1)) > 0) read(tok(k + 1), *, iostat=io) tab(nrow, k)
                    if (io /= 0) tab(nrow, k) = ieee_value(0.0_dp, ieee_quiet_nan)
                end if
            end do
        end do
        close(u)
        if (nrow < 100) error stop 'too few dates'
    end subroutine read_wide

    subroutine read_rv(file)
        character(len=*), intent(in) :: file
        character(len=4096) :: line
        character(len=32) :: tok(64)
        integer :: u, io, nt, ik, m, cap, k

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the rv file'
        read(u, '(a)') line
        call split_csv(line, tok, nt)
        ik = 0
        do k = 1, nt
            if (trim(tok(k)) == 'rk') ik = k
        end do
        if (ik == 0) error stop 'rv file needs an rk column'
        cap = 16384
        allocate(rdate(cap), rk(cap))
        m = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split_csv(line, tok, nt)
            m = m + 1
            if (m > cap) error stop 'too many rv rows'
            rdate(m) = tok(1)(1:10)
            read(tok(ik), *) rk(m)
        end do
        close(u)
        rdate = rdate(1:m)
        rk = rk(1:m)
    end subroutine read_rv
end program garch_ohlc_fit

! Historical VIX futures with no option data (qf_vix_futures_history).
!
!   vix_futures_history panel.csv indices.csv [sigma [series.csv [c [sigma_d]]]]
!
! panel.csv: tools/vx_panel.py output (date, expiry, monthly, days, price,
! open, high, low, close, volume, open_interest). indices.csv: a Date column
! and VIX and VVIX columns (spy_gspc_vix_indices.csv). sigma (default 0.6)
! is the Heston volatility of variance held fixed in the daily curve fits;
! series.csv receives one row per day of those fits ('-' for none). c (default
! 6.2) and sigma_d (default 1.5) are the floor and the volatility of
! log(VIX - c) held in the displaced curve fits.
!
! Output:
!   bucket   volatility of daily log returns by days to expiry (close to close
!            with its standard error, and Parkinson range volatility), for all
!            contracts and for monthlies, whole sample and two halves
!   maturity one- and two-factor fits of the monthly bucket variances
!            (mean-reversion speeds k1, k2 per year and half-lives in days)
!   vvix     VVIX against the realized volatility of the monthly future over
!            the following 30 days to its expiry
!   heston   daily Heston fits of the monthly futures curve and spot VIX:
!            quantiles of v0, kappa, theta and the RMSE
!   displaced daily fits of the same days with VIX = c + exp(x), x
!            Ornstein-Uhlenbeck (qf_vix_displaced), spot VIX the initial
!            value: quantiles of kappa, the median level c + exp(mu), the
!            futures RMSE, and the Heston futures-only RMSE on the same days
program vix_futures_history_app
    use iso_fortran_env, only: output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok
    use qf_vix_futures_history
    use qf_vix_displaced, only: displaced_curve_result, displaced_fit_curve
    use qf_heston, only: heston_parameters
    use qf_vix_futures, only: heston_vix_future, heston_vix_future_result
    implicit none
    integer, allocatable :: date(:), expiry(:), monthly(:), volume(:), order(:), cal(:), rank(:)
    real(dp), allocatable :: days(:), price(:), high(:), low(:)
    integer, allocatable :: idate(:)
    real(dp), allocatable :: ivix(:), ivvix(:)
    real(dp), allocatable :: rdays(:), rret(:), rrange(:)
    integer, allocatable :: rdate(:), rmonthly(:)
    real(dp) :: sigma, c_floor, sigma_d
    character(len=1024) :: arg, panel_file, index_file, series_file
    real(dp), parameter :: edges(16) = [1, 4, 8, 15, 22, 29, 36, 50, 64, 85, 106, 127, 155, 183, 245, 310]
    integer :: n, nargs, split_date

    nargs = command_argument_count()
    if (nargs < 2) error stop 'usage: vix_futures_history panel.csv indices.csv [sigma [series.csv]]'
    call get_command_argument(1, panel_file)
    call get_command_argument(2, index_file)
    sigma = 0.6_dp
    if (nargs >= 3) then
        call get_command_argument(3, arg)
        read(arg, *) sigma
    end if
    series_file = ''
    if (nargs >= 4) call get_command_argument(4, series_file)
    if (series_file == '-') series_file = ''
    c_floor = 6.2_dp
    sigma_d = 1.5_dp
    if (nargs >= 5) then
        call get_command_argument(5, arg)
        read(arg, *) c_floor
    end if
    if (nargs >= 6) then
        call get_command_argument(6, arg)
        read(arg, *) sigma_d
    end if

    call read_panel(trim(panel_file))
    call read_indices(trim(index_file))
    call make_returns()
    split_date = day_number(2020, 1, 1)

    write(output_unit, '(a)') 'bucket,set,period,lo_days,hi_days,n,mean_days,vol,vol_se,range_vol,n_range'
    call bucket_report('all', 'all', rdays, rret, rrange)
    call bucket_report('monthly', 'all', pack(rdays, rmonthly == 1), pack(rret, rmonthly == 1), &
        pack(rrange, rmonthly == 1))
    call bucket_report('monthly', '2013-2019', pack(rdays, rmonthly == 1 .and. rdate < split_date), &
        pack(rret, rmonthly == 1 .and. rdate < split_date), pack(rrange, rmonthly == 1 .and. rdate < split_date))
    call bucket_report('monthly', '2020-2025', pack(rdays, rmonthly == 1 .and. rdate >= split_date), &
        pack(rret, rmonthly == 1 .and. rdate >= split_date), pack(rrange, rmonthly == 1 .and. rdate >= split_date))

    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'maturity,period,factors,status,k1,k2,half_life1_days,half_life2_days,' // &
        'sd1_short,sd2_short,rho,chi2,buckets'
    call maturity_report('all', pack(rdays, rmonthly == 1), pack(rret, rmonthly == 1))
    call maturity_report('2013-2019', pack(rdays, rmonthly == 1 .and. rdate < split_date), &
        pack(rret, rmonthly == 1 .and. rdate < split_date))
    call maturity_report('2020-2025', pack(rdays, rmonthly == 1 .and. rdate >= split_date), &
        pack(rret, rmonthly == 1 .and. rdate >= split_date))

    call vvix_report()
    call heston_report()
contains
    subroutine bucket_report(set, period, d, r, g)
        character(*), intent(in) :: set, period
        real(dp), intent(in) :: d(:), r(:), g(:)
        type(vx_bucket) :: b(size(edges) - 1)
        integer :: j

        call vx_maturity_buckets(d, r, g, edges, b)
        do j = 1, size(b)
            if (b(j)%n < 2) cycle
            write(output_unit, '(a,",",a,",",a,2(",",f0.0),",",i0,",",f0.1,3(",",f0.4),",",i0)') 'bucket', set, &
                period, b(j)%lo, b(j)%hi, b(j)%n, b(j)%mean_days, sqrt(b(j)%variance), &
                b(j)%variance_se/(2*sqrt(b(j)%variance)), sqrt(b(j)%range_variance), b(j)%n_range
        end do
    end subroutine bucket_report

    subroutine maturity_report(period, d, r)
        character(*), intent(in) :: period
        real(dp), intent(in) :: d(:), r(:)
        type(vx_bucket) :: b(size(edges) - 1)
        type(vx_maturity_fit) :: f
        real(dp), allocatable :: tau(:), var(:), w(:)
        logical :: use(size(edges) - 1)
        real(dp) :: dummy(size(d))
        integer :: m

        dummy = -1
        call vx_maturity_buckets(d, r, dummy, edges, b)
        ! The back months (245 days and more) trade thinly: their
        ! close-to-close variance is inflated by noise.
        use = b%n >= 50 .and. b%variance_se > 0 .and. b%hi <= 245
        tau = pack(b%mean_days, use)/365
        var = pack(b%variance, use)
        w = 1/pack(b%variance_se, use)**2
        do m = 1, 2
            call vx_fit_maturity_vol(tau, var, w, m, f)
            write(output_unit, '(a,",",a,",",i0,",",i0,2(",",f0.3),2(",",f0.1),3(",",f0.4),",",es11.3,",",i0)') &
                'maturity', period, m, f%status, f%k1, f%k2, 365*log(2.0_dp)/f%k1, &
                merge(365*log(2.0_dp)/max(f%k2, 1.0e-12_dp), 0.0_dp, m == 2), sqrt(f%a), sqrt(f%b), f%rho, f%chi2, &
                size(tau)
        end do
    end subroutine maturity_report

    ! VVIX against realized volatility over the same 30 days: for each
    ! monthly contract, from the first date with 28 to 32 days to expiry (and
    ! a VVIX value) to expiry, realized variance sum r^2 / (days/365), against
    ! (VVIX/100)^2 on that date.
    subroutine vvix_report()
        real(dp) :: s_r, s_v, ss, t0, iv
        integer :: i, a, b, cnt, above, k, first
        logical :: open_

        s_r = 0
        s_v = 0
        cnt = 0
        above = 0
        open_ = .false.
        do i = 1, n
            a = order(i)
            if (monthly(a) /= 1) cycle
            if (.not. open_) then
                if (days(a) < 28 .or. days(a) > 32) cycle
                k = findloc(idate, date(a), 1)
                if (k == 0) cycle
                if (.not. ivvix(k) > 0) cycle
                open_ = .true.
                first = a
                t0 = days(a)/365
                iv = ivvix(k)/100
                ss = 0
                cycle
            end if
            b = order(i - 1)
            if (expiry(a) /= expiry(first)) then
                open_ = .false.
                cycle
            end if
            if (rank(a) - rank(b) == 1) ss = ss + log(price(a)/price(b))**2
            if (date(a) == expiry(a)) then
                s_r = s_r + ss/t0
                s_v = s_v + iv**2
                cnt = cnt + 1
                if (ss/t0 > iv**2) above = above + 1
                open_ = .false.
            end if
        end do
        write(output_unit, '(a)') ''
        write(output_unit, '(a)') 'vvix,months,realized_vol,vvix_rms,ratio,months_realized_above'
        if (cnt > 0) write(output_unit, '(a,",",i0,3(",",f0.4),",",i0)') 'vvix', cnt, sqrt(s_r/cnt), &
            sqrt(s_v/cnt), sqrt(s_r/cnt)/sqrt(s_v/cnt), above
    end subroutine vvix_report

    ! Daily Heston curve fits: monthlies 5 to 280 days out, at least 4, plus
    ! spot VIX; warm start from the previous day.
    subroutine heston_report()
        type(vx_heston_fit) :: f
        real(dp), allocatable :: tau(:), fut(:), kap(:), the(:), v0(:), rm(:), dk(:), dlev(:), drm(:), hrm(:)
        type(displaced_curve_result) :: g
        integer :: cntd
        real(dp) :: start(3), spot
        integer :: d, i, k, u, cnt, lo, hi
        logical :: have_start

        allocate(kap(size(cal)), the(size(cal)), v0(size(cal)), rm(size(cal)), dk(size(cal)), dlev(size(cal)), &
            drm(size(cal)), hrm(size(cal)))
        cnt = 0
        cntd = 0
        have_start = .false.
        if (len_trim(series_file) > 0) then
            open(newunit=u, file=trim(series_file), status='replace', action='write')
            write(u, '(a)') 'date,spot_vix,contracts,v0,kappa,theta,rmse,status'
        end if
        lo = 1
        do d = 1, size(cal)
            ! Rows of this date are contiguous in the panel (sorted by date).
            do while (lo <= n)
                if (date(lo) >= cal(d)) exit
                lo = lo + 1
            end do
            hi = lo
            do while (hi <= n)
                if (date(hi) /= cal(d)) exit
                hi = hi + 1
            end do
            hi = hi - 1
            if (allocated(tau)) deallocate(tau, fut)
            allocate(tau(0), fut(0))
            do i = lo, hi
                if (monthly(i) == 1 .and. days(i) >= 5 .and. days(i) <= 280) then
                    tau = [tau, days(i)/365]
                    fut = [fut, price(i)]
                end if
            end do
            if (size(tau) < 4) cycle
            k = findloc(idate, cal(d), 1)
            spot = -1
            if (k > 0) spot = ivix(k)
            if (.not. spot > 0) cycle
            if (have_start) then
                call vx_fit_heston_curve(spot, tau, fut, sigma, f, start=start)
            else
                call vx_fit_heston_curve(spot, tau, fut, sigma, f)
            end if
            if (len_trim(series_file) > 0) write(u, '(a,",",f0.2,",",i0,4(",",es12.5),",",i0)') iso(cal(d)), spot, &
                size(tau), f%v0, f%kappa, f%theta, f%rmse, f%status
            if (f%status /= qf_ok) cycle
            cnt = cnt + 1
            v0(cnt) = f%v0
            kap(cnt) = f%kappa
            the(cnt) = f%theta
            rm(cnt) = f%rmse
            start = [f%v0, f%kappa, f%theta]
            have_start = .true.
            g = displaced_fit_curve(spot, tau, fut, c_floor, sigma_d)
            if (g%status == qf_ok) then
                cntd = cntd + 1
                dk(cntd) = g%kappa
                dlev(cntd) = c_floor + exp(g%mu)
                drm(cntd) = g%rmse
                hrm(cntd) = heston_futures_rmse(f, tau, fut)
            end if
        end do
        if (len_trim(series_file) > 0) close(u)
        write(output_unit, '(a)') ''
        write(output_unit, '(a,f0.3)') 'heston curve fits, sigma = ', sigma
        write(output_unit, '(a)') 'heston,quantity,days,q10,q25,median,q75,q90'
        if (cnt == 0) return
        call quantiles('kappa', kap(:cnt))
        call quantiles('vol_theta', 100*sqrt(the(:cnt)))
        call quantiles('vol_v0', 100*sqrt(v0(:cnt)))
        call quantiles('rmse', rm(:cnt))
        write(output_unit, '(a)') ''
        write(output_unit, '(a,f0.2,a,f0.3,a)') 'displaced curve fits, c = ', c_floor, ', sigma = ', sigma_d, &
            ' (same days; rmse over futures only, spot exact)'
        write(output_unit, '(a)') 'displaced,quantity,days,q10,q25,median,q75,q90'
        if (cntd == 0) return
        call quantiles('kappa', dk(:cntd), 'displaced')
        call quantiles('median_level', dlev(:cntd), 'displaced')
        call quantiles('rmse', drm(:cntd), 'displaced')
        call quantiles('heston_futures_rmse', hrm(:cntd), 'displaced')
        call quantiles('rmse_minus_heston', drm(:cntd) - hrm(:cntd), 'displaced')
    end subroutine heston_report

    ! RMSE of the Heston fit over the futures alone, VIX points.
    real(dp) function heston_futures_rmse(f, tau, fut) result(r)
        type(vx_heston_fit), intent(in) :: f
        real(dp), intent(in) :: tau(:), fut(:)
        type(heston_vix_future_result) :: h
        type(heston_parameters) :: hp
        integer :: i

        hp = heston_parameters(v0=f%v0, kappa=f%kappa, theta=f%theta, sigma=f%sigma, rho=0.0_dp)
        r = 0
        do i = 1, size(tau)
            h = heston_vix_future(hp, tau(i))
            r = r + (h%price - fut(i))**2
        end do
        r = sqrt(r/size(tau))
    end function heston_futures_rmse

    subroutine quantiles(name, x, prefix)
        character(*), intent(in) :: name
        character(*), intent(in), optional :: prefix
        real(dp), intent(in) :: x(:)
        real(dp) :: s(size(x))
        integer :: m
        character(len=:), allocatable :: tag

        tag = 'heston'
        if (present(prefix)) tag = prefix
        s = x
        call sort_real(s)
        m = size(s)
        write(output_unit, '(a,",",a,",",i0,5(",",f0.4))') tag, name, m, s(max(1, nint(0.1_dp*m))), &
            s(max(1, nint(0.25_dp*m))), s(max(1, nint(0.5_dp*m))), s(max(1, nint(0.75_dp*m))), &
            s(max(1, nint(0.9_dp*m)))
    end subroutine quantiles

    ! Returns within each contract between consecutive trading days of the
    ! panel's calendar.
    subroutine make_returns()
        integer :: i, a, b, cnt
        real(dp) :: g

        allocate(rdays(n), rret(n), rrange(n), rdate(n), rmonthly(n))
        cnt = 0
        do i = 2, n
            a = order(i - 1)
            b = order(i)
            if (expiry(a) /= expiry(b)) cycle
            if (rank(b) - rank(a) /= 1) cycle
            cnt = cnt + 1
            rdays(cnt) = days(a)
            rret(cnt) = log(price(b)/price(a))
            g = -1
            if (volume(b) > 0 .and. high(b) > low(b) .and. low(b) > 0) g = log(high(b)/low(b))**2
            rrange(cnt) = g
            rdate(cnt) = date(a)
            rmonthly(cnt) = monthly(b)
        end do
        rdays = rdays(:cnt)
        rret = rret(:cnt)
        rrange = rrange(:cnt)
        rdate = rdate(:cnt)
        rmonthly = rmonthly(:cnt)
    end subroutine make_returns

    subroutine read_panel(file)
        character(*), intent(in) :: file
        character(len=512) :: line
        character(len=10) :: ds, es
        real(dp) :: o, c, oi
        integer :: u, io, i, cap
        integer, allocatable :: key(:)

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the panel'
        read(u, '(a)') line
        cap = 1024
        allocate(date(cap), expiry(cap), monthly(cap), volume(cap), days(cap), price(cap), high(cap), low(cap))
        n = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            line = commas(line)
            n = n + 1
            if (n > cap) then
                cap = 2*cap
                call grow_i(date, cap)
                call grow_i(expiry, cap)
                call grow_i(monthly, cap)
                call grow_i(volume, cap)
                call grow_r(days, cap)
                call grow_r(price, cap)
                call grow_r(high, cap)
                call grow_r(low, cap)
            end if
            read(line, *, iostat=io) ds, es, monthly(n), days(n), price(n), o, high(n), low(n), c, volume(n), oi
            if (io /= 0) error stop 'bad panel row'
            date(n) = parse_date(ds)
            expiry(n) = parse_date(es)
        end do
        close(u)
        ! Calendar of trading dates and each row's rank in it.
        allocate(cal(0), rank(n))
        do i = 1, n
            if (size(cal) == 0) then
                cal = [date(i)]
            else if (date(i) /= cal(size(cal))) then
                cal = [cal, date(i)]
            end if
            rank(i) = size(cal)
        end do
        ! Rows ordered by (expiry, date).
        allocate(key(n))
        key = [((expiry(i) - 15000)*30000 + (date(i) - 15000), i = 1, n)]
        order = [(i, i = 1, n)]
        call sort_index(key, order)
    end subroutine read_panel

    subroutine read_indices(file)
        character(*), intent(in) :: file
        character(len=512) :: line
        character(len=32) :: f(20)
        integer :: u, io, cv, cvv, j, nf, cnt

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the indices file'
        read(u, '(a)') line
        call split(line, f, nf)
        cv = 0
        cvv = 0
        do j = 1, nf
            if (f(j) == 'VIX') cv = j
            if (f(j) == 'VVIX') cvv = j
        end do
        if (cv == 0 .or. cvv == 0) error stop 'indices file needs VIX and VVIX columns'
        allocate(idate(20000), ivix(20000), ivvix(20000))
        cnt = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, f, nf)
            if (nf < max(cv, cvv)) cycle
            cnt = cnt + 1
            if (cnt > size(idate)) error stop 'indices file too long'
            idate(cnt) = parse_date(f(1)(1:10))
            ivix(cnt) = value_of(f(cv))
            ivvix(cnt) = value_of(f(cvv))
        end do
        close(u)
        idate = idate(:cnt)
        ivix = ivix(:cnt)
        ivvix = ivvix(:cnt)
    end subroutine read_indices

    real(dp) function value_of(s) result(v)
        character(*), intent(in) :: s
        integer :: io

        v = ieee_value(0.0_dp, ieee_quiet_nan)
        if (len_trim(s) == 0) return
        read(s, *, iostat=io) v
        if (io /= 0) v = ieee_value(0.0_dp, ieee_quiet_nan)
    end function value_of

    ! Split a CSV line into fields (empty fields kept).
    subroutine split(line, f, nf)
        character(*), intent(in) :: line
        character(len=32), intent(out) :: f(:)
        integer, intent(out) :: nf
        integer :: i, start

        nf = 0
        start = 1
        f = ''
        do i = 1, len_trim(line) + 1
            if (i > len_trim(line) .or. line(i:i) == ',') then
                nf = nf + 1
                if (nf > size(f)) exit
                if (i > start) f(nf) = adjustl(line(start:i-1))
                start = i + 1
            end if
        end do
        nf = min(nf, size(f))
    end subroutine split

    function commas(s) result(t)
        character(*), intent(in) :: s
        character(len=len(s)) :: t
        integer :: i

        t = s
        do i = 1, len_trim(t)
            if (t(i:i) == ',') t(i:i) = ' '
        end do
    end function commas

    integer function parse_date(s) result(dn)
        character(*), intent(in) :: s
        integer :: y, m, d, io

        read(s(1:4), *, iostat=io) y
        if (io == 0) read(s(6:7), *, iostat=io) m
        if (io == 0) read(s(9:10), *, iostat=io) d
        if (io /= 0) error stop 'bad date'
        dn = day_number(y, m, d)
    end function parse_date

    ! Days since 1970-01-01 (proleptic Gregorian).
    pure integer function day_number(y0, m, d) result(dn)
        integer, intent(in) :: y0, m, d
        integer :: y, era, yoe, doy, doe

        y = y0
        if (m <= 2) y = y - 1
        era = merge(y, y - 399, y >= 0)/400
        yoe = y - era*400
        doy = (153*(m + merge(-3, 9, m > 2)) + 2)/5 + d - 1
        doe = yoe*365 + yoe/4 - yoe/100 + doy
        dn = era*146097 + doe - 719468
    end function day_number

    function iso(dn) result(s)
        integer, intent(in) :: dn
        character(len=10) :: s
        integer :: z, era, doe, yoe, y, doy, mp, d, m

        z = dn + 719468
        era = merge(z, z - 146096, z >= 0)/146097
        doe = z - era*146097
        yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
        y = yoe + era*400
        doy = doe - (365*yoe + yoe/4 - yoe/100)
        mp = (5*doy + 2)/153
        d = doy - (153*mp + 2)/5 + 1
        m = mp + merge(3, -9, mp < 10)
        if (m <= 2) y = y + 1
        write(s, '(i4.4,"-",i2.2,"-",i2.2)') y, m, d
    end function iso

    subroutine grow_i(a, cap)
        integer, allocatable, intent(inout) :: a(:)
        integer, intent(in) :: cap
        integer, allocatable :: t(:)

        allocate(t(cap))
        t(:size(a)) = a
        call move_alloc(t, a)
    end subroutine grow_i

    subroutine grow_r(a, cap)
        real(dp), allocatable, intent(inout) :: a(:)
        integer, intent(in) :: cap
        real(dp), allocatable :: t(:)

        allocate(t(cap))
        t(:size(a)) = a
        call move_alloc(t, a)
    end subroutine grow_r

    ! Merge sort of idx by key (stable).
    recursive subroutine sort_index(key, idx)
        integer, intent(in) :: key(:)
        integer, intent(inout) :: idx(:)
        integer :: m, i, j, k
        integer, allocatable :: a(:), b(:)

        if (size(idx) < 2) return
        m = size(idx)/2
        a = idx(:m)
        b = idx(m+1:)
        call sort_index(key, a)
        call sort_index(key, b)
        i = 1
        j = 1
        do k = 1, size(idx)
            if (j > size(b)) then
                idx(k) = a(i)
                i = i + 1
            else if (i > size(a)) then
                idx(k) = b(j)
                j = j + 1
            else if (key(a(i)) <= key(b(j))) then
                idx(k) = a(i)
                i = i + 1
            else
                idx(k) = b(j)
                j = j + 1
            end if
        end do
    end subroutine sort_index

    recursive subroutine sort_real(x)
        real(dp), intent(inout) :: x(:)
        real(dp), allocatable :: a(:), b(:)
        integer :: m, i, j, k

        if (size(x) < 2) return
        m = size(x)/2
        a = x(:m)
        b = x(m+1:)
        call sort_real(a)
        call sort_real(b)
        i = 1
        j = 1
        do k = 1, size(x)
            if (j > size(b)) then
                x(k) = a(i)
                i = i + 1
            else if (i > size(a)) then
                x(k) = b(j)
                j = j + 1
            else if (a(i) <= b(j)) then
                x(k) = a(i)
                i = i + 1
            else
                x(k) = b(j)
                j = j + 1
            end if
        end do
    end subroutine sort_real
end program vix_futures_history_app

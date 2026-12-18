! How the volatility of VIX moves with its level, and its calendar effects,
! from daily history.
!   vix_elasticity indices.csv [column]
! indices.csv has a Date column (YYYY-MM-DD) and the column (default VIX);
! rows with a missing value are skipped. With v = (VIX/100)^2:
!   calendar mean daily change of log VIX (percent, with t statistics) by
!            weekday over ordinary gaps (Friday to Monday, else one day), on
!            the day before a 3-day (or longer) weekend and over it; and the
!            mean level by weekday relative to a centered 21-day mean of log VIX;
!   bucket   realized volatility of log VIX changes by VIX level at the start,
!            from daily changes and from Wednesday-to-Wednesday changes, and
!            the mean VVIX there when a VVIX column exists;
!   cev      quasi-maximum-likelihood fit of dv = kappa(theta - v)dt +
!            sigma v^gamma dW (qf_cev_elasticity) with a 95% interval for
!            gamma, on the whole sample and on 1990-2007, 2008-2019, 2020-,
!            from daily data (dt = 1/252) and from Wednesdays (dt = 1/52).
! gamma = 1/2 is Heston, 1 lognormal (Hull-White, Bergomi), 3/2 the 3/2 model.
!   displaced maximum-likelihood fit of VIX = c + exp(x), x Ornstein-Uhlenbeck
!            (qf_vix_displaced): the floor c with a 95% interval, kappa, the
!            median level c + exp(mu), sigma, the half-life in days and the
!            log-likelihood gain over c = 0, on the same periods and samplings;
!            then the volatility of log(VIX - c) by VIX level at the weekly c;
!   nig      the same with NIG innovations (qf_vix_nig): c and its interval,
!            kappa, c + exp(mu), sigma, alpha, beta, alpha - beta (moments
!            E[(VIX - c)^p] finite for p below it), alpha delta of one step
!            (small: heavy tails) and the log-likelihood gain over the
!            Gaussian displaced fit at the same c;
!   nig_level the NIG fit with skew depending on the level at the start of
!            each step (qf_vix_nig_level), at the NIG floor: alpha, r0, r1,
!            the skewness of one step's shock at VIX 12, 20 and 40, and the
!            likelihood-ratio statistic against a constant skew (chi2(1)).
program vix_elasticity
    use iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_cev_elasticity, only: cev_fit_result, cev_fit
    use qf_vix_displaced, only: displaced_fit_result, displaced_fit
    use qf_vix_nig, only: nig_fit_result, nig_fit
    use qf_vix_nig_level, only: nig_level_fit_result, nig_level_fit, nig_level_skewness
    implicit none
    character(len=4096) :: line
    character(len=64) :: column, fields(64)
    character(len=10), allocatable :: date(:)
    real(dp), allocatable :: vix(:), vvix(:)
    integer, allocatable :: day(:)
    real(dp), parameter :: edges(8) = [0.0_dp, 13.0_dp, 16.0_dp, 20.0_dp, 25.0_dp, 30.0_dp, 40.0_dp, 1000.0_dp]
    character(len=1024) :: file
    integer :: u, io, nf, cd, cv, cvv, n, i
    real(dp) :: x, y

    if (command_argument_count() < 1) error stop 'usage: vix_elasticity indices.csv [column]'
    call get_command_argument(1, file)
    column = 'VIX'
    if (command_argument_count() >= 2) call get_command_argument(2, column)
    open(newunit=u, file=trim(file), status='old', action='read', iostat=io)
    if (io /= 0) error stop 'cannot open the indices file'
    read(u, '(a)', iostat=io) line
    call split(line, fields, nf)
    cd = 0
    cv = 0
    cvv = 0
    do i = 1, nf
        if (fields(i) == 'Date') cd = i
        if (fields(i) == column) cv = i
        if (fields(i) == 'VVIX') cvv = i
    end do
    if (cd == 0 .or. cv == 0) error stop 'the file needs Date and the chosen column'
    allocate(date(20000), vix(20000), vvix(20000))
    n = 0
    do
        read(u, '(a)', iostat=io) line
        if (io /= 0) exit
        call split(line, fields, nf)
        if (nf < cv) cycle
        read(fields(cv), *, iostat=io) x
        if (io /= 0 .or. .not. (x > 0) .or. len_trim(fields(cv)) == 0) cycle
        y = -1
        if (cvv > 0 .and. nf >= cvv) then
            if (len_trim(fields(cvv)) > 0) read(fields(cvv), *, iostat=io) y
            if (io /= 0) y = -1
        end if
        n = n + 1
        if (n > size(vix)) error stop 'at most 20000 rows'
        date(n) = fields(cd)(1:10)
        vix(n) = x
        vvix(n) = y
    end do
    close(u)
    write(output_unit, '(a,i0,a,a,a,a)') 'rows ', n, ', ', date(1), ' to ', date(n)
    allocate(day(n))
    do i = 1, n
        day(i) = day_number(date(i))
    end do
    call calendar()
    write(output_unit, '(a)') ''
    call buckets()
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'cev,sampling,period,steps,gamma,gamma_lo,gamma_hi,kappa,theta_vol,sigma,' &
        //'vol_log_vix_ratio_40_over_15'
    call fit_period('all', '0000', '9999', .false.)
    call fit_period('1990-2007', '1990', '2007', .false.)
    call fit_period('2008-2019', '2008', '2019', .false.)
    call fit_period('2020-', '2020', '9999', .false.)
    call fit_period('all', '0000', '9999', .true.)
    call fit_period('1990-2007', '1990', '2007', .true.)
    call fit_period('2008-2019', '2008', '2019', .true.)
    call fit_period('2020-', '2020', '9999', .true.)
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'displaced,sampling,period,steps,c,c_lo,c_hi,kappa,median_level,sigma,' &
        //'half_life_days,loglik_gain_over_c0'
    call fit_displaced('all', '0000', '9999', .false.)
    call fit_displaced('1990-2007', '1990', '2007', .false.)
    call fit_displaced('2008-2019', '2008', '2019', .false.)
    call fit_displaced('2020-', '2020', '9999', .false.)
    call fit_displaced('all', '0000', '9999', .true.)
    call fit_displaced('1990-2007', '1990', '2007', .true.)
    call fit_displaced('2008-2019', '2008', '2019', .true.)
    call fit_displaced('2020-', '2020', '9999', .true.)
    call displaced_buckets()
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'nig,sampling,period,steps,c,c_lo,c_hi,kappa,c_plus_exp_mu,sigma,alpha,beta,' &
        //'alpha_minus_beta,step_alpha_delta,loglik_gain_over_gaussian'
    call fit_nig('all', '0000', '9999', .false.)
    call fit_nig('1990-2007', '1990', '2007', .false.)
    call fit_nig('2008-2019', '2008', '2019', .false.)
    call fit_nig('2020-', '2020', '9999', .false.)
    call fit_nig('all', '0000', '9999', .true.)
    call fit_nig('1990-2007', '1990', '2007', .true.)
    call fit_nig('2008-2019', '2008', '2019', .true.)
    call fit_nig('2020-', '2020', '9999', .true.)
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'nig_level,sampling,period,steps,c,kappa,alpha,r0,r1,skew_vix12,skew_vix20,skew_vix40,' &
        //'lr_against_constant_skew'
    call fit_nig_level('all', '0000', '9999', .false.)
    call fit_nig_level('1990-2007', '1990', '2007', .false.)
    call fit_nig_level('2008-2019', '2008', '2019', .false.)
    call fit_nig_level('2020-', '2020', '9999', .false.)
    call fit_nig_level('all', '0000', '9999', .true.)
    call fit_nig_level('1990-2007', '1990', '2007', .true.)
    call fit_nig_level('2008-2019', '2008', '2019', .true.)
    call fit_nig_level('2020-', '2020', '9999', .true.)
contains
    ! Days since 1970-01-01 (proleptic Gregorian).
    pure integer function day_number(d) result(z)
        character(*), intent(in) :: d
        integer :: y, m, dd, era, yoe, doy, doe

        read(d(1:4), *) y
        read(d(6:7), *) m
        read(d(9:10), *) dd
        if (m <= 2) y = y - 1
        era = merge(y, y - 399, y >= 0)/400
        yoe = y - era*400
        doy = (153*(m + merge(-3, 9, m > 2)) + 2)/5 + dd - 1
        doe = yoe*365 + yoe/4 - yoe/100 + doy
        z = era*146097 + doe - 719468
    end function day_number

    ! Monday = 0, ..., Sunday = 6.
    pure integer function weekday(z)
        integer, intent(in) :: z

        weekday = modulo(z + 3, 7)
    end function weekday

    subroutine calendar()
        character(len=3), parameter :: names(5) = ['Mon', 'Tue', 'Wed', 'Thu', 'Fri']
        real(dp) :: s1(8), s2(8), c(8), r, lv(n), dev, l1(5), l2(5), lc(5)
        integer :: k, gap, nxt, wd, j

        s1 = 0
        s2 = 0
        c = 0
        do i = 2, n
            r = 100*log(vix(i)/vix(i-1))
            gap = day(i) - day(i-1)
            wd = weekday(day(i))
            k = 0
            if (gap >= 4) then
                k = 7                                         ! over a 3-day weekend
            else if (wd <= 4 .and. ((wd == 0 .and. gap == 3) .or. (wd > 0 .and. gap == 1))) then
                k = wd + 1
                if (i < n) then
                    nxt = day(i+1) - day(i)
                    if (nxt >= 4) k = 6                       ! the day before one
                end if
            end if
            if (k == 0) cycle
            s1(k) = s1(k) + r
            s2(k) = s2(k) + r*r
            c(k) = c(k) + 1
        end do
        write(output_unit, '(a)') 'calendar,days,count,mean_change_pct,t'
        do k = 1, 7
            if (c(k) < 3) cycle
            write(output_unit, '(a,a,",",i0,2(",",f0.3))') 'calendar,', trim(merge(names(min(k, 5)) // '      ', &
                merge('pre_long ', 'over_long', k == 6), k <= 5)), nint(c(k)), s1(k)/c(k), &
                s1(k)/c(k)/sqrt(max(s2(k)/c(k) - (s1(k)/c(k))**2, 1.0e-300_dp)/c(k))
        end do
        lv = log(vix(:n))
        l1 = 0
        l2 = 0
        lc = 0
        do i = 11, n - 10
            wd = weekday(day(i))
            if (wd > 4) cycle
            dev = 100*(lv(i) - sum(lv(i-10:i+10))/21)
            l1(wd+1) = l1(wd+1) + dev
            l2(wd+1) = l2(wd+1) + dev*dev
            lc(wd+1) = lc(wd+1) + 1
        end do
        write(output_unit, '(a)') 'level,weekday,count,mean_vs_centered_21d_pct,t'
        do j = 1, 5
            write(output_unit, '(a,a,",",i0,2(",",f0.3))') 'level,', names(j), nint(lc(j)), l1(j)/lc(j), &
                l1(j)/lc(j)/sqrt(max(l2(j)/lc(j) - (l1(j)/lc(j))**2, 1.0e-300_dp)/lc(j))
        end do
    end subroutine calendar

    subroutine buckets()
        real(dp) :: s(7), c(7), sv(7), cvn(7), r, sw(7), cw(7)
        integer :: b, prev

        s = 0
        c = 0
        sv = 0
        cvn = 0
        do i = 1, n - 1
            r = log(vix(i+1)/vix(i))
            do b = 1, 7
                if (vix(i) >= edges(b) .and. vix(i) < edges(b+1)) then
                    s(b) = s(b) + r*r
                    c(b) = c(b) + 1
                    if (vvix(i) > 0) then
                        sv(b) = sv(b) + vvix(i)
                        cvn(b) = cvn(b) + 1
                    end if
                end if
            end do
        end do
        ! Wednesday to the next Wednesday, seven days on.
        sw = 0
        cw = 0
        prev = 0
        do i = 1, n
            if (weekday(day(i)) /= 2) cycle
            if (prev > 0) then
                if (day(i) - day(prev) == 7) then
                    r = log(vix(i)/vix(prev))
                    do b = 1, 7
                        if (vix(prev) >= edges(b) .and. vix(prev) < edges(b+1)) then
                            sw(b) = sw(b) + r*r
                            cw(b) = cw(b) + 1
                        end if
                    end do
                end if
            end if
            prev = i
        end do
        write(output_unit, '(a)') 'bucket,vix_lo,vix_hi,days,vol_log_vix_daily,weeks,vol_log_vix_weekly,mean_vvix'
        do b = 1, 7
            if (c(b) < 2) cycle
            write(output_unit, '(a,2(",",f0.1),",",i0,",",f0.4,",",i0,",",f0.4,",",f0.2)') 'bucket', edges(b), &
                min(edges(b+1), 999.0_dp), nint(c(b)), sqrt(252*s(b)/c(b)), nint(cw(b)), &
                sqrt(52*sw(b)/max(cw(b), 1.0_dp)), merge(sv(b)/max(cvn(b), 1.0_dp), -1.0_dp, cvn(b) > 0)
        end do
    end subroutine buckets

    ! A fit on the rows whose year lies in [y0, y1], every day or Wednesdays only.
    subroutine fit_period(name, y0, y1, wednesdays)
        character(*), intent(in) :: name, y0, y1
        logical, intent(in) :: wednesdays
        type(cev_fit_result) :: f
        real(dp), allocatable :: v(:)
        integer :: i0, i1

        i0 = 0
        i1 = 0
        do i = 1, n
            if (date(i)(1:4) >= y0 .and. date(i)(1:4) <= y1) then
                if (i0 == 0) i0 = i
                i1 = i
            end if
        end do
        if (i0 == 0 .or. i1 - i0 < 20) return
        if (wednesdays) then
            v = pack((vix(i0:i1)/100)**2, [(weekday(day(i)) == 2, i = i0, i1)])
            f = cev_fit(v, 1.0_dp/52)
        else
            v = (vix(i0:i1)/100)**2
            f = cev_fit(v, 1.0_dp/252)
        end if
        write(output_unit, '(a,",",a,",",a,",",i0,7(",",f0.4))') 'cev', trim(merge('wednesday', 'daily    ', &
            wednesdays)), name, f%n, f%gamma, f%gamma_lo, f%gamma_hi, f%kappa, 100*sqrt(max(f%theta, 0.0_dp)), &
            f%sigma, (40.0_dp/15)**(2*f%gamma - 2)
    end subroutine fit_period

    ! Rows whose year lies in [y0, y1], every day or Wednesdays only.
    subroutine period_rows(y0, y1, wednesdays, v)
        character(*), intent(in) :: y0, y1
        logical, intent(in) :: wednesdays
        real(dp), allocatable, intent(out) :: v(:)
        logical :: keep(n)

        do i = 1, n
            keep(i) = date(i)(1:4) >= y0 .and. date(i)(1:4) <= y1
            if (wednesdays) keep(i) = keep(i) .and. weekday(day(i)) == 2
        end do
        v = pack(vix(:n), keep)
    end subroutine period_rows

    subroutine fit_displaced(name, y0, y1, wednesdays)
        character(*), intent(in) :: name, y0, y1
        logical, intent(in) :: wednesdays
        type(displaced_fit_result) :: f
        real(dp), allocatable :: v(:)
        real(dp) :: dt

        call period_rows(y0, y1, wednesdays, v)
        if (size(v) < 20) return
        dt = merge(1.0_dp/52, 1.0_dp/252, wednesdays)
        f = displaced_fit(v, dt)
        write(output_unit, '(a,",",a,",",a,",",i0,8(",",f0.4))') 'displaced', trim(merge('wednesday', &
            'daily    ', wednesdays)), name, f%n, f%c, f%c_lo, f%c_hi, f%kappa, f%c + exp(f%mu), f%sigma, &
            365*log(2.0_dp)/f%kappa, f%loglik - f%loglik_c0
    end subroutine fit_displaced

    subroutine fit_nig(name, y0, y1, wednesdays)
        character(*), intent(in) :: name, y0, y1
        logical, intent(in) :: wednesdays
        type(nig_fit_result) :: f
        real(dp), allocatable :: v(:)

        call period_rows(y0, y1, wednesdays, v)
        if (size(v) < 30) return
        f = nig_fit(v, merge(1.0_dp/52, 1.0_dp/252, wednesdays))
        write(output_unit, '(a,",",a,",",a,",",i0,11(",",f0.4))') 'nig', trim(merge('wednesday', &
            'daily    ', wednesdays)), name, f%n, f%c, f%c_lo, f%c_hi, f%kappa, f%c + exp(f%mu), f%sigma, &
            f%alpha, f%beta, f%alpha - f%beta, f%step_alpha_delta, f%loglik - f%loglik_gauss
    end subroutine fit_nig

    subroutine fit_nig_level(name, y0, y1, wednesdays)
        character(*), intent(in) :: name, y0, y1
        logical, intent(in) :: wednesdays
        type(nig_level_fit_result) :: f
        real(dp), allocatable :: v(:)
        real(dp) :: sk(3)

        call period_rows(y0, y1, wednesdays, v)
        if (size(v) < 30) return
        f = nig_level_fit(v, merge(1.0_dp/52, 1.0_dp/252, wednesdays))
        if (f%status /= 0) return
        sk = nig_level_skewness(f%model, [12.0_dp, 20.0_dp, 40.0_dp])
        write(output_unit, '(a,",",a,",",a,",",i0,9(",",f0.4))') 'nig_level', trim(merge('wednesday', &
            'daily    ', wednesdays)), name, f%n, f%model%c, f%model%kappa, f%model%alpha, f%model%r0, &
            f%model%r1, sk, 2*(f%loglik - f%loglik_constant)
    end subroutine fit_nig_level

    ! Weekly volatility of log(VIX - c) by VIX level, c from the weekly fit.
    subroutine displaced_buckets()
        type(displaced_fit_result) :: f
        real(dp), allocatable :: v(:)
        real(dp) :: s(7), c(7), r
        integer :: b, k

        call period_rows('0000', '9999', .true., v)
        f = displaced_fit(v, 1.0_dp/52)
        s = 0
        c = 0
        do k = 2, size(v)
            r = log((v(k) - f%c)/(v(k-1) - f%c))
            do b = 1, 7
                if (v(k-1) >= edges(b) .and. v(k-1) < edges(b+1)) then
                    s(b) = s(b) + r*r
                    c(b) = c(b) + 1
                end if
            end do
        end do
        write(output_unit, '(a)') ''
        write(output_unit, '(a,f0.2)') 'weekly volatility of log(VIX - c) by VIX level, c = ', f%c
        write(output_unit, '(a)') 'displaced_bucket,vix_lo,vix_hi,weeks,vol_log_vix_minus_c'
        do b = 1, 7
            if (c(b) < 2) cycle
            write(output_unit, '(a,2(",",f0.1),",",i0,",",f0.4)') 'displaced_bucket', edges(b), &
                min(edges(b+1), 999.0_dp), nint(c(b)), sqrt(52*s(b)/c(b))
        end do
    end subroutine displaced_buckets

    subroutine split(text, out, count)
        character(*), intent(in) :: text
        character(len=64), intent(out) :: out(:)
        integer, intent(out) :: count
        integer :: p, q, l

        count = 0
        out = ''
        p = 1
        l = len_trim(text)
        if (l > 0) then
            if (text(l:l) == achar(13)) l = len_trim(text(:l-1))      ! CRLF files
        end if
        do while (p <= l + 1 .and. count < size(out))
            q = index(text(p:l), ',')
            count = count + 1
            if (q == 0) then
                out(count) = adjustl(text(p:l))
                exit
            end if
            out(count) = adjustl(text(p:p+q-2))
            p = p + q
        end do
    end subroutine split
end program vix_elasticity

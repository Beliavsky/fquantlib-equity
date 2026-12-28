! Cointegration of related commodities: the soybean crush (soybeans, meal,
! oil) and the crack spread (crude oil, heating oil, gasoline), with the
! tests of qf_coint.
!
! usage: commodity_coint --system crush|crack-hu|crack-xb [--dir DIR] [--start YYYY-MM-DD]
!            [--end YYYY-MM-DD] [--daily] [--reps R] [--pmax P] [--kmax K] [--no-seasonal]
!            [--rolling Y] [--seed S]
!
! Data: the daily panels DIR/ROOT_daily.txt from tools/futures_panel.py
! (default DIR c:/data/futures_panels): crush S, SM, BO; crack-hu CL, HO, HU
! (unleaded gasoline, to 2006); crack-xb CL, HO, XB (RBOB, from 2005). On
! each common date the input (S or CL) is its 2nd nearby contract; each
! output is the earliest of its first three contracts delivering in the
! input's delivery month or later (within 1.5 months), e.g. December meal
! and oil against November soybeans. Weekly data (the default) keep each
! week's last common date.
!
! Units, converted to the margin's: crush in $/bushel, soybeans S/100
! (cents/bu), meal 0.022 SM ($/short ton: 44 lb of meal per bushel), oil
! 0.11 BO (cents/lb: 11 lb of oil); crack in $/barrel, crude CL, heating oil
! and gasoline 0.42 x (cents/gal). The known-ratio margins are
!   board crush  = meal + oil - soybeans                    ($/bu)
!   3-2-1 crack  = (heating oil + 2 gasoline)/3 - crude     ($/bbl)
! and the gross processing ratio log(output value) - log(input value).
!
! Deterministic terms: a constant and, unless --no-seasonal, centered
! dummies for the input's delivery month (the curves are seasonal by
! delivery month).
!
! Prints:
! 1. ADF tests of each log price (BIC lags up to P, default
!    12 (T/100)^(1/4));
! 2. ADF tests of the dollar margin and the gross processing ratio, with
!    the half-life implied by the ADF coefficient; also the oil share of the
!    product value (crush), or the heating-oil and gasoline cracks in
!    dollars and logs and the gasoline - heating oil spread (crack);
! 3. Engle-Granger: the input's log price (and its dollar price) on the
!    outputs';
! 4. Johansen trace and maximum-eigenvalue tests in log and dollar prices
!    (constant restricted to the cointegration space, seasonal dummies
!    unrestricted, VAR lag by BIC up to K, default 8), the first
!    cointegrating vector normalized on the input, the loadings alpha with
!    OLS t statistics from the error-correction regressions, and, in
!    dollars, the LR test of the physical vector (-1, 1, 1) or
!    (-1, 1/3, 2/3);
! 5. with --rolling Y, the ADF and Johansen trace statistics in windows of
!    Y years starting each January.
! All p-values come from R (default 1000) simulations of random walks at the
! sample size, with the same deterministic terms and lags.
program commodity_coint
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_dates, only: iso_day
    use qf_coint
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none

    character(len=512) :: dir, arg, sys
    character(len=10) :: dstart, dend
    character(len=4) :: root(3), lname(3)
    real(dp) :: conv(3)
    type(s97_panel) :: pn(3)
    integer :: na, i, reps, pmax_opt, kmax, iseed, nt
    real(dp) :: roll_years
    logical :: weekly, seasonal, ok
    ! the sample
    character(len=10), allocatable :: dates(:)
    real(dp), allocatable :: v(:, :), lv(:, :), tyear(:)
    integer, allocatable :: dmon(:)
    real(dp) :: wvec(3)              ! margin weights on the dollar legs
    character(len=12) :: mname_

    na = command_argument_count()
    sys = ''
    dir = 'c:/data/futures_panels'
    dstart = '0000-00-00'
    dend = '9999-99-99'
    weekly = .true.
    seasonal = .true.
    reps = 1000
    pmax_opt = -1
    kmax = 8
    roll_years = 0
    iseed = 1
    i = 1
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--daily')
            weekly = .false.
            i = i + 1
            cycle
        case ('--no-seasonal')
            seasonal = .false.
            i = i + 1
            cycle
        case ('--system')
            call get_command_argument(i + 1, sys)
        case ('--dir')
            call get_command_argument(i + 1, dir)
        case ('--start')
            call get_command_argument(i + 1, dstart)
        case ('--end')
            call get_command_argument(i + 1, dend)
        case ('--reps')
            call get_command_argument(i + 1, arg)
            read(arg, *) reps
        case ('--pmax')
            call get_command_argument(i + 1, arg)
            read(arg, *) pmax_opt
        case ('--kmax')
            call get_command_argument(i + 1, arg)
            read(arg, *) kmax
        case ('--rolling')
            call get_command_argument(i + 1, arg)
            read(arg, *) roll_years
        case ('--seed')
            call get_command_argument(i + 1, arg)
            read(arg, *) iseed
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    select case (trim(sys))
    case ('crush')
        root = ['s   ', 'sm  ', 'bo  ']
        lname = ['S   ', 'SM  ', 'BO  ']
        conv = [0.01_dp, 0.022_dp, 0.11_dp]
        wvec = [-1.0_dp, 1.0_dp, 1.0_dp]
        mname_ = 'board crush'
    case ('crack-hu', 'crack-xb')
        root = ['cl  ', 'ho  ', merge('hu  ', 'xb  ', sys == 'crack-hu')]
        lname = ['CL  ', 'HO  ', merge('HU  ', 'XB  ', sys == 'crack-hu')]
        conv = [1.0_dp, 0.42_dp, 0.42_dp]
        wvec = [-1.0_dp, 1.0_dp/3, 2.0_dp/3]
        mname_ = '3-2-1 crack'
    case default
        write(error_unit, '(a)') 'usage: commodity_coint --system crush|crack-hu|crack-xb [--dir DIR] [--start D] ' &
            //'[--end D] [--daily] [--reps R] [--pmax P] [--kmax K] [--no-seasonal] [--rolling Y] [--seed S]'
        error stop 1
    end select
    do i = 1, 3
        call s97_read_panel(trim(dir)//'/'//trim(root(i))//'_daily.txt', pn(i), ok)
        if (.not. ok) then
            write(error_unit, '(2a)') 'cannot read ', trim(dir)//'/'//trim(root(i))//'_daily.txt'
            error stop 1
        end if
    end do
    call coint_seed(iseed)
    call build_sample()
    nt = size(dates)
    if (nt < 60) error stop 'too few observations'
    write(output_unit, '(5a)') 'system ', trim(sys), ': ', trim(mname_), ' (legs '//trim(lname(1))//', ' &
        //trim(lname(2))//', '//trim(lname(3))//')'
    write(output_unit, '(a,i0,5a,l1)') 'observations ', nt, merge(' weeks ', ' days  ', weekly), dates(1), ' to ', &
        dates(nt), ';  delivery-month dummies ', seasonal
    call full_report(1, nt, .true.)
    if (roll_years > 0) call rolling()

contains

    ! the matched sample: dates, dollar values v(t, leg), logs, the input's
    ! delivery month
    subroutine build_sample()
        integer :: ia(3), t, j, jbest, nmax, m, wk, wprev, kk
        real(dp) :: target, td, best
        character(len=10) :: d0
        character(len=10), allocatable :: ds(:)
        real(dp), allocatable :: vv(:, :), ty(:)
        integer, allocatable :: dm(:)
        logical :: good

        nmax = pn(1)%n
        allocate(ds(nmax), vv(nmax, 3), ty(nmax), dm(nmax))
        m = 0
        ia = 1
        do t = 1, pn(1)%n
            d0 = pn(1)%date(t)
            if (d0 < dstart .or. d0 > dend) cycle
            ! align the other panels
            good = .true.
            do j = 2, 3
                do while (ia(j) < pn(j)%n .and. pn(j)%date(ia(j)) < d0)
                    ia(j) = ia(j) + 1
                end do
                if (pn(j)%date(ia(j)) /= d0) good = .false.
            end do
            if (.not. good) cycle
            if (pn(1)%m < 2) cycle
            if (ieee_is_nan(pn(1)%y(t, 2))) cycle
            target = pn(1)%tdel(t, 2)
            m = m + 1
            vv(m, 1) = conv(1)*exp(pn(1)%y(t, 2))
            do j = 2, 3
                best = huge(1.0_dp)
                jbest = 0
                do kk = 1, min(3, pn(j)%m)
                    if (ieee_is_nan(pn(j)%y(ia(j), kk))) cycle
                    td = pn(j)%tdel(ia(j), kk)
                    if (td >= target - 0.01_dp .and. td - target < 0.13_dp .and. td < best) then
                        best = td
                        jbest = kk
                    end if
                end do
                if (jbest == 0) then
                    good = .false.
                    exit
                end if
                vv(m, j) = conv(j)*exp(pn(j)%y(ia(j), jbest))
            end do
            if (.not. good) then
                m = m - 1
                cycle
            end if
            ds(m) = d0
            ty(m) = pn(1)%t(t)
            dm(m) = min(12, max(1, int(modulo(target, 1.0_dp)*12) + 1))
        end do
        ! weekly: keep each week's last date (weeks Monday to Sunday)
        if (weekly) then
            j = 0
            do t = 1, m
                wk = (iso_day(ds(t)) - 1)/7
                if (t < m) then
                    wprev = (iso_day(ds(t + 1)) - 1)/7
                    if (wprev == wk) cycle
                end if
                j = j + 1
                ds(j) = ds(t)
                vv(j, :) = vv(t, :)
                ty(j) = ty(t)
                dm(j) = dm(t)
            end do
            m = j
        end if
        dates = ds(1:m)
        v = vv(1:m, :)
        lv = log(v)
        tyear = ty(1:m)
        dmon = dm(1:m)
    end subroutine build_sample

    ! centered delivery-month dummies (months present, one dropped) for
    ! observations lo..hi, with or without a constant column first
    function dummies(lo, hi, const) result(d)
        integer, intent(in) :: lo, hi
        logical, intent(in) :: const
        real(dp), allocatable :: d(:, :)
        integer :: present_(12), m, j, c, n
        logical :: have(12)

        n = hi - lo + 1
        have = .false.
        do j = lo, hi
            have(dmon(j)) = .true.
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
            c = max(c - 1, 0)            ! drop the last present month
        end if
        allocate(d(n, c + merge(1, 0, const)))
        j = 0
        if (const) then
            d(:, 1) = 1
            j = 1
        end if
        do m = 1, c
            d(:, j + m) = merge(1.0_dp, 0.0_dp, dmon(lo:hi) == present_(m))
            d(:, j + m) = d(:, j + m) - sum(d(:, j + m))/n
        end do
    end function dummies

    integer function pmax_for(n) result(p)
        integer, intent(in) :: n
        p = pmax_opt
        if (p < 0) p = int(12*(n/100.0_dp)**0.25_dp)
    end function pmax_for

    subroutine full_report(lo, hi, verbose)
        integer, intent(in) :: lo, hi
        logical, intent(in) :: verbose
        real(dp), allocatable :: d(:, :), dn(:, :), sim(:), sim2(:), y(:), ym(:, :)
        type(adf_result) :: r
        type(johansen_result) :: jr
        real(dp) :: marg(hi - lo + 1), ratio(hi - lo + 1), b(64), hl, lr, br(4), h(4, 2)
        integer :: n, j, k, df, form
        logical :: okk
        character(len=24) :: lab

        n = hi - lo + 1
        d = dummies(lo, hi, .true.)
        dn = dummies(lo, hi, .false.)
        allocate(sim(reps), sim2(reps))
        ! 1. unit roots of the log prices
        write(output_unit, '(a,i0,a)') '1. ADF, log prices (constant + ', size(d, 2) - 1, &
            ' delivery-month dummies); p-values simulated'
        write(output_unit, '(a)') '   leg        t   lags     p'
        do j = 1, 3
            y = lv(lo:hi, j)
            call coint_adf(y, d, pmax_for(n), r)
            call coint_adf_sim(n, d, r%p, reps, sim)
            write(output_unit, '(3x,a4,f9.3,i6,f8.3)') lname(j), r%t, r%p, coint_left_p(r%t, sim)
        end do
        ! 2. known-ratio margins
        marg = matmul(v(lo:hi, :), wvec)
        ratio = log(matmul(v(lo:hi, 2:3), wvec(2:3))) - lv(lo:hi, 1)
        write(output_unit, '(3a)') '2. known-ratio margins: ', trim(mname_), &
            ' in dollars and the gross processing ratio log(outputs/input)'
        write(output_unit, '(a)') '   series                     mean      s.d.       min       max        t   lags' &
            //'     p   half-life (weeks)'
        do form = 1, merge(3, 7, sys == 'crush')
            select case (form)
            case (1)
                y = marg
                lab = trim(mname_)//' ($)'
            case (2)
                y = ratio
                lab = 'log(outputs/input)'
            case (3)
                if (sys == 'crush') then
                    y = v(lo:hi, 3)/(v(lo:hi, 2) + v(lo:hi, 3))
                    lab = 'oil share of value'
                else
                    y = v(lo:hi, 2) - v(lo:hi, 1)
                    lab = 'HO crack ($)'
                end if
            case (4)
                y = v(lo:hi, 3) - v(lo:hi, 1)
                lab = trim(lname(3))//' crack ($)'
            case (5)
                y = lv(lo:hi, 2) - lv(lo:hi, 1)
                lab = 'log(HO/CL)'
            case (6)
                y = lv(lo:hi, 3) - lv(lo:hi, 1)
                lab = 'log('//trim(lname(3))//'/CL)'
            case (7)
                y = v(lo:hi, 3) - v(lo:hi, 2)
                lab = trim(lname(3))//' - HO ($)'
            end select
            call coint_adf(y, d, pmax_for(n), r)
            call coint_adf_sim(n, d, r%p, reps, sim)
            hl = -1
            if (r%a < 0 .and. r%a > -1) hl = log(0.5_dp)/log(1 + r%a)
            if (.not. weekly .and. hl > 0) hl = hl/5
            write(output_unit, '(3x,a24,4f10.3,f9.3,i6,f8.3,f12.1)') lab, sum(y)/n, sqrt(sum((y - sum(y)/n)**2)/n), &
                minval(y), maxval(y), r%t, r%p, coint_left_p(r%t, sim), hl
        end do
        if (.not. verbose) return
        ! 3. Engle-Granger
        write(output_unit, '(a)') '3. Engle-Granger: input on the outputs (constant and dummies); residual ADF'
        write(output_unit, '(a)') '   prices        coef '//trim(lname(2))//'  coef '//trim(lname(3))//'       t   lags     p'
        do form = 1, 2
            if (form == 1) then
                ym = lv(lo:hi, :)
                lab = 'log'
            else
                ym = v(lo:hi, :)
                lab = 'dollar'
            end if
            call coint_eg(ym, d, pmax_for(n), b(1:size(d, 2) + 2), r)
            call coint_eg_sim(n, 3, d, r%p, reps, sim)
            write(output_unit, '(3x,a8,2f12.4,f9.3,i6,f8.3)') lab, b(size(d, 2) + 1:size(d, 2) + 2), r%t, r%p, &
                coint_left_p(r%t, sim)
        end do
        ! 4. Johansen
        do form = 1, 2
            if (form == 1) then
                ym = lv(lo:hi, :)
                lab = 'log prices'
            else
                ym = v(lo:hi, :)
                lab = 'dollar prices'
            end if
            k = coint_var_bic(ym, kmax, dn)
            call coint_johansen(ym, k, dn, jr)
            write(output_unit, '(3a,i0,a)') '4. Johansen, ', trim(lab), ' (VAR lag ', k, &
                ' by BIC; constant restricted; dummies unrestricted)'
            write(output_unit, '(a,3f8.4)') '   eigenvalues', jr%lambda
            write(output_unit, '(a)') '   r     trace   95% sim      p     max-eig   95% sim      p'
            do j = 0, 2
                call coint_johansen_sim(jr%nobs + k, 3 - j, k, dn, reps, sim, sim2)
                write(output_unit, '(3x,i1,2(f10.2,f10.2,f7.3,2x))') j, jr%trace(j + 1), coint_quantile(sim, 0.95_dp), &
                    coint_right_p(jr%trace(j + 1), sim), jr%maxeig(j + 1), coint_quantile(sim2, 0.95_dp), &
                    coint_right_p(jr%maxeig(j + 1), sim2)
            end do
            br = jr%beta(:, 1)/(-jr%beta(1, 1))
            write(output_unit, '(3a,3f10.4,a,f10.4)') '   first vector (', trim(lname(1)), ' = -1):', br(1:3), &
                '   constant', br(4)
            call ecm_alpha(ym, k, dn, br)
            if (form == 2) then
                h = 0
                h(1:3, 1) = wvec
                h(4, 2) = 1
                call coint_johansen_lr(ym, k, dn, h, lr, df, br, okk)
                write(output_unit, '(a,3f8.4,a,f9.2,a,i0,a,f8.4)') '   LR test of the physical vector', wvec, &
                    ' (rank 1):', lr, ', df ', df, ', p ', coint_chi2_p(lr, df)
            end if
        end do
    end subroutine full_report

    ! error-correction loadings: dy_i on the lagged relation br' (y, 1), k-1
    ! lagged differences and the dummies; OLS t statistics
    subroutine ecm_alpha(y, k, d, br)
        real(dp), intent(in) :: y(:, :), d(:, :), br(4)
        integer, intent(in) :: k
        real(dp), allocatable :: x(:, :), dy(:), e(:), b(:), se(:)
        integer :: nt_, t, i, j, m, nx
        logical :: okk

        nt_ = size(y, 1)
        m = nt_ - k
        nx = 1 + 3*(k - 1) + size(d, 2) + 1
        allocate(x(m, nx), dy(m), e(m), b(nx), se(nx))
        write(output_unit, '(a)', advance='no') '   loadings alpha (t):'
        do i = 1, 3
            do t = k + 1, nt_
                j = t - k
                dy(j) = y(t, i) - y(t - 1, i)
                x(j, 1) = dot_product(br(1:3), y(t - 1, :)) + br(4)
                x(j, 2) = 1
                do m = 1, k - 1
                    x(j, 2 + (m - 1)*3 + 1:2 + m*3) = y(t - m, :) - y(t - m - 1, :)
                end do
                if (size(d, 2) > 0) x(j, 3 + 3*(k - 1):) = d(t, :)
            end do
            m = nt_ - k
            call coint_ols(x, dy, b, e, se, okk)
            write(output_unit, '(1x,a,f9.4,a,f6.2,a)', advance='no') trim(lname(i)), b(1), ' (', b(1)/se(1), ')'
        end do
        write(output_unit, '(a)') ''
    end subroutine ecm_alpha

    ! windows of roll_years starting each January
    subroutine rolling()
        integer :: y0, y1, lo, hi, n, k, nw
        real(dp), allocatable :: d(:, :), dn(:, :), sim(:), sim2(:), y(:), ym(:, :)
        real(dp) :: cv_m, cv_r, cv_j, marg(size(dates)), ratio(size(dates)), hl
        type(adf_result) :: r1, r2
        type(johansen_result) :: jr
        integer :: nref

        marg = matmul(v, wvec)
        ratio = log(matmul(v(:, 2:3), wvec(2:3))) - lv(:, 1)
        ! critical values from one simulation at a typical window length
        nref = nint(roll_years*merge(52.0_dp, 252.0_dp, weekly))
        allocate(sim(reps), sim2(reps))
        write(output_unit, '(a,f5.1,a)') '5. rolling windows of ', roll_years, ' years (5% critical values ' &
            //'simulated at the typical window length, lag 1 for ADF, VAR lag 2)'
        write(output_unit, '(a)') '   window                n   margin t  ratio t  half-life   trace(0) logs  ' &
            //'trace(0) dollars'
        y0 = int(tyear(1)) + 1
        if (tyear(1) - int(tyear(1)) < 0.02_dp) y0 = int(tyear(1))
        nw = 0
        do
            y1 = y0 + nint(roll_years)
            lo = 0
            hi = 0
            do k = 1, size(dates)
                if (tyear(k) >= y0 .and. lo == 0) lo = k
                if (tyear(k) < y1) hi = k
            end do
            if (lo == 0 .or. tyear(size(dates)) < y1 - 0.05_dp) exit
            n = hi - lo + 1
            d = dummies(lo, hi, .true.)
            dn = dummies(lo, hi, .false.)
            if (nw == 0) then
                call coint_adf_sim(nref, d(1:min(nref, n), :), 1, reps, sim)
                cv_m = coint_quantile(sim, 0.05_dp)
                call coint_johansen_sim(nref, 3, 2, dn(1:min(nref, n), :), reps, sim, sim2)
                cv_j = coint_quantile(sim, 0.95_dp)
                write(output_unit, '(a,f8.3,a,f8.2)') '   5% critical values: ADF', cv_m, ', trace(0)', cv_j
            end if
            nw = nw + 1
            y = marg(lo:hi)
            call coint_adf(y, d, 1, r1, pfix=1)
            y = ratio(lo:hi)
            call coint_adf(y, d, 1, r2, pfix=1)
            hl = -1
            if (r1%a < 0 .and. r1%a > -1) hl = log(0.5_dp)/log(1 + r1%a)
            write(output_unit, '(3x,i4,a,i4,i9,2(f9.2,a1),f11.1)', advance='no') y0, '-', y1 - 1, n, r1%t, &
                merge('*', ' ', r1%t < cv_m), r2%t, merge('*', ' ', r2%t < cv_m), hl
            ym = lv(lo:hi, :)
            call coint_johansen(ym, 2, dn, jr)
            write(output_unit, '(f15.2,a1)', advance='no') jr%trace(1), merge('*', ' ', jr%trace(1) > cv_j)
            ym = v(lo:hi, :)
            call coint_johansen(ym, 2, dn, jr)
            write(output_unit, '(f17.2,a1)') jr%trace(1), merge('*', ' ', jr%trace(1) > cv_j)
            y0 = y0 + 1
        end do
        cv_r = cv_m
        if (cv_r > 0) write(output_unit, '(a)') ''
        write(output_unit, '(a)') '   * rejects the null (no cointegration / unit root) at 5%'
    end subroutine rolling

end program commodity_coint

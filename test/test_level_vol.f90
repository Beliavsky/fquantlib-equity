program test_level_vol
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel
    use qf_level_vol
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    logical :: pass

    pass = .true.
    call check_build()
    call check_recovery()
    call check_recovery_garch()
    call check_recovery_calendar()
    call check_recovery_delivery()
    if (.not. pass) then
        print '(a)', 'test_level_vol: FAILED'
        error stop 1
    end if
    print '(a)', 'test_level_vol: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what

        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    real(dp) function normal()
        real(dp), save :: spare
        logical, save :: have = .false.
        real(dp) :: u1, u2, r

        if (have) then
            normal = spare
            have = .false.
            return
        end if
        call random_number(u1)
        call random_number(u2)
        u1 = max(u1, 1.0e-300_dp)
        r = sqrt(-2*log(u1))
        normal = r*cos(6.283185307179586_dp*u2)
        spare = r*sin(6.283185307179586_dp*u2)
        have = .true.
    end function normal

    ! a small panel: rolls, a missing price and a contract near expiry are
    ! dropped; d, the slope and the EWMA variance match direct computation
    subroutine check_build()
        type(s97_panel) :: pn
        type(lv_data) :: dat
        real(dp) :: dref, sref, err, nanv, v, s0, r, eerr
        integer, parameter :: n = 200
        integer :: i, j, nexp, cnt, i0, doy(n), ecode(n), k, mo, ncal_bad, gap
        integer, parameter :: mlen(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]

        nanv = ieee_value(0.0_dp, ieee_quiet_nan)
        pn%n = n
        pn%m = 2
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, 2), pn%tdel(n, 2), pn%y(n, 2))
        pn%r = 0
        ! business days of 2001 (1 January was a Monday), with 1 June (a Friday) a holiday
        k = 0
        j = 0
        do while (k < n)
            j = j + 1
            if (modulo(j - 1, 7) >= 5) cycle
            if (j == 152) cycle                      ! 1 June 2001, a Friday
            k = k + 1
            doy(k) = j
        end do
        do i = 1, n
            k = doy(i)
            mo = 1
            do while (k > mlen(mo))
                k = k - mlen(mo)
                mo = mo + 1
            end do
            write(pn%date(i), '(a,i2.2,a,i2.2)') '2001-', mo, '-', k
            ecode(i) = 0
            if (i > 1) then
                gap = doy(i) - doy(i - 1)
                ecode(i) = merge(modulo(doy(i) - 1, 7) + 1, min(gap, 4) + 4, gap == 1)
            end if
            pn%t(i) = 2000 + (i - 1)*0.02_dp
            do j = 1, 2
                pn%tdel(i, j) = 2005.5_dp + j + merge(1.0_dp, 0.0_dp, i >= 120)     ! roll at date 120
                pn%tau(i, j) = pn%tdel(i, j) - pn%t(i)
                pn%y(i, j) = log(50.0_dp) + 0.1_dp*sin(0.7_dp*i + j) + 0.02_dp*cos(1.3_dp*i*j)
            end do
        end do
        pn%y(100, 2) = nanv
        pn%tau(150, 1) = 0.01_dp         ! near expiry: dropped with tau_min 0.02
        call lv_build(pn, [1, 2], 1.0_dp, 2, 1.5_dp, 0.02_dp, dat, 0.9_dp)
        ! dates from 76 (t >= 2001.5), minus the roll (120), the missing price (100 for column 2, and
        ! date 101 for both, since the previous day's slope is missing) and the near expiry (150, column 1)
        nexp = 0
        do i = 76, n
            do j = 1, 2
                if (i == 120 .or. i == 101) cycle
                if (j == 2 .and. i == 100) cycle
                if (j == 1 .and. i == 150) cycle
                nexp = nexp + 1
            end do
        end do
        ! d of the return at date 82 uses date 81: mean of front log prices over t in [t81 - 1, t81]
        i0 = 82
        dref = pn%y(i0 - 1, 1) - sum(pn%y(1:i0 - 1, 1), mask=pn%t(1:i0 - 1) >= pn%t(i0 - 1) - 1.0_dp - 1.0e-12_dp) &
            /count(pn%t(1:i0 - 1) >= pn%t(i0 - 1) - 1.0_dp - 1.0e-12_dp)
        sref = (pn%y(i0 - 1, 1) - pn%y(i0 - 1, 2))/(pn%tau(i0 - 1, 2) - pn%tau(i0 - 1, 1))
        err = 0
        do i = 1, dat%n
            if (abs(dat%t(i) - pn%t(i0)) < 1.0e-9_dp) err = max(err, abs(dat%d(i) - dref), abs(dat%slope(i) - sref))
        end do
        ! EWMA of column 2 entering date 130: valid returns are those not at 100, 101 (missing) or 120 (roll)
        v = -1
        s0 = 0
        cnt = 0
        do i = 2, 129
            if (i == 100 .or. i == 101 .or. i == 120) cycle
            r = pn%y(i, 2) - pn%y(i - 1, 2)
            if (v > 0) then
                v = 0.9_dp*v + 0.1_dp*r*r
            else
                s0 = s0 + r*r
                cnt = cnt + 1
                if (cnt == 60) v = s0/60
            end if
        end do
        eerr = huge(1.0_dp)
        do i = 1, dat%n
            if (abs(dat%t(i) - pn%t(130)) < 1.0e-9_dp .and. dat%tenor(i) == 2) &
                eerr = abs(dat%lew(i) + dat%lew_mean - log(v))
        end do
        ncal_bad = 0
        do k = 1, dat%n
            do i = 1, n
                if (abs(dat%t(k) - pn%t(i)) < 1.0e-9_dp .and. dat%cal(k) /= ecode(i)) ncal_bad = ncal_bad + 1
            end do
        end do
        print '(a,2i5,a,es10.2,a,es10.2,a,i0,a,i0,a,i0)', 'build: returns kept, expected', dat%n, nexp, &
            '; d and slope error', err, '; EWMA error', eerr, '; calendar codes wrong ', ncal_bad, ' (weekends ', &
            count(dat%cal == 7), ', holiday weekend ', count(dat%cal == 8), ')'
        call expect(dat%n == nexp .and. err < 1.0e-12_dp .and. eerr < 1.0e-12_dp .and. ncal_bad == 0 .and. &
            count(dat%cal == 8) > 0 .and. count(dat%cal == 7) > 0, 'panel to returns')
        call check_variants(dat)
        call check_other(dat)
        call check_range(pn)
    end subroutine check_build

    ! without usable bars the range EWMA is the close EWMA; with bars the
    ! proxy is the squared overnight return plus Garman-Klass
    subroutine check_range(pn)
        type(s97_panel), intent(in) :: pn
        type(lv_data) :: d1, d2
        real(dp), allocatable :: ohlc(:, :, :)
        real(dp) :: e1, qx, o, h, l, c, cp
        integer :: i, j, k, kk
        real(dp), parameter :: ln2 = 0.6931471805599453_dp

        allocate(ohlc(pn%n, pn%m, 4))
        ohlc = ieee_value(0.0_dp, ieee_quiet_nan)
        call lv_build(pn, [1, 2], 1.0_dp, 2, 1.5_dp, 0.02_dp, d1, 0.9_dp, ohlc=ohlc)
        e1 = maxval(abs(d1%lew_r - d1%lew))
        do i = 2, pn%n
            do j = 1, pn%m
                cp = exp(pn%y(i - 1, j))
                c = exp(pn%y(i, j))
                ohlc(i, j, 1) = cp*exp(0.002_dp*sin(1.0_dp*i + j))
                ohlc(i, j, 2) = max(ohlc(i, j, 1), c)*(1 + 0.01_dp*(1 + cos(0.3_dp*i)))
                ohlc(i, j, 3) = min(ohlc(i, j, 1), c)*(1 - 0.008_dp*(1 + sin(0.2_dp*i*j)))
                ohlc(i, j, 4) = c
            end do
        end do
        call lv_build(pn, [1, 2], 1.0_dp, 2, 1.5_dp, 0.02_dp, d2, 0.9_dp, ohlc=ohlc, est=2)
        ! observation of column 1 at date 130
        qx = -1
        do k = 1, d2%n
            if (abs(d2%t(k) - pn%t(130)) < 1.0e-9_dp .and. d2%tenor(k) == 1) then
                do kk = 1, size(d2%ewr_obs)
                    if (d2%ewr_obs(kk) == k) qx = d2%ewr_q(kk)
                end do
            end if
        end do
        o = ohlc(130, 1, 1)
        h = ohlc(130, 1, 2)
        l = ohlc(130, 1, 3)
        c = exp(pn%y(130, 1))
        cp = exp(pn%y(129, 1))
        qx = qx - (0.5_dp*log(h/l)**2 - (2*ln2 - 1)*log(c/o)**2 + log(o/cp)**2)
        print '(a,es10.2,a,f5.2,a,es10.2,a,f5.2)', 'range: no bars, range - close EWMA', e1, ' (fallback share', &
            d1%range_fallback, '); Garman-Klass proxy error', qx, ' (fallback share', d2%range_fallback
        call expect(e1 < 1.0e-12_dp .and. d1%range_fallback == 1 .and. abs(qx) < 1.0e-14_dp .and. &
            d2%range_fallback == 0, 'range-based EWMA')
    end subroutine check_range

    ! with two columns the other-month EWMA of column 1 is column 2's own
    ! (up to centering), there is no shorter column for column 1 and no
    ! longer one for column 2
    subroutine check_other(dat)
        type(lv_data), intent(in) :: dat
        real(dp) :: lo, hi, x
        integer :: i, k, np

        lo = huge(1.0_dp)
        hi = -huge(1.0_dp)
        np = 0
        do i = 1, dat%n
            if (dat%tenor(i) /= 1) cycle
            do k = 1, dat%n
                if (dat%date(k) == dat%date(i) .and. dat%tenor(k) == 2) then
                    x = dat%lew_o(i) - dat%lew(k)
                    lo = min(lo, x)
                    hi = max(hi, x)
                    np = np + 1
                end if
            end do
        end do
        print '(a,i0,a,es10.2)', 'other months: pairs ', np, ', spread of other(1) - own(2) ', hi - lo
        call expect(np > 50 .and. hi - lo < 1.0e-12_dp .and. all(dat%lew_s(:) == 0 .or. dat%tenor /= 1) .and. &
            all(dat%lew_l(:) == 0 .or. dat%tenor /= 2), 'other-month EWMA')
    end subroutine check_other

    ! weekday effects, a weekend effect and its seasonal from simulated returns
    ! (Samuelson and calendar terms, Gaussian)
    subroutine check_recovery_calendar()
        type(lv_data) :: dat
        type(lv_spec) :: sp
        type(lv_fit) :: res
        integer, parameter :: nd = 8000, nt = 3
        real(dp) :: truth(9), zmax, z, u
        real(dp), parameter :: taus(3) = [0.05_dp, 0.4_dp, 1.0_dp]
        integer :: i, j, m, wd

        call random_seed(put=[(53*i + 7, i = 1, 64)])
        sp%weekday = .true.
        sp%weekend = .true.
        sp%nwk = 1
        sp%student = .false.
        truth = [log(0.0003_dp), 0.8_dp, log(2.5_dp), 0.05_dp, -0.08_dp, 0.10_dp, log(1.6_dp), 0.25_dp, -0.10_dp]
        dat%n = nd*nt
        dat%ndates = nd
        allocate(dat%r(dat%n), dat%tau(dat%n), dat%d(dat%n), dat%slope(dat%n), dat%t(dat%n), dat%date(dat%n), &
            dat%tenor(dat%n), dat%date_str(nd), dat%lew(dat%n), dat%cal(dat%n))
        dat%date_str = '2000-01-01'
        dat%d = 0
        dat%slope = 0
        dat%lew = 0
        m = 0
        do i = 1, nd
            wd = modulo(i - 1, 5) + 1                   ! Monday ... Friday
            do j = 1, nt
                m = m + 1
                call random_number(u)
                dat%tau(m) = taus(j) + 0.1_dp*u
                dat%t(m) = 2000 + i/252.0_dp
                dat%date(m) = i
                dat%tenor(m) = j
                dat%cal(m) = merge(7, wd, wd == 1)      ! Monday returns span the weekend
                if (modulo(i, 97) == 0) dat%cal(m) = 6  ! occasional midweek holiday
                dat%r(m) = sqrt(exp(lv_logh(sp, truth, dat%tau(m), 0.0_dp, 0.0_dp, dat%t(m), cal=dat%cal(m))))*normal()
            end do
        end do
        call lv_prepare(dat)
        call lv_fit_model(sp, dat, lv_start(sp, dat), res, se=.true.)
        zmax = 0
        print '(a,l2)', 'calendar recovery from 8000 simulated dates x 3 tenors, converged', res%converged
        do i = 1, size(truth)
            z = (res%theta(i) - truth(i))/res%se_cluster(i)
            zmax = max(zmax, abs(z))
            print '(4x,a8,3f11.5,f7.2)', res%names(i), truth(i), res%theta(i), res%se_cluster(i), z
        end do
        call expect(zmax < 4 .and. res%converged, 'calendar recovery')
    end subroutine check_recovery_calendar

    ! a seasonal that differs by delivery month (calendar harmonic, one
    ! delivery harmonic and its interaction with the calendar harmonic) is
    ! recovered from contracts of four delivery months; the names follow the
    ! documented order
    subroutine check_recovery_delivery()
        type(lv_data) :: dat
        type(lv_spec) :: sp
        type(lv_fit) :: res
        integer, parameter :: nd = 6000, nt = 3
        real(dp) :: truth(10), zmax, z, td, tnow
        character(len=8) :: nm(10)
        real(dp), parameter :: dmon(4) = [2.5_dp, 5.5_dp, 8.5_dp, 11.5_dp]/12
        integer :: i, j, m, k

        call random_seed(put=[(61*i + 3, i = 1, 64)])
        sp%student = .false.
        sp%fix_kappa = .true.
        sp%nharm = 1
        sp%ndel = 1
        sp%nxh = 1
        call expect(lv_size(sp) == 10, 'delivery size')
        nm = lv_names(sp)
        call expect(all(nm == [character(len=8) :: 'c', 's', 'cos1', 'sin1', 'dc1', 'ds1', 'dc1c1', 'dc1s1', &
            'ds1c1', 'ds1s1']), 'delivery names')
        truth(1:10) = [log(0.0003_dp), 0.8_dp, 0.3_dp, -0.2_dp, 0.25_dp, -0.15_dp, 0.3_dp, 0.0_dp, -0.2_dp, 0.1_dp]
        dat%n = nd*nt
        dat%ndates = nd
        allocate(dat%r(dat%n), dat%tau(dat%n), dat%d(dat%n), dat%slope(dat%n), dat%t(dat%n), dat%date(dat%n), &
            dat%tenor(dat%n), dat%date_str(nd), dat%lew(dat%n), dat%tdel(dat%n))
        dat%date_str = '2000-01-01'
        dat%d = 0
        dat%slope = 0
        dat%lew = 0
        m = 0
        do i = 1, nd
            tnow = 2000 + i/252.0_dp
            do j = 1, nt                                ! the j-th next of four quarterly delivery months
                m = m + 1
                k = 0
                td = floor(tnow) + dmon(1)
                do while (k < j)
                    td = td + 0.25_dp
                    if (td - tnow > 0.03_dp) k = k + 1
                end do
                dat%tdel(m) = td
                dat%tau(m) = td - tnow
                dat%t(m) = tnow
                dat%date(m) = i
                dat%tenor(m) = j
                dat%r(m) = sqrt(exp(lv_logh(sp, truth(1:10), dat%tau(m), 0.0_dp, 0.0_dp, tnow, tdel=td)))*normal()
            end do
        end do
        call lv_prepare(dat)
        call lv_fit_model(sp, dat, lv_start(sp, dat), res, se=.true.)
        zmax = 0
        print '(a,l2)', 'delivery-seasonal recovery from 6000 simulated dates x 3 contracts, converged', res%converged
        do i = 1, 10
            z = (res%theta(i) - truth(i))/res%se_cluster(i)
            zmax = max(zmax, abs(z))
            print '(4x,a8,3f11.5,f7.2)', res%names(i), truth(i), res%theta(i), res%se_cluster(i), z
        end do
        call expect(zmax < 4 .and. res%converged, 'delivery-seasonal recovery')
    end subroutine check_recovery_delivery

    ! the estimated-decay EWMA at the build's decay, and NAGARCH at theta = 0,
    ! give the same likelihood as the fixed EWMA and the symmetric GARCH;
    ! the Vuong statistic is antisymmetric and zero against itself
    subroutine check_variants(dat)
        type(lv_data), intent(in) :: dat
        type(lv_spec) :: s1, s2, s3
        real(dp) :: l1(dat%n), l2(dat%n), l3(dat%n), e1, e2, e3, e4, z12, z21

        s1%level = .true.
        s1%ewma = .true.
        s2 = s1
        s2%ewma_fit = .true.
        call lv_obs_loglik(s1, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 0.7_dp, log(4.0_dp)], dat, l1)
        call lv_obs_loglik(s2, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 0.7_dp, log(0.9_dp/0.1_dp), &
            log(4.0_dp)], dat, l2)
        e1 = maxval(abs(l1 - l2))
        s1 = lv_spec()
        s1%level = .true.
        s1%garch = .true.
        s2 = s1
        s1%sym = .true.
        call lv_obs_loglik(s1, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 2.0_dp, -2.5_dp, log(4.0_dp)], dat, l1)
        call lv_obs_loglik(s2, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 2.0_dp, -2.5_dp, 0.0_dp, log(4.0_dp)], &
            dat, l2)
        e2 = maxval(abs(l1 - l2))
        ! NAGARCH-range with a vanishing range share is NAGARCH
        s3 = s2
        s3%garch_range = .true.
        call lv_obs_loglik(s2, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 2.0_dp, -2.5_dp, 0.5_dp, log(4.0_dp)], &
            dat, l2)
        call lv_obs_loglik(s3, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 2.0_dp, -2.5_dp, 0.5_dp, -60.0_dp, &
            log(4.0_dp)], dat, l1)
        e3 = maxval(abs(l1 - l2))
        ! and without OHLC (x = e^2), symmetric NAGARCH-range is GARCH with the
        ! range share moved to the news term
        s3%sym = .true.
        call lv_obs_loglik(s3, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 2.0_dp, 0.0_dp, 0.0_dp, &
            log(4.0_dp)], dat, l1)
        s3%garch_range = .false.
        call lv_obs_loglik(s3, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 2.0_dp, log(0.75_dp/0.25_dp), &
            log(4.0_dp)], dat, l3)
        e4 = maxval(abs(l1 - l3))
        call lv_obs_loglik(s1, [-8.0_dp, 0.3_dp, log(2.0_dp), 0.4_dp, 1.1_dp, 2.0_dp, -2.5_dp, log(4.0_dp)], dat, l1)
        z12 = lv_vuong(dat, l1, l2, 1.5_dp)
        z21 = lv_vuong(dat, l2, l1, -1.5_dp)
        print '(a,2es10.2,a,2f9.4,a,f6.2)', 'variants: fitted-decay EWMA and theta = 0 errors', e1, e2, &
            '; Vuong z12, z21', z12, z21, '; self', lv_vuong(dat, l1, l1, 0.0_dp)
        print '(a,2es10.2)', 'variants: NAGARCH-range with zero range share, and with x = e^2, errors', e3, e4
        call expect(e1 < 1.0e-10_dp .and. e2 < 1.0e-12_dp .and. abs(z12 + z21) < 1.0e-12_dp .and. abs(z12) > 0 .and. &
            lv_vuong(dat, l1, l1, 0.0_dp) == 0 .and. e3 < 1.0e-12_dp .and. e4 < 1.0e-12_dp, &
            'EWMA decay, symmetric GARCH, NAGARCH-range and Vuong')
    end subroutine check_variants

    ! simulate returns from the log form with level x maturity, fit, compare
    subroutine check_recovery()
        type(lv_data) :: dat
        type(lv_spec) :: sp
        type(lv_fit) :: res
        integer, parameter :: nd = 6000, nt = 3
        real(dp) :: truth(8), d, zmax, z, u, le
        real(dp), parameter :: taus(3) = [0.05_dp, 0.4_dp, 1.0_dp]
        integer :: i, j, m

        call random_seed(put=[(97*i + 13, i = 1, 64)])
        sp%level = .true.
        sp%inter = .true.
        sp%ewma = .true.
        sp%student = .false.
        sp%kappa = 2
        truth = [log(0.0003_dp), 0.8_dp, log(2.5_dp), -0.3_dp, 2.0_dp, 0.5_dp, 0.6_dp, 0.0_dp]
        dat%n = nd*nt
        dat%ndates = nd
        allocate(dat%r(dat%n), dat%tau(dat%n), dat%d(dat%n), dat%slope(dat%n), dat%t(dat%n), dat%date(dat%n), &
            dat%tenor(dat%n), dat%date_str(nd), dat%lew(dat%n))
        dat%date_str = '2000-01-01'
        d = 0
        le = 0
        m = 0
        do i = 1, nd
            d = 0.995_dp*d + 0.03_dp*normal()          ! persistent level deviation
            le = 0.97_dp*le + 0.12_dp*normal()          ! log EWMA variance, partly independent of d
            do j = 1, nt
                m = m + 1
                call random_number(u)
                dat%tau(m) = taus(j) + 0.1_dp*u
                dat%d(m) = d
                dat%slope(m) = 0
                dat%lew(m) = le
                dat%t(m) = 2000 + i/252.0_dp
                dat%date(m) = i
                dat%tenor(m) = j
                dat%r(m) = sqrt(exp(lv_logh(sp, truth(1:7), dat%tau(m), d, 0.0_dp, dat%t(m), le)))*normal()
            end do
        end do
        call lv_prepare(dat)
        call lv_fit_model(sp, dat, lv_start(sp, dat), res, se=.true.)
        zmax = 0
        print '(a,l2)', 'level-volatility recovery from 6000 simulated dates x 3 tenors, converged', res%converged
        do i = 1, 7
            z = (res%theta(i) - truth(i))/res%se_cluster(i)
            zmax = max(zmax, abs(z))
            print '(4x,a8,3f11.5,f7.2)', res%names(i), truth(i), res%theta(i), res%se_cluster(i), z
        end do
        call expect(zmax < 4 .and. res%converged, 'level-volatility recovery')
    end subroutine check_recovery

    ! simulate the level model times a unit-mean NAGARCH component per tenor, fit, compare
    subroutine check_recovery_garch()
        type(lv_data) :: dat
        type(lv_spec) :: sp
        type(lv_fit) :: res
        integer, parameter :: nd = 6000, nt = 3
        real(dp), parameter :: taus(3) = [0.05_dp, 0.4_dp, 1.0_dp]
        real(dp) :: truth(8), d, zmax, z, u, g(nt), om, al, be, tg, pe, h, e
        integer :: i, j, m

        call random_seed(put=[(61*i + 7, i = 1, 64)])
        sp%level = .true.
        sp%garch = .true.
        sp%student = .false.
        sp%kappa = 2
        truth = [log(0.0003_dp), 0.8_dp, log(2.5_dp), -0.3_dp, 2.0_dp, log(0.97_dp/0.03_dp), &
            log(0.0773_dp/(1 - 0.0773_dp)), 0.5_dp]
        call lv_garch_params(sp, truth, om, al, be, tg, pe)
        dat%n = nd*nt
        dat%ndates = nd
        allocate(dat%r(dat%n), dat%tau(dat%n), dat%d(dat%n), dat%slope(dat%n), dat%t(dat%n), dat%date(dat%n), &
            dat%tenor(dat%n), dat%date_str(nd), dat%lew(dat%n))
        dat%date_str = '2000-01-01'
        dat%lew = 0
        d = 0
        g = 1
        m = 0
        do i = 1, nd
            d = 0.995_dp*d + 0.03_dp*normal()
            do j = 1, nt
                m = m + 1
                call random_number(u)
                dat%tau(m) = taus(j) + 0.1_dp*u
                dat%d(m) = d
                dat%slope(m) = 0
                dat%t(m) = 2000 + i/252.0_dp
                dat%date(m) = i
                dat%tenor(m) = j
                h = g(j)*exp(lv_logh(sp, truth, dat%tau(m), d, 0.0_dp, dat%t(m)))
                e = normal()
                dat%r(m) = sqrt(h)*e
                g(j) = om + be*g(j) + al*g(j)*(e - tg)**2
            end do
        end do
        call lv_prepare(dat)
        call lv_fit_model(sp, dat, lv_start(sp, dat), res, se=.true.)
        zmax = 0
        print '(a,l2)', 'level x NAGARCH recovery from 6000 simulated dates x 3 tenors, converged', res%converged
        do i = 1, 8
            z = (res%theta(i) - truth(i))/res%se_cluster(i)
            zmax = max(zmax, abs(z))
            print '(4x,a8,3f11.5,f7.2)', res%names(i), truth(i), res%theta(i), res%se_cluster(i), z
        end do
        call expect(zmax < 4 .and. res%converged, 'level x NAGARCH recovery')
    end subroutine check_recovery_garch
end program test_level_vol

! Tests of qf_ms_options: closed-form moments against quadrature, the
! Casassus-Collin-Dufresne quadrature against the Schwartz model 3 closed
! form when the storage terms are zero, zero corrections with deterministic
! rates, Monte Carlo of futures and forward options with stochastic rates,
! and the copper examples of Miltersen and Schwartz (1998), Tables 1-3;
! Hilliard and Reis (1998): Tables 1-3 (two-factor futures, American calls
! with maturity-dependent volatility, present values of oil) and the jump
! option formula against Monte Carlo.
program test_ms_options
    use qf_equity, only: dp, qf_call, qf_put, black_price
    use qf_ms_options
    use qf_ccd, only: ccd_ncore, ccd_kr, ccd_thr, ccd_sr, ccd_kd, ccd_thd, ccd_sd, ccd_alr, ccd_alx, ccd_sx, &
        ccd_rho1, ccd_rho2, ccd_rho3
    implicit none
    logical :: pass

    pass = .true.
    call check_quadrature()
    call check_ccd()
    call check_deterministic()
    call check_monte_carlo()
    call check_tables()
    call check_hr_table1()
    call check_hr_table2()
    call check_hr_table3()
    call check_hr_jumps()
    if (.not. pass) then
        print '(a)', 'test_ms_options: FAILED'
        error stop 1
    end if
    print '(a)', 'test_ms_options: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    function strong() result(m)
        type(ms_s97) :: m
        m%sf = 0.05_dp
        m%rsf = 0.5_dp
        m%ref = 0.3_dp
    end function strong

    subroutine check_quadrature()
        type(ms_s97) :: m
        real(dp) :: v1, a1, b1, h1, v2, a2, b2, h2, err
        real(dp), parameter :: ts(4) = [0.25_dp, 0.5_dp, 1.0_dp, 2.0_dp], gaps(3) = [0.0_dp, 0.115_dp, 1.0_dp]
        integer :: i, j, c

        err = 0
        do c = 1, 2
            m = ms_s97()
            if (c == 2) m = strong()
            do i = 1, size(ts)
                do j = 1, size(gaps)
                    call ms_s97_moments(m, ts(i), ts(i) + gaps(j), v1, a1, b1, h1)
                    call ms_s97_moments_quad(m, ts(i), ts(i) + gaps(j), v2, a2, b2, h2)
                    err = max(err, abs(v1 - v2), abs(a1 - a2), abs(b1 - b2), abs(h1 - h2))
                end do
            end do
        end do
        print '(a,es10.2)', 'closed-form var, alpha, beta, ln H against quadrature, max error ', err
        call expect(err < 1.0e-12_dp, 'closed forms against quadrature')
    end subroutine check_quadrature

    subroutine check_ccd()
        type(ms_s97) :: m
        real(dp) :: p(ccd_ncore), v1, a1, b1, h1, v2, a2, b2, h2, err
        integer :: i

        m = strong()
        p = 0
        p(ccd_kr) = m%kf
        p(ccd_thr) = 0.05_dp
        p(ccd_sr) = m%sf
        p(ccd_kd) = m%ke
        p(ccd_thd) = 0.03_dp
        p(ccd_sd) = m%se
        p(ccd_alr) = 0
        p(ccd_alx) = 0
        p(ccd_sx) = m%ss
        p(ccd_rho1) = m%rse
        p(ccd_rho2) = m%ref
        p(ccd_rho3) = m%rsf
        err = 0
        do i = 1, 4
            call ms_s97_moments(m, 0.5_dp*i, 0.5_dp*i + 0.3_dp, v1, a1, b1, h1)
            call ms_ccd_moments(p, 0.5_dp*i, 0.5_dp*i + 0.3_dp, v2, a2, b2, h2)
            err = max(err, abs(v1 - v2), abs(a1 - a2), abs(b1 - b2), abs(h1 - h2))
        end do
        print '(a,es10.2)', 'CCD quadrature with alx = alr = 0 against the model 3 closed form, max error ', err
        call expect(err < 1.0e-10_dp, 'CCD nesting')
    end subroutine check_ccd

    subroutine check_deterministic()
        type(ms_s97) :: m
        real(dp) :: v, a, b, h

        m = ms_s97()
        m%sf = 0
        call ms_s97_moments(m, 0.5_dp, 0.8_dp, v, a, b, h)
        print '(a,3es10.2)', 'deterministic rates: alpha, beta, ln H = ', a, b, h
        call expect(abs(a) + abs(b) + abs(h) < 1.0e-15_dp, 'no corrections with deterministic rates')
    end subroutine check_deterministic

    ! Q dynamics: ln G(u, T) has deterministic volatility sigma_G(u), and r is
    ! Vasicek with the forward-rate volatility sf e^{-kf (s - u)}
    subroutine check_monte_carlo()
        type(ms_s97) :: m
        integer, parameter :: nstep = 400, npath = 200000
        real(dp), parameter :: t = 2.0_dp, tm = 3.0_dp, g0 = 100, strike = 100, r0 = 0.04_dp, mstar = 0.05_dp
        real(dp) :: r3(3, 3), l(3, 3), dt, u, a(3), z(3), dw(3), lg, intr, rr, disc, fut, fwd, var, alpha, beta, lnh, &
            lnh_t, vd, sumf, sumf2, sumw, sumw2, p0t, bb, cf, cw, sef, sew, va, aa, ba, ha
        integer :: ip, k, s

        m = strong()
        call random_seed_fixed()
        r3 = reshape([1.0_dp, m%rse, m%rsf, m%rse, 1.0_dp, m%ref, m%rsf, m%ref, 1.0_dp], [3, 3])
        l = chol3(r3)
        dt = t/nstep
        call ms_s97_moments(m, t, tm, var, alpha, beta, lnh)
        call ms_s97_moments(m, tm - t, tm - t, va, aa, ba, lnh_t)        ! H(t, T) = H(0, T - t)
        sumf = 0
        sumf2 = 0
        sumw = 0
        sumw2 = 0
        do ip = 1, npath/2
            do s = -1, 1, 2
                lg = 0
                vd = 0
                rr = r0
                intr = 0
                do k = 1, nstep
                    u = (k - 1)*dt
                    if (s == -1) then
                        call normals(z)
                        call stash(z, k)
                    else
                        z = -recall(k)
                    end if
                    dw = matmul(l, z)*sqrt(dt)
                    a = [m%ss, -m%se*bfun(m%ke, tm - u), m%sf*bfun(m%kf, tm - u)]
                    lg = lg + dot_product(a, dw)
                    vd = vd + dot_product(a, matmul(r3, a))*dt
                    intr = intr + rr*dt/2
                    rr = rr + m%kf*(mstar - rr)*dt + m%sf*dw(3)
                    intr = intr + rr*dt/2
                end do
                disc = exp(-intr)
                fut = g0*exp(lg - vd/2)
                fwd = fut*exp(lnh_t)
                cf = disc*max(fut - strike, 0.0_dp)
                cw = disc*max(fwd - strike, 0.0_dp)
                sumf = sumf + cf
                sumf2 = sumf2 + cf*cf
                sumw = sumw + cw
                sumw2 = sumw2 + cw*cw
            end do
        end do
        sumf = sumf/npath
        sumw = sumw/npath
        sef = sqrt((sumf2/npath - sumf**2)/npath)
        sew = sqrt((sumw2/npath - sumw**2)/npath)
        bb = bfun(m%kf, t)
        p0t = exp(-r0*bb - (mstar - m%sf**2/(2*m%kf**2))*(t - bb) - m%sf**2*bb**2/(4*m%kf))
        print '(a,f9.5,a,f9.5,a,f8.4,a)', 'Monte Carlo (sf = 0.05, rho_Sf = 0.5): alpha ', alpha, '  beta ', beta, &
            '  (H(0,T) = ', exp(lnh), ')'
        print '(a,3f9.4,a,f7.4)', '  futures call: MC, eq. 16, eq. 16 without alpha ', sumf, &
            ms_futures_option(qf_call, g0, strike, p0t, var, alpha), ms_futures_option(qf_call, g0, strike, p0t, var, &
            0.0_dp), '   se ', sef
        print '(a,2f9.4,a,f7.4)', '  forward call: MC, eq. 24                       ', sumw, &
            ms_forward_option(qf_call, g0*exp(lnh), strike, p0t, var, beta), '            se ', sew
        call expect(abs(sumf - ms_futures_option(qf_call, g0, strike, p0t, var, alpha)) < 4*sef, &
            'futures option against Monte Carlo')
        call expect(abs(sumf - ms_futures_option(qf_call, g0, strike, p0t, var, 0.0_dp)) > 4*sef, &
            'alpha matters at this rate volatility')
        call expect(abs(sumw - ms_forward_option(qf_call, g0*exp(lnh), strike, p0t, var, beta)) < 4*sew, &
            'forward option against Monte Carlo')
    end subroutine check_monte_carlo

    ! Their copper example: Schwartz (1997) Table 10 parameters, G(0, T) = 95,
    ! P(0, t) = e^{-0.05 t}. M1: Black with sS; M2: eq. 16; M3: Black with the
    ! instantaneous volatility of the futures at maturity T.
    subroutine check_tables()
        type(ms_s97) :: m
        real(dp), parameter :: mo = 1.0_dp/12, wk = 1.0_dp/48, strikes(3) = [80.0_dp, 95.0_dp, 110.0_dp]
        real(dp) :: ex(5), mat(5), paper(3, 3, 5), v, a, b, h, p0t, c(3), err
        integer :: i, j

        m = ms_s97()
        ex = [3*mo, 6*mo, 9*mo, 12*mo, 3*mo]
        mat = ex + 6*wk
        ! (strike, model M1/M2/M3, case): Tables 1-2, t = 3, 6, 9, 12 months, T = t + 6 weeks
        paper(:, :, 1) = reshape([15.34_dp, 4.97_dp, 0.92_dp, 15.08_dp, 4.21_dp, 0.52_dp, 15.00_dp, 3.91_dp, 0.39_dp], [3, 3])
        paper(:, :, 2) = reshape([16.19_dp, 6.94_dp, 2.33_dp, 15.42_dp, 5.53_dp, 1.29_dp, 15.14_dp, 4.89_dp, 0.89_dp], [3, 3])
        paper(:, :, 3) = reshape([16.99_dp, 8.39_dp, 3.59_dp, 15.70_dp, 6.37_dp, 1.92_dp, 15.24_dp, 5.49_dp, 1.29_dp], [3, 3])
        paper(:, :, 4) = reshape([17.70_dp, 9.56_dp, 4.70_dp, 15.92_dp, 6.99_dp, 2.45_dp, 15.34_dp, 5.98_dp, 1.67_dp], [3, 3])
        ! Table 3: t = 3 months, T = 3 months (no lag)
        mat(5) = 3*mo
        paper(:, :, 5) = reshape([15.34_dp, 4.97_dp, 0.92_dp, 15.19_dp, 4.57_dp, 0.69_dp, 15.08_dp, 4.20_dp, 0.51_dp], [3, 3])
        err = 0
        print '(a)', 'Miltersen-Schwartz Tables 1-3 (copper): t, T, strike, M1, M2, M3 (paper in brackets)'
        do j = 1, 5
            call ms_s97_moments(m, ex(j), mat(j), v, a, b, h)
            p0t = exp(-0.05_dp*ex(j))
            do i = 1, 3
                c(1) = black_price(qf_call, 95.0_dp, strikes(i), p0t, m%ss*sqrt(ex(j)))
                c(2) = ms_futures_option(qf_call, 95.0_dp, strikes(i), p0t, v, a)
                c(3) = black_price(qf_call, 95.0_dp, strikes(i), p0t, ms_s97_inst_vol(m, mat(j))*sqrt(ex(j)))
                print '(2f7.3,f6.0,3(f8.2," (",f5.2,")"))', ex(j), mat(j), strikes(i), c(1), paper(i, 1, j), c(2), &
                    paper(i, 2, j), c(3), paper(i, 3, j)
                err = max(err, maxval(abs(c - paper(i, :, j))))
            end do
        end do
        call more_table3(m, err)
        print '(a,f6.3)', '  largest difference from the paper ', err
        call expect(err < 0.0051_dp, 'Tables 1-3 to the cent')
    end subroutine check_tables

    ! Table 3's lagged cases: (3m, 3m + 3m), (6m, 6m + 6m), (12m, 12m + 12m)
    subroutine more_table3(m, err)
        type(ms_s97), intent(in) :: m
        real(dp), intent(inout) :: err
        real(dp), parameter :: mo = 1.0_dp/12, strikes(3) = [80.0_dp, 95.0_dp, 110.0_dp]
        real(dp) :: ex(3), mat(3), paper(3, 2, 3), v, a, b, h, p0t, c(2)
        integer :: i, j

        ex = [3*mo, 6*mo, 12*mo]
        mat = 2*ex
        paper(:, :, 1) = reshape([15.00_dp, 3.93_dp, 0.39_dp, 14.95_dp, 3.68_dp, 0.30_dp], [3, 2])
        paper(:, :, 2) = reshape([15.08_dp, 4.72_dp, 0.80_dp, 14.97_dp, 4.42_dp, 0.64_dp], [3, 2])
        paper(:, :, 3) = reshape([15.25_dp, 5.82_dp, 1.55_dp, 15.20_dp, 5.71_dp, 1.48_dp], [3, 2])
        do j = 1, 3
            call ms_s97_moments(m, ex(j), mat(j), v, a, b, h)
            p0t = exp(-0.05_dp*ex(j))
            do i = 1, 3
                c(1) = ms_futures_option(qf_call, 95.0_dp, strikes(i), p0t, v, a)
                c(2) = black_price(qf_call, 95.0_dp, strikes(i), p0t, ms_s97_inst_vol(m, mat(j))*sqrt(ex(j)))
                print '(2f7.3,f6.0,a,2(f8.2," (",f5.2,")"))', ex(j), mat(j), strikes(i), '                ', c(1), &
                    paper(i, 1, j), c(2), paper(i, 2, j)
                err = max(err, maxval(abs(c - paper(i, :, j))))
            end do
        end do
    end subroutine more_table3

    ! Hilliard-Reis Table 1: S = 100, r = 0.1, sS = 0.25, a = -0.01,
    ! lambda_c = 0, rho = 0, sigma_c = 0.1
    subroutine check_hr_table1()
        real(dp) :: paper(4, 7, 3), d(7), tau(3), kc(3), c(4), err
        integer :: i, j, l

        d = [-0.01_dp, 0.01_dp, 0.03_dp, 0.05_dp, 0.07_dp, 0.09_dp, 0.11_dp]
        tau = [0.25_dp, 0.5_dp, 0.75_dp]
        kc = [0.5_dp, 5.0_dp, 15.0_dp]
        ! (one-factor, kc = 0.5, 5, 15) by convenience yield and maturity
        paper(:, :, 1) = reshape([102.79_dp, 102.79_dp, 102.79_dp, 102.79_dp, 102.28_dp, 102.31_dp, 102.50_dp, 102.65_dp, &
            101.77_dp, 101.83_dp, 102.20_dp, 102.52_dp, 101.26_dp, 101.35_dp, 101.91_dp, 102.39_dp, &
            100.75_dp, 100.88_dp, 101.62_dp, 102.25_dp, 100.25_dp, 100.40_dp, 101.33_dp, 102.12_dp, &
            99.75_dp, 99.93_dp, 101.04_dp, 101.99_dp], [4, 7])
        paper(:, :, 2) = reshape([105.65_dp, 105.67_dp, 105.66_dp, 105.66_dp, 104.60_dp, 104.74_dp, 105.27_dp, 105.51_dp, &
            103.56_dp, 103.82_dp, 104.89_dp, 105.37_dp, 102.53_dp, 102.90_dp, 104.50_dp, 105.23_dp, &
            101.51_dp, 102.00_dp, 104.12_dp, 105.09_dp, 100.50_dp, 101.10_dp, 103.74_dp, 104.95_dp, &
            99.50_dp, 100.21_dp, 103.36_dp, 104.81_dp], [4, 7])
        paper(:, :, 3) = reshape([108.60_dp, 108.66_dp, 108.61_dp, 108.60_dp, 106.98_dp, 107.31_dp, 108.19_dp, 108.46_dp, &
            105.39_dp, 105.97_dp, 107.76_dp, 108.31_dp, 103.82_dp, 104.66_dp, 107.34_dp, 108.17_dp, &
            102.28_dp, 103.36_dp, 106.93_dp, 108.02_dp, 100.75_dp, 102.07_dp, 106.51_dp, 107.88_dp, &
            99.25_dp, 100.80_dp, 106.09_dp, 107.74_dp], [4, 7])
        err = 0
        do l = 1, 3
            do i = 1, 7
                c(1) = 100*exp((0.1_dp - d(i))*tau(l))
                do j = 1, 3
                    c(j + 1) = hr_futures(100.0_dp, d(i), tau(l), 0.1_dp, kc(j), -0.01_dp, 0.1_dp, 0.25_dp, 0.0_dp, 0.0_dp)
                end do
                err = max(err, maxval(abs(c - paper(:, i, l))))
            end do
        end do
        print '(a,f6.3)', 'Hilliard-Reis Table 1 (84 one- and two-factor futures prices): largest difference ', err
        call expect(err < 0.0051_dp, 'Hilliard-Reis Table 1')
    end subroutine check_hr_table1

    ! Hilliard-Reis Table 2: r = 0.05, sS = 0.25, X = 100, t = 0.75; the
    ! futures maturity is not given: T = t reproduces the stated integrated
    ! variances v^2. The two-factor American prices are also shown with 1000
    ! steps to show convergence.
    subroutine check_hr_table2()
        type(ms_s97) :: m, m1
        real(dp) :: sc(4), kc(4), rho(4), v2(4), paper(3, 3, 4), g(3), tm, v, a, b, h, am, eu, am1, eu1, err, &
            am2, err2
        integer :: c, i

        sc = [1.0_dp, 0.5_dp, 0.5_dp, 1.0_dp]
        kc = [1.0_dp, 1.0_dp, 0.5_dp, 1.0_dp]
        rho = [0.2_dp, 0.4_dp, 0.7_dp, 0.4_dp]
        v2 = [0.1078_dp, 0.0454_dp, 0.0301_dp, 0.0856_dp]
        g = [80.0_dp, 100.0_dp, 120.0_dp]
        ! (European, one-factor American, two-factor American) by futures price
        paper(:, :, 1) = reshape([4.152_dp, 4.172_dp, 4.188_dp, 12.560_dp, 12.662_dp, 12.724_dp, &
            25.500_dp, 25.808_dp, 25.947_dp], [3, 3])
        paper(:, :, 2) = reshape([1.393_dp, 1.398_dp, 1.398_dp, 8.175_dp, 8.241_dp, 8.243_dp, &
            21.705_dp, 22.033_dp, 22.044_dp], [3, 3])
        paper(:, :, 3) = reshape([0.697_dp, 0.699_dp, 0.699_dp, 6.654_dp, 6.708_dp, 6.698_dp, &
            20.641_dp, 21.001_dp, 20.976_dp], [3, 3])
        paper(:, :, 4) = reshape([3.213_dp, 3.228_dp, 3.238_dp, 11.200_dp, 11.291_dp, 11.337_dp, &
            24.247_dp, 24.555_dp, 24.669_dp], [3, 3])
        err = 0
        err2 = 0
        print '(a)', 'Hilliard-Reis Table 2 (T = t = 0.75): futures, European, American one-factor, two-factor '// &
            '(paper in brackets), two-factor with 1000 steps'
        do c = 1, 4
            m = ms_s97()
            m%ss = 0.25_dp
            m%se = sc(c)
            m%ke = kc(c)
            m%rse = rho(c)
            m%sf = 0
            tm = 0.75_dp
            call ms_s97_moments(m, 0.75_dp, tm, v, a, b, h)
            m1 = m
            m1%se = 0
            m1%ss = sqrt(v/0.75_dp)
            print '(a,f8.5,a,f7.4)', '  v^2 = ', v, '   stated ', v2(c)
            call expect(abs(v - v2(c)) < 5.1e-5_dp, 'Table 2 variance')
            do i = 1, 3
                call hr_american_futures_option(m, qf_call, g(i), 100.0_dp, 0.05_dp, 0.75_dp, tm, 4000, am, eu)
                call hr_american_futures_option(m1, qf_call, g(i), 100.0_dp, 0.05_dp, 0.75_dp, 0.75_dp, 4000, am1, eu1)
                call hr_american_futures_option(m, qf_call, g(i), 100.0_dp, 0.05_dp, 0.75_dp, tm, 1000, am2, eu1)
                print '(f8.0,3(f9.3," (",f6.3,")"),f9.3)', g(i), eu, paper(1, i, c), am1, paper(2, i, c), am, &
                    paper(3, i, c), am2
                err = max(err, abs(eu - paper(1, i, c)), abs(am1 - paper(2, i, c)))
                err2 = max(err2, abs(am - paper(3, i, c)))
            end do
        end do
        print '(a,f6.3,a,f6.3)', '  largest difference: European and one-factor American ', err, &
            ', two-factor American ', err2
        call expect(err < 0.0021_dp, 'Hilliard-Reis Table 2 European and one-factor American')
        call expect(err2 < 0.05_dp, 'Hilliard-Reis Table 2 two-factor American')
    end subroutine check_hr_table2

    ! Hilliard-Reis Table 3: present value of a barrel delivered in 1-10
    ! years, B = F P(0, T), Gibson-Schwartz (1990) oil parameters
    subroutine check_hr_table3()
        real(dp) :: s(3), d(3), r(3), paper(10, 3), b, err
        integer :: i, j

        s = [29.65_dp, 13.94_dp, 19.05_dp]
        d = [0.033_dp, -0.1371_dp, 0.655_dp]
        r = [0.116_dp, 0.069_dp, 0.088_dp]
        paper(:, 1) = [21.98_dp, 16.01_dp, 11.67_dp, 8.50_dp, 6.19_dp, 4.51_dp, 3.28_dp, 2.39_dp, 1.74_dp, 1.27_dp]
        paper(:, 2) = [10.44_dp, 7.61_dp, 5.54_dp, 4.04_dp, 2.94_dp, 2.14_dp, 1.56_dp, 1.14_dp, 0.83_dp, 0.60_dp]
        paper(:, 3) = [13.59_dp, 9.90_dp, 7.21_dp, 5.25_dp, 3.83_dp, 2.79_dp, 2.03_dp, 1.48_dp, 1.08_dp, 0.78_dp]
        err = 0
        print '(a)', 'Hilliard-Reis Table 3: present value of one barrel, two-factor (paper in brackets)'
        do i = 1, 10
            do j = 1, 3
                b = hr_futures(s(j), d(j), real(i, dp), r(j), 16.0747_dp, 0.1861_dp, 1.1211_dp, 0.3534_dp, 0.32_dp, &
                    -1.796_dp)*exp(-r(j)*i)
                err = max(err, abs(b - paper(i, j)))
                if (j == 1) write(*, '(i4)', advance='no') i
                write(*, '(f8.2," (",f5.2,")")', advance='no') b, paper(i, j)
            end do
            write(*, *)
        end do
        print '(a,f6.3)', '  largest difference ', err
        call expect(err < 0.0051_dp, 'Hilliard-Reis Table 3')
    end subroutine check_hr_table3

    ! the jump formula against Monte Carlo of ln G(t) with deterministic
    ! rates, its reduction to eq. 16 without jumps, and put-call parity
    subroutine check_hr_jumps()
        integer, parameter :: npath = 2000000
        real(dp), parameter :: g = 100, t = 1, p0t = 0.95_dp, var = 0.04_dp, lam = 2, kb = -0.05_dp, om = 0.15_dp, &
            alpha = -0.002_dp
        real(dp) :: strikes(3), sum1(3), sum2(3), z(1), u, x, cj, pj, se, ln1k, e
        integer :: ip, n, i
        logical :: ok

        strikes = [80.0_dp, 100.0_dp, 120.0_dp]
        call random_seed_fixed()
        ln1k = log(1 + kb) - om**2/2
        sum1 = 0
        sum2 = 0
        do ip = 1, npath
            call random_number(u)
            n = 0
            e = exp(-lam*t)
            x = e
            do while (u > x)
                n = n + 1
                e = e*lam*t/n
                x = x + e
            end do
            call normals(z)
            x = g*exp(alpha - lam*kb*t + n*ln1k - (var)/2 + sqrt(var + n*om**2)*z(1) + n*om**2/2 - n*om**2/2)
            ! the n log jumps sum to N(n ln1k, n om^2): one draw with the total variance
            do i = 1, 3
                cj = p0t*max(x - strikes(i), 0.0_dp)
                sum1(i) = sum1(i) + cj
                sum2(i) = sum2(i) + cj*cj
            end do
        end do
        ok = .true.
        print '(a)', 'Hilliard-Reis jump call (lambda 2, kbar -0.05, omega 0.15): strike, formula, Monte Carlo, se'
        do i = 1, 3
            sum1(i) = sum1(i)/npath
            se = sqrt((sum2(i)/npath - sum1(i)**2)/npath)
            cj = hr_jump_futures_option(qf_call, g, strikes(i), p0t, var, alpha, t, lam, kb, om)
            print '(f8.0,2f10.4,f8.4)', strikes(i), cj, sum1(i), se
            ok = ok .and. abs(cj - sum1(i)) < 4*se
        end do
        call expect(ok, 'jump formula against Monte Carlo')
        cj = hr_jump_futures_option(qf_call, g, 100.0_dp, p0t, var, alpha, t, 0.0_dp, kb, om)
        call expect(abs(cj - ms_futures_option(qf_call, g, 100.0_dp, p0t, var, alpha)) < 1.0e-13_dp, &
            'no jumps gives eq. 16')
        cj = hr_jump_futures_option(qf_call, g, 90.0_dp, p0t, var, alpha, t, lam, kb, om)
        pj = hr_jump_futures_option(qf_put, g, 90.0_dp, p0t, var, alpha, t, lam, kb, om)
        print '(a,es10.2)', '  put-call parity error ', cj - pj - p0t*(g*exp(alpha) - 90)
        call expect(abs(cj - pj - p0t*(g*exp(alpha) - 90)) < 1.0e-11_dp, 'jump put-call parity')
    end subroutine check_hr_jumps

    pure real(dp) function bfun(k, v)
        real(dp), intent(in) :: k, v
        bfun = (1 - exp(-k*v))/k
    end function bfun

    function chol3(a) result(l)
        real(dp), intent(in) :: a(3, 3)
        real(dp) :: l(3, 3)
        integer :: i, j

        l = 0
        do j = 1, 3
            l(j, j) = sqrt(a(j, j) - sum(l(j, 1:j - 1)**2))
            do i = j + 1, 3
                l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end function chol3

    subroutine stash(z, k)
        real(dp), intent(in) :: z(3)
        integer, intent(in) :: k
        real(dp) :: w(3)
        w = z
        call keep(w, k, .true.)
    end subroutine stash

    function recall(k) result(z)
        integer, intent(in) :: k
        real(dp) :: z(3)
        z = 0
        call keep(z, k, .false.)
    end function recall

    subroutine keep(z, k, store)
        real(dp), intent(inout) :: z(3)
        integer, intent(in) :: k
        logical, intent(in) :: store
        real(dp), save :: buf(3, 400)
        if (store) then
            buf(:, k) = z
        else
            z = buf(:, k)
        end if
    end subroutine keep

    subroutine random_seed_fixed()
        integer :: n
        integer, allocatable :: s(:)
        call random_seed(size=n)
        allocate(s(n))
        s = 19980301
        call random_seed(put=s)
    end subroutine random_seed_fixed

    subroutine normals(z)
        real(dp), intent(out) :: z(:)
        real(dp) :: u1, u2
        integer :: i
        do i = 1, size(z)
            call random_number(u1)
            call random_number(u2)
            z(i) = sqrt(-2*log(max(u1, 1.0e-300_dp)))*cos(6.283185307179586_dp*u2)
        end do
    end subroutine normals

end program test_ms_options

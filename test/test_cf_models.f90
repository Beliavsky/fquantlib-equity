! Double Heston, NIG, CGMY, Meixner, Kou, generalized hyperbolic, displaced
! diffusion and displaced Merton European options (qf_cf_models):
! - calls against the R scripts in c:/rcode/option_pricing (S = 100,
!   K = 80..120, r = 0.05, q = 0, T = 1; R integrate with rel.tol 1e-8);
! - E[S_T/F] = 1 (phi(-i) = 1) for every family;
! - double Heston with a zero second factor is Heston (qf_heston), and two
!   factors with the same kappa, sigma, rho are Heston with summed v0, theta;
! - CGMY with Y = 0 is variance gamma (qf_variance_gamma); Y = 1 is
!   continuous with its neighbours;
! - calibration: double Heston recovers the R-generated chain
!   (fixtures/cf_models_chain.txt); Heston, NIG, CGMY and Meixner fit it
!   worse; NIG recovers its own prices.
program test_cf_models
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_call, qf_put
    use qf_cf_models
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use qf_variance_gamma, only: vg_parameters, vg_result, variance_gamma_price
    use qf_heston, only: bates_double_exp_jumps, bates_double_exp_price
    use qf_equity, only: black_price
    use qf_merton, only: merton_parameters, merton_result, merton_european
    implicit none
    real(dp), parameter :: ks(9) = [80, 85, 90, 95, 100, 105, 110, 115, 120]
    real(dp), parameter :: pi_ = acos(-1.0_dp)
    real(dp) :: f, d

    f = 100*exp(0.05_dp)
    d = exp(-0.05_dp)
    call against_r()
    call martingale()
    call heston_limits()
    call cgmy_limits()
    call kou_limits()
    call displaced_limits()
    call gh_checks()
    call calibration()
    print '(a)', 'test_cf_models: all passed'
contains
    subroutine against_r()
        real(dp), parameter :: r_nig(9) = [24.084212200924227_dp, 19.534872133680224_dp, 15.178887086534246_dp, &
            11.151916633301084_dp, 7.633545714560000_dp, 4.805914492879275_dp, 2.769957381837074_dp, &
            1.474622618675891_dp, 0.740379900174876_dp]
        real(dp), parameter :: r_cgmy(9) = [25.35866859156124_dp, 21.31852436704460_dp, 17.54434309754174_dp, &
            14.09833810819868_dp, 11.04121415897544_dp, 8.42284678290883_dp, 6.27015229423353_dp, &
            4.57574780390817_dp, 3.29489496216446_dp]
        real(dp), parameter :: r_meixner(9) = [24.09536108983478_dp, 19.58471290357545_dp, 15.31252666197908_dp, &
            11.43097492799104_dp, 8.11139854817653_dp, 5.48188943900634_dp, 3.56141166444303_dp, &
            2.25387368753582_dp, 1.40692963414258_dp]
        real(dp), parameter :: r_kou(9) = [24.92369285590213_dp, 20.89311531526282_dp, 17.19665738110039_dp, &
            13.89187957492166_dp, 11.01447989208591_dp, 8.57473116751142_dp, 6.55877051935891_dp, &
            4.93346539894281_dp, 3.65301719753814_dp]
        real(dp), parameter :: r_dd(9) = [26.68921723669877_dp, 23.10239894666318_dp, 19.80920487627228_dp, &
            16.82631519892724_dp, 14.16067599484819_dp, 11.80984649969003_dp, 9.76308682613432_dp, &
            8.00293204899856_dp, 6.50699498006647_dp]
        real(dp), parameter :: r_dm(9) = [29.51588025486524_dp, 26.15458423794635_dp, 23.03309161446014_dp, &
            20.16323978326094_dp, 17.55108566697959_dp, 15.19679076617082_dp, 13.09497448522708_dp, &
            11.23543169317440_dp, 9.60408485859807_dp]
        real(dp), parameter :: r_dh(9) = [24.92274397051132_dp, 20.76741192721722_dp, 16.88566235532555_dp, &
            13.35253745981177_dp, 10.23797879400735_dp, 7.59456341353477_dp, 5.44590347336794_dp, &
            3.77981366871514_dp, 2.54950684204280_dp]

        call check('nig', cfm_model(cfm_nig, [15.0_dp, -5.0_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp]), r_nig)
        call check('cgmy', cfm_model(cfm_cgmy, [0.5_dp, 5.0_dp, 10.0_dp, 0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp]), r_cgmy)
        call check('meixner', cfm_model(cfm_meixner, [0.2_dp, -0.1_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp]), r_meixner)
        call check('kou', cfm_model(cfm_kou, [0.2_dp, 0.5_dp, 0.3_dp, 25.0_dp, 10.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp]), r_kou)
        call check('displaced', cfm_model(cfm_displaced, [0.2_dp, 50.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp]), r_dd)
        call check('displaced_merton', cfm_model(cfm_displaced_merton, [0.2_dp, 50.0_dp, 0.5_dp, -0.1_dp, 0.25_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]), r_dm)
        call check('double_heston', cfm_model(cfm_double_heston, [0.025_dp, 3.0_dp, 0.025_dp, 0.25_dp, -0.6_dp, &
            0.015_dp, 0.8_dp, 0.015_dp, 0.5_dp, -0.3_dp]), r_dh)
    end subroutine against_r

    subroutine check(name, m, ref)
        character(*), intent(in) :: name
        type(cfm_model), intent(in) :: m
        real(dp), intent(in) :: ref(9)
        real(dp) :: pr(9)
        integer :: st(9), j

        call cfm_price_strip(m, 1.0_dp, f, d, [(qf_call, j = 1, 9)], ks, pr, st)
        if (any(st /= qf_ok)) error stop 'price status'
        print '(a,a,a,es10.2)', 'against R, ', name, ': largest difference', maxval(abs(pr - ref))
        if (maxval(abs(pr - ref)) > 2.0e-6_dp) error stop 'R reference'
    end subroutine check

    subroutine martingale()
        type(cfm_model) :: ms(5)
        complex(dp) :: phi
        integer :: i, st

        ms(1) = cfm_model(cfm_nig, [15.0_dp, -5.0_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        ms(2) = cfm_model(cfm_cgmy, [0.5_dp, 5.0_dp, 10.0_dp, 1.4_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        ms(3) = cfm_model(cfm_cgmy, [0.5_dp, 5.0_dp, 10.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        ms(4) = cfm_model(cfm_meixner, [0.2_dp, -0.1_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        ms(5) = cfm_model(cfm_double_heston, [0.025_dp, 3.0_dp, 0.025_dp, 0.25_dp, -0.6_dp, 0.015_dp, 0.8_dp, &
            0.015_dp, 0.5_dp, -0.3_dp])
        do i = 1, 5
            call cfm_cf(ms(i), (0.0_dp, -1.0_dp), 2.0_dp, phi, st)
            if (st /= qf_ok .or. abs(phi - 1) > 1.0e-12_dp) error stop 'phi(-i) /= 1'
            call cfm_cf(ms(i), (0.0_dp, 0.0_dp), 2.0_dp, phi, st)
            if (st /= qf_ok .or. abs(phi - 1) > 1.0e-12_dp) error stop 'phi(0) /= 1'
        end do
    end subroutine martingale

    subroutine heston_limits()
        type(heston_parameters) :: h
        type(heston_result) :: hr(9)
        type(cfm_model) :: m
        real(dp) :: pr(9), e1, e2
        integer :: st(9), j

        h = heston_parameters(0.03_dp, 2.0_dp, 0.04_dp, 0.7_dp, -0.7_dp)
        hr = heston_price(qf_put, 100.0_dp, ks, 1.5_dp, 0.05_dp, 0.02_dp, h, 1.0e-10_dp)
        m = cfm_model(cfm_double_heston, [0.03_dp, 2.0_dp, 0.04_dp, 0.7_dp, -0.7_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
            0.5_dp, 0.0_dp])
        call cfm_price_strip(m, 1.5_dp, 100*exp(0.045_dp), exp(-0.075_dp), [(qf_put, j = 1, 9)], ks, pr, st)
        e1 = maxval(abs(pr - hr%price))
        m = cfm_model(cfm_double_heston, [0.01_dp, 2.0_dp, 0.015_dp, 0.7_dp, -0.7_dp, 0.02_dp, 2.0_dp, 0.025_dp, &
            0.7_dp, -0.7_dp])
        call cfm_price_strip(m, 1.5_dp, 100*exp(0.045_dp), exp(-0.075_dp), [(qf_put, j = 1, 9)], ks, pr, st)
        e2 = maxval(abs(pr - hr%price))
        print '(a,2es10.2)', 'double Heston against Heston: zero second factor, split factors', e1, e2
        if (e1 > 1.0e-8_dp .or. e2 > 1.0e-8_dp) error stop 'Heston limit'
    end subroutine heston_limits

    subroutine cgmy_limits()
        type(vg_parameters) :: v
        type(vg_result) :: vr
        type(cfm_model) :: m
        real(dp) :: s, g, mm, pr(9), pa(9), pb(9), e
        integer :: st(9), j

        v = vg_parameters(0.2_dp, 0.3_dp, -0.15_dp)
        s = sqrt(v%theta**2*v%nu**2/4 + v%sigma**2*v%nu/2)
        g = 1/(s - v%theta*v%nu/2)
        mm = 1/(s + v%theta*v%nu/2)
        m = cfm_model(cfm_cgmy, [1/v%nu, g, mm, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 0.75_dp, 100*exp(0.03_dp*0.75_dp), exp(-0.04_dp*0.75_dp), [(qf_call, j = 1, 9)], &
            ks, pr, st)
        e = 0
        do j = 1, 9
            vr = variance_gamma_price(qf_call, 100.0_dp, ks(j), 0.75_dp, 0.04_dp, 0.01_dp, v, 1.0e-10_dp)
            e = max(e, abs(vr%price - pr(j)))
        end do
        print '(a,es10.2)', 'CGMY with Y = 0 against variance gamma:', e
        if (e > 1.0e-7_dp) error stop 'CGMY Y = 0'
        m = cfm_model(cfm_cgmy, [0.5_dp, 5.0_dp, 10.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 1.0_dp, f, d, [(qf_call, j = 1, 9)], ks, pr, st)
        m%p(4) = 1 - 1.0e-4_dp
        call cfm_price_strip(m, 1.0_dp, f, d, [(qf_call, j = 1, 9)], ks, pa, st)
        m%p(4) = 1 + 1.0e-4_dp
        call cfm_price_strip(m, 1.0_dp, f, d, [(qf_call, j = 1, 9)], ks, pb, st)
        e = maxval(abs(pr - (pa + pb)/2))
        print '(a,es10.2)', 'CGMY at Y = 1 against the mean of Y = 1 -+ 0.0001:', e
        if (e > 1.0e-6_dp) error stop 'CGMY Y = 1'
    end subroutine cgmy_limits

    subroutine kou_limits()
        type(heston_result) :: hr(9)
        type(cfm_model) :: m
        real(dp) :: pr(9), e
        integer :: st(9), j

        ! lambda = 0: Black-Scholes
        m = cfm_model(cfm_kou, [0.25_dp, 0.0_dp, 0.3_dp, 25.0_dp, 10.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 0.5_dp, 100*exp(0.0125_dp), exp(-0.02_dp), [(qf_put, j = 1, 9)], ks, pr, st)
        e = maxval(abs(pr - black_price(qf_put, 100*exp(0.0125_dp), ks, exp(-0.02_dp), 0.25_dp*sqrt(0.5_dp))))
        print '(a,es10.2)', 'Kou with no jumps against Black-Scholes:', e
        if (e > 1.0e-9_dp) error stop 'Kou lambda = 0'
        ! Bates with double-exponential jumps and constant variance
        m = cfm_model(cfm_kou, [0.18_dp, 1.5_dp, 0.35_dp, 12.0_dp, 6.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 0.5_dp, 100*exp(0.0125_dp), exp(-0.02_dp), [(qf_put, j = 1, 9)], ks, pr, st)
        hr = bates_double_exp_price(qf_put, 100.0_dp, ks, 0.5_dp, 0.04_dp, 0.015_dp, &
            heston_parameters(0.18_dp**2, 1.0_dp, 0.18_dp**2, 0.0_dp, 0.0_dp), &
            bates_double_exp_jumps(1.5_dp, 1/12.0_dp, 1/6.0_dp, 0.35_dp), 1.0e-10_dp)
        e = maxval(abs(pr - hr%price))
        print '(a,es10.2)', 'Kou against Bates double-exponential with constant variance:', e
        if (any(hr%status /= qf_ok) .or. e > 1.0e-7_dp) error stop 'Kou against Bates'
    end subroutine kou_limits

    subroutine displaced_limits()
        type(merton_result) :: mr
        type(cfm_model) :: m
        real(dp) :: pr(9), pb(9), e, fw, df
        integer :: st(9), j

        fw = 100*exp(0.0125_dp)
        df = exp(-0.02_dp)
        ! d = 0: Black-Scholes
        m = cfm_model(cfm_displaced, [0.25_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 0.5_dp, fw, df, [(qf_put, j = 1, 9)], ks, pr, st)
        e = maxval(abs(pr - black_price(qf_put, fw, ks, df, 0.25_dp*sqrt(0.5_dp))))
        print '(a,es10.2)', 'displaced with d = 0 against Black-Scholes:', e
        if (e > 1.0e-9_dp) error stop 'displaced d = 0'
        ! d = 40: Black on F + d, K + d
        m%p(2) = 40
        call cfm_price_strip(m, 0.5_dp, fw, df, [(qf_put, j = 1, 9)], ks, pr, st)
        e = maxval(abs(pr - black_price(qf_put, fw + 40, ks + 40, df, 0.25_dp*sqrt(0.5_dp))))
        print '(a,es10.2)', 'displaced with d = 40 against shifted Black:', e
        if (e > 1.0e-9_dp) error stop 'displaced d = 40'
        ! displaced Merton with no jumps is displaced
        m = cfm_model(cfm_displaced_merton, [0.25_dp, 40.0_dp, 0.0_dp, -0.1_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 0.5_dp, fw, df, [(qf_put, j = 1, 9)], ks, pb, st)
        e = maxval(abs(pr - pb))
        print '(a,es10.2)', 'displaced Merton with no jumps against displaced:', e
        if (e > 1.0e-9_dp) error stop 'displaced Merton lambda = 0'
        ! d = 0: Merton (qf_merton)
        m = cfm_model(cfm_displaced_merton, [0.2_dp, 0.0_dp, 0.8_dp, -0.12_dp, 0.18_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 0.5_dp, fw, df, [(qf_call, j = 1, 9)], ks, pr, st)
        e = 0
        do j = 1, 9
            mr = merton_european(qf_call, 100.0_dp, ks(j), 0.5_dp, 0.04_dp, 0.015_dp, &
                merton_parameters(0.2_dp, 0.8_dp, -0.12_dp, 0.18_dp))
            e = max(e, abs(mr%price - pr(j)))
        end do
        print '(a,es10.2)', 'displaced Merton with d = 0 against qf_merton:', e
        if (e > 1.0e-8_dp) error stop 'displaced Merton d = 0'
        ! strikes at or below -d: calls are forwards, puts worthless
        m = cfm_model(cfm_displaced, [0.25_dp, -60.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp])
        call cfm_price_strip(m, 0.5_dp, fw, df, [qf_call, qf_put], [50.0_dp, 60.0_dp], pr(1:2), st(1:2))
        if (any(st(1:2) /= qf_ok) .or. abs(pr(1) - df*(fw - 50)) > 1.0e-12_dp .or. pr(2) /= 0) &
            error stop 'displaced strikes below the floor'
    end subroutine displaced_limits

    subroutine gh_checks()
        real(dp), parameter :: r_hyp(9) = [24.37404100182289_dp, 20.00949892823837_dp, 15.89410449638295_dp, &
            12.13259125073129_dp, 8.83818117730041_dp, 6.10918294065373_dp, 3.99736526203484_dp, &
            2.48297900994228_dp, 1.47642737550129_dp]
        real(dp), parameter :: r_gh(9) = [24.25733880053630_dp, 19.82590856257631_dp, 15.62758152429236_dp, &
            11.77827810425498_dp, 8.41142510925151_dp, 5.64893737388196_dp, 3.55681375921936_dp, &
            2.10875066086773_dp, 1.19098645514183_dp]
        real(dp), parameter :: r_gh2(9) = [21.96373550313317_dp, 17.80128115908752_dp, 13.97658109229485_dp, &
            10.57741378823841_dp, 7.68358539610090_dp, 5.34799812574029_dp, 3.57590658115850_dp, &
            2.31442787707733_dp, 1.46544643807337_dp]
        complex(dp) :: z(6), exact
        type(cfm_model) :: m, nig
        real(dp), parameter :: ts3(3) = [0.1_dp, 0.5_dp, 2.0_dp]
        real(dp) :: pr(9), pn(9), e, t
        integer :: st(9), j, l

        ! K_{1/2} and K_{3/2} in closed form at complex arguments
        z = [(0.003_dp, 0.0_dp), (0.2_dp, 0.15_dp), (1.0_dp, -2.0_dp), (3.0_dp, 25.0_dp), (40.0_dp, -7.0_dp), &
            (0.05_dp, 3.0_dp)]
        e = 0
        do j = 1, 6
            exact = sqrt(pi_/(2*z(j)))
            e = max(e, abs(cfm_bessel_kve(0.5_dp, z(j))/exact - 1), abs(cfm_bessel_kve(-0.5_dp, z(j))/exact - 1), &
                abs(cfm_bessel_kve(1.5_dp, z(j))/(exact*(1 + 1/z(j))) - 1))
        end do
        print '(a,es10.2)', 'Bessel K_{1/2}, K_{3/2} at complex z against closed form: largest relative error', e
        if (e > 1.0e-12_dp) error stop 'Bessel K'
        ! against R: hyperbolic (lambda = 1) and lambda = 1/2 at T = 1
        call check('hyperbolic', cfm_model(cfm_gh, [1.0_dp, 15.0_dp, -5.0_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp]), r_hyp)
        call check('gh lambda = 1/2', cfm_model(cfm_gh, [0.5_dp, 15.0_dp, -5.0_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp]), r_gh)
        ! lambda = 3/2 at T = 1/2, r = 0.03, q = 0.01 (delta scales with T)
        m = cfm_model(cfm_gh, [1.5_dp, 12.0_dp, -4.0_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        call cfm_price_strip(m, 0.5_dp, 100*exp(0.01_dp), exp(-0.015_dp), [(qf_call, j = 1, 9)], ks, pr, st)
        print '(a,es10.2)', 'against R, gh lambda = 3/2, T = 1/2: largest difference', maxval(abs(pr - r_gh2))
        if (any(st /= qf_ok) .or. maxval(abs(pr - r_gh2)) > 2.0e-6_dp) error stop 'GH at T = 1/2'
        ! lambda = -1/2 is NIG
        e = 0
        do l = 1, 3
            t = ts3(l)
            m = cfm_model(cfm_gh, [-0.5_dp, 12.0_dp, -4.0_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
            nig = cfm_model(cfm_nig, [12.0_dp, -4.0_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                0.0_dp])
            call cfm_price_strip(m, t, 100*exp(0.02_dp*t), exp(-0.03_dp*t), [(qf_put, j = 1, 9)], ks, pr, st)
            call cfm_price_strip(nig, t, 100*exp(0.02_dp*t), exp(-0.03_dp*t), [(qf_put, j = 1, 9)], ks, pn, st)
            e = max(e, maxval(abs(pr - pn)))
        end do
        print '(a,es10.2)', 'GH with lambda = -1/2 against NIG at T = 0.1, 0.5, 2:', e
        if (e > 1.0e-9_dp) error stop 'GH lambda = -1/2'
    end subroutine gh_checks

    subroutine calibration()
        type(cfm_slice), allocatable :: sl(:)
        type(cfm_fit_result) :: fit
        type(cfm_model) :: nig
        real(dp), parameter :: dh_true(10) = [0.02_dp, 6.0_dp, 0.012_dp, 0.6_dp, -0.8_dp, 0.015_dp, 0.4_dp, &
            0.025_dp, 0.3_dp, -0.5_dp]
        real(dp) :: dh_rmse, other
        integer :: i, st(9)

        call read_chain('fixtures/cf_models_chain.txt', sl)
        fit = cfm_calibrate(cfm_double_heston, sl, [0.025_dp, 4.0_dp, 0.02_dp, 0.5_dp, -0.6_dp, 0.01_dp, 0.6_dp, &
            0.02_dp, 0.4_dp, -0.4_dp], [1.0e-4_dp, 1.0_dp, 1.0e-4_dp, 0.05_dp, -0.99_dp, 1.0e-4_dp, 0.01_dp, &
            1.0e-4_dp, 0.05_dp, -0.99_dp], [0.5_dp, 40.0_dp, 0.5_dp, 3.0_dp, 0.99_dp, 0.5_dp, 1.5_dp, 0.5_dp, &
            3.0_dp, 0.99_dp], 200)
        dh_rmse = fit%rmse_vol
        print '(a,i0,a,es10.2)', 'double Heston on its R chain: ', fit%iterations, ' iterations, rmse vol', dh_rmse
        print '(a,10f8.4)', '  fitted', fit%model%p
        print '(a,10f8.4)', '  true  ', dh_true
        if (fit%status /= qf_ok .or. dh_rmse > 1.0e-5_dp) error stop 'double Heston calibration'
        if (maxval(abs(fit%model%p - dh_true)/[0.02_dp, 6.0_dp, 0.012_dp, 0.6_dp, 1.0_dp, 0.015_dp, 0.4_dp, &
            0.025_dp, 0.3_dp, 1.0_dp]) > 0.05_dp) error stop 'double Heston parameters'
        fit = cfm_calibrate(cfm_double_heston, sl, [0.02_dp, 2.0_dp, 0.03_dp, 0.5_dp, -0.7_dp, 0.0_dp, 1.0_dp, &
            0.0_dp, 0.5_dp, 0.0_dp], [1.0e-4_dp, 0.05_dp, 1.0e-4_dp, 0.05_dp, -0.99_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
            0.5_dp, 0.0_dp], [0.5_dp, 20.0_dp, 0.5_dp, 3.0_dp, 0.99_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.0_dp], 200)
        print '(a,es10.2)', 'Heston on the double Heston chain: rmse vol', fit%rmse_vol
        other = fit%rmse_vol
        fit = cfm_calibrate(cfm_nig, sl, [10.0_dp, -4.0_dp, 0.2_dp], [0.5_dp, -50.0_dp, 0.005_dp], &
            [100.0_dp, 50.0_dp, 5.0_dp], 200)
        print '(a,es10.2,a,3f9.4)', 'NIG: rmse vol', fit%rmse_vol, ', alpha beta delta', fit%model%p(1:3)
        other = min(other, fit%rmse_vol)
        nig = fit%model
        fit = cfm_calibrate(cfm_cgmy, sl, [0.5_dp, 5.0_dp, 10.0_dp, 0.5_dp], [1.0e-3_dp, 0.1_dp, 1.01_dp, 0.0_dp], &
            [50.0_dp, 100.0_dp, 100.0_dp, 1.95_dp], 200)
        print '(a,es10.2,a,4f9.4)', 'CGMY: rmse vol', fit%rmse_vol, ', C G M Y', fit%model%p(1:4)
        other = min(other, fit%rmse_vol)
        fit = cfm_calibrate(cfm_meixner, sl, [0.2_dp, -0.5_dp, 1.0_dp], [0.01_dp, -3.1_dp, 0.01_dp], &
            [3.0_dp, 3.1_dp, 50.0_dp], 200)
        print '(a,es10.2,a,3f9.4)', 'Meixner: rmse vol', fit%rmse_vol, ', alpha beta delta', fit%model%p(1:3)
        other = min(other, fit%rmse_vol)
        fit = cfm_calibrate(cfm_kou, sl, [0.15_dp, 1.0_dp, 0.3_dp, 20.0_dp, 8.0_dp], [0.01_dp, 0.0_dp, 0.0_dp, &
            1.5_dp, 0.5_dp], [1.0_dp, 20.0_dp, 1.0_dp, 200.0_dp, 100.0_dp], 200)
        print '(a,es10.2,a,5f9.4)', 'Kou: rmse vol', fit%rmse_vol, ', sigma lambda p eta1 eta2', fit%model%p(1:5)
        other = min(other, fit%rmse_vol)
        fit = cfm_calibrate(cfm_displaced, sl, [0.1_dp, 100.0_dp], [0.005_dp, -50.0_dp], [2.0_dp, 500.0_dp], 200)
        print '(a,es10.2,a,2f9.4)', 'displaced: rmse vol', fit%rmse_vol, ', sigma d', fit%model%p(1:2)
        other = min(other, fit%rmse_vol)
        fit = cfm_calibrate(cfm_displaced_merton, sl, [0.1_dp, 100.0_dp, 0.5_dp, -0.1_dp, 0.15_dp], &
            [0.001_dp, -50.0_dp, 0.0_dp, -1.0_dp, 0.01_dp], [2.0_dp, 500.0_dp, 20.0_dp, 0.5_dp, 1.0_dp], 200)
        print '(a,es10.2,a,5f9.4)', 'displaced Merton: rmse vol', fit%rmse_vol, ', sigma d lambda muJ sigmaJ', &
            fit%model%p(1:5)
        other = min(other, fit%rmse_vol)
        fit = cfm_calibrate(cfm_gh, sl, [1.0_dp, 10.0_dp, -4.0_dp, 0.2_dp], [-5.0_dp, 0.5_dp, -50.0_dp, 0.005_dp], &
            [5.0_dp, 100.0_dp, 50.0_dp, 5.0_dp], 200)
        print '(a,es10.2,a,4f9.4)', 'GH: rmse vol', fit%rmse_vol, ', lambda alpha beta delta', fit%model%p(1:4)
        other = min(other, fit%rmse_vol)
        if (other < 100*dh_rmse) error stop 'one-factor models should fit the two-factor chain worse'
        ! NIG recovers its own prices
        do i = 1, size(sl)
            call cfm_price_strip(nig, sl(i)%maturity, sl(i)%forward, sl(i)%discount, sl(i)%side, sl(i)%strike, &
                sl(i)%price, st(1:size(sl(i)%strike)))
        end do
        fit = cfm_calibrate(cfm_nig, sl, [10.0_dp, -4.0_dp, 0.2_dp], [0.5_dp, -50.0_dp, 0.005_dp], &
            [100.0_dp, 50.0_dp, 5.0_dp], 200)
        print '(a,es10.2,a,es10.2)', 'NIG on its own prices: rmse vol', fit%rmse_vol, ', parameter error', &
            maxval(abs(fit%model%p(1:3) - nig%p(1:3))/abs(nig%p(1:3)))
        if (fit%rmse_vol > 1.0e-7_dp .or. maxval(abs(fit%model%p(1:3) - nig%p(1:3))/abs(nig%p(1:3))) > 1.0e-4_dp) &
            error stop 'NIG recovery'
    end subroutine calibration

    ! "spot", "rate", "yield" and "option T C|P K price" lines.
    subroutine read_chain(file, sl)
        character(*), intent(in) :: file
        type(cfm_slice), allocatable, intent(out) :: sl(:)
        character(len=256) :: line, key
        character(len=8) :: kind
        real(dp) :: spot, rate, yield, t, k, p
        real(dp), allocatable :: ts(:), kk(:), pp(:)
        integer, allocatable :: sd(:)
        integer :: u, io, i, n

        allocate(ts(0), kk(0), pp(0), sd(0))
        open(newunit=u, file=file, status='old', action='read')
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            read(line, *) key
            select case (trim(key))
            case ('spot')
                read(line, *) key, spot
            case ('rate')
                read(line, *) key, rate
            case ('yield')
                read(line, *) key, yield
            case ('option')
                read(line, *) key, t, kind, k, p
                ts = [ts, t]
                kk = [kk, k]
                pp = [pp, p]
                sd = [sd, merge(qf_call, qf_put, kind == 'C')]
            end select
        end do
        close(u)
        allocate(sl(0))
        do i = 1, size(ts)
            if (any(ts(1:i-1) == ts(i))) cycle
            n = count(ts == ts(i))
            sl = [sl, cfm_slice(ts(i), spot*exp((rate - yield)*ts(i)), exp(-rate*ts(i)), pack(sd, ts == ts(i)), &
                pack(kk, ts == ts(i)), pack(pp, ts == ts(i)))]
        end do
    end subroutine read_chain
end program test_cf_models

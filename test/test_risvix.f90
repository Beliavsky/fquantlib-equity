! RISVIX step 1 (qf_risvix):
! - Mittag-Leffler E_{alpha,beta}(-x) against 260-digit mpmath series values
!   (alpha 0.55 to 1, beta 1, 2 and alpha, x 0.3 to 25), and against
!   e^(-x), (1 - e^(-x))/x at alpha = 1;
! - the recurrence E_{a,b}(z) = 1/Gamma(b) + z E_{a,a+b}(z);
! - per-date state fit and the profiled (alpha, kappa) fit recover a synthetic
!   term-structure panel exactly, and the Markovian fit is worse on it;
! - options: the transform in the deterministic limit; its first two
!   cumulants (finite differences of log f) against the closed-form mean and
!   the quadrature variance, rough with jumps; at alpha = 1 against an RK4
!   solve of the Markovian Riccati ODEs; Markovian VIX futures and calls
!   against Euler Monte Carlo of (V, theta, jumps); COS convergence; the
!   future at 0; recovery of (sigma_V, sigma_theta, lambda, mu) from
!   synthetic VIX options.
program test_risvix
    use qf_equity, only: dp, qf_ok, qf_call, qf_put
    use qf_risvix
    implicit none
    real(dp), parameter :: pi_ = acos(-1.0_dp)
    integer, parameter :: nref = 60
    real(dp), parameter :: ref(4, nref) = reshape([ &
        [0.55_dp, 1.0_dp, 0.3_dp, 0.73317933083265791_dp], &
        [0.55_dp, 1.0_dp, 2.0_dp, 0.2457108013854201_dp], &
        [0.55_dp, 1.0_dp, 8.0_dp, 0.064438255526724063_dp], &
        [0.55_dp, 1.0_dp, 25.0_dp, 0.020456692839281771_dp], &
        [0.55_dp, 2.0_dp, 0.3_dp, 0.81726104312899814_dp], &
        [0.55_dp, 2.0_dp, 2.0_dp, 0.38256673147132209_dp], &
        [0.55_dp, 2.0_dp, 8.0_dp, 0.12731766077191462_dp], &
        [0.55_dp, 2.0_dp, 25.0_dp, 0.043692295531451485_dp], &
        [0.55_dp, 0.55_dp, 0.3_dp, 0.38316280449270111_dp], &
        [0.55_dp, 0.55_dp, 2.0_dp, 0.058993205672528025_dp], &
        [0.55_dp, 0.55_dp, 8.0_dp, 0.0044554422351275917_dp], &
        [0.55_dp, 0.55_dp, 25.0_dp, 0.00045259101805145475_dp], &
        [0.7_dp, 1.0_dp, 0.3_dp, 0.73154067570065075_dp], &
        [0.7_dp, 1.0_dp, 2.0_dp, 0.21378672701529727_dp], &
        [0.7_dp, 1.0_dp, 8.0_dp, 0.04606999238536238_dp], &
        [0.7_dp, 1.0_dp, 25.0_dp, 0.013806344377169999_dp], &
        [0.7_dp, 2.0_dp, 0.3_dp, 0.83242327082022613_dp], &
        [0.7_dp, 2.0_dp, 2.0_dp, 0.39683827965104413_dp], &
        [0.7_dp, 2.0_dp, 8.0_dp, 0.12866192138243878_dp], &
        [0.7_dp, 2.0_dp, 25.0_dp, 0.043489794580437572_dp], &
        [0.7_dp, 0.7_dp, 0.3_dp, 0.50431812480151068_dp], &
        [0.7_dp, 0.7_dp, 2.0_dp, 0.077358224338521228_dp], &
        [0.7_dp, 0.7_dp, 8.0_dp, 0.0044010656431003354_dp], &
        [0.7_dp, 0.7_dp, 25.0_dp, 0.00039889960023714226_dp], &
        [0.9_dp, 1.0_dp, 0.3_dp, 0.73584527664843058_dp], &
        [0.9_dp, 1.0_dp, 2.0_dp, 0.16352830001693005_dp], &
        [0.9_dp, 1.0_dp, 8.0_dp, 0.017095144580796809_dp], &
        [0.9_dp, 1.0_dp, 25.0_dp, 0.0045121471218401898_dp], &
        [0.9_dp, 2.0_dp, 0.3_dp, 0.8533749195002029_dp], &
        [0.9_dp, 2.0_dp, 2.0_dp, 0.41896056446508772_dp], &
        [0.9_dp, 2.0_dp, 8.0_dp, 0.12737741429596877_dp], &
        [0.9_dp, 2.0_dp, 25.0_dp, 0.041680754337726289_dp], &
        [0.9_dp, 0.9_dp, 0.3_dp, 0.66532303683405558_dp], &
        [0.9_dp, 0.9_dp, 2.0_dp, 0.11059802429320848_dp], &
        [0.9_dp, 0.9_dp, 8.0_dp, 0.0025808143045736159_dp], &
        [0.9_dp, 0.9_dp, 25.0_dp, 0.00017468551917377775_dp], &
        [0.99_dp, 1.0_dp, 0.3_dp, 0.74023850142995858_dp], &
        [0.99_dp, 1.0_dp, 2.0_dp, 0.13821728069806403_dp], &
        [0.99_dp, 1.0_dp, 8.0_dp, 0.0020917316290584047_dp], &
        [0.99_dp, 1.0_dp, 25.0_dp, 0.00043846033679165055_dp], &
        [0.99_dp, 2.0_dp, 0.3_dp, 0.86288497308249714_dp], &
        [0.99_dp, 2.0_dp, 2.0_dp, 0.43090282343436373_dp], &
        [0.99_dp, 2.0_dp, 8.0_dp, 0.12526689630972474_dp], &
        [0.99_dp, 2.0_dp, 25.0_dp, 0.040193773866606593_dp], &
        [0.99_dp, 0.99_dp, 0.3_dp, 0.73352060960897252_dp], &
        [0.99_dp, 0.99_dp, 2.0_dp, 0.1325004592158525_dp], &
        [0.99_dp, 0.99_dp, 8.0_dp, 0.00062269988269064595_dp], &
        [0.99_dp, 0.99_dp, 25.0_dp, 1.9009602985442287e-5_dp], &
        [1.0_dp, 1.0_dp, 0.3_dp, 0.74081822068171787_dp], &
        [1.0_dp, 1.0_dp, 2.0_dp, 0.13533528323661269_dp], &
        [1.0_dp, 1.0_dp, 8.0_dp, 0.00033546262790251184_dp], &
        [1.0_dp, 1.0_dp, 25.0_dp, 1.3887943864964021e-11_dp], &
        [1.0_dp, 2.0_dp, 0.3_dp, 0.86393926439427378_dp], &
        [1.0_dp, 2.0_dp, 2.0_dp, 0.43233235838169365_dp], &
        [1.0_dp, 2.0_dp, 8.0_dp, 0.12495806717151219_dp], &
        [1.0_dp, 2.0_dp, 25.0_dp, 0.039999999999444482_dp], &
        [1.0_dp, 1.0_dp, 0.3_dp, 0.74081822068171787_dp], &
        [1.0_dp, 1.0_dp, 2.0_dp, 0.13533528323661269_dp], &
        [1.0_dp, 1.0_dp, 8.0_dp, 0.00033546262790251184_dp], &
        [1.0_dp, 1.0_dp, 25.0_dp, 1.3887943864964021e-11_dp]], [4, nref])
    real(dp) :: e, err, err2, a, b, x
    integer :: i

    ! The contour rule is limited to ~5e-11 by rounding near the branch cut
    ! when alpha -> 1 and beta <= 1; beta = 2 (the term-structure weight) to ~1e-13.
    err = 0
    err2 = 0
    do i = 1, nref
        e = risvix_ml(ref(1,i), ref(2,i), ref(3,i))
        err = max(err, abs(e - ref(4,i))/max(abs(ref(4,i)), 1.0e-3_dp))
        if (ref(2,i) == 2) err2 = max(err2, abs(e - ref(4,i))/abs(ref(4,i)))
    end do
    print '(a,es10.2,a,es10.2)', 'Mittag-Leffler against mpmath (60 values): largest relative error', err, &
        '; beta = 2:', err2
    if (.not. (err <= 1.0e-10_dp .and. err2 <= 1.0e-12_dp)) error stop 'Mittag-Leffler against mpmath'
    err = 0
    do i = 1, 40
        x = 0.05_dp*i**1.5_dp
        err = max(err, abs(risvix_ml(1.0_dp, 1.0_dp, x) - exp(-x)), abs(risvix_ml(1.0_dp, 2.0_dp, x) - (1 - exp(-x))/x))
    end do
    print '(a,es10.2)', 'alpha = 1 against exponentials: largest error', err
    if (.not. (err <= 1.0e-13_dp)) error stop 'alpha = 1'
    err = 0
    do i = 1, 30
        a = 0.52_dp + 0.016_dp*i
        b = merge(1.0_dp, 2.0_dp, mod(i, 2) == 0)
        x = 0.1_dp*i
        err = max(err, abs(risvix_ml(a, b, x) - (1/gamma(b) - x*risvix_ml(a, a + b, x))))
    end do
    print '(a,es10.2)', 'recurrence E(a,b) = 1/Gamma(b) + z E(a,a+b): largest error', err
    if (.not. (err <= 1.0e-10_dp)) error stop 'recurrence'
    call synthetic()
    call deterministic()
    call cumulant_check()
    call markov_ode()
    call markov_mc()
    call cos_and_parity()
    call option_recovery()
    print '(a)', 'test_risvix: all passed'
contains
    subroutine synthetic()
        integer, parameter :: nd = 300
        real(dp), parameter :: tau(4) = [9.0_dp, 30.0_dp, 93.0_dp, 183.0_dp]/365
        real(dp) :: vix(nd, 4), v(nd), th(nd), u, sse
        type(risvix_term_fit_result) :: fit, lzz
        integer :: d

        do d = 1, nd
            u = real(d, dp)/nd
            v(d) = (0.11_dp + 0.25_dp*u**2 + 0.08_dp*sin(9*u))**2
            th(d) = (0.17_dp + 0.06_dp*cos(5*u))**2
            vix(d,:) = risvix_vix(0.82_dp, 5.5_dp, v(d), th(d), tau)
        end do
        call risvix_state_fit(risvix_weight(0.82_dp, 5.5_dp, tau), vix(7,:), u, x, sse)
        print '(a,2es10.2,es10.2)', 'state fit at the true (alpha, kappa): relative errors, sse', &
            abs(u/v(7) - 1), abs(x/th(7) - 1), sse
        if (.not. (abs(u/v(7) - 1) <= 1.0e-9_dp .and. abs(x/th(7) - 1) <= 1.0e-9_dp)) error stop 'state fit'
        fit = risvix_term_fit(vix, tau)
        lzz = risvix_term_fit(vix, tau, fix_alpha=1.0_dp)
        print '(a,f9.6,a,f9.5,a,es10.2,a,i0)', 'RISVIX fit: alpha', fit%alpha, ', kappa', fit%kappa, ', level mse', &
            fit%mse(1), ', evaluations ', fit%evaluations
        print '(a,f9.5,a,3es10.2)', 'Markovian fit: kappa', lzz%kappa, ', level, slope, curvature mse', lzz%mse
        if (fit%status /= qf_ok .or. lzz%status /= qf_ok) error stop 'status'
        if (.not. (abs(fit%alpha - 0.82_dp) <= 1.0e-5_dp .and. abs(fit%kappa/5.5_dp - 1) <= 1.0e-4_dp)) &
            error stop 'term-structure recovery'
        if (.not. (maxval(abs(fit%v/v - 1)) <= 1.0e-4_dp .and. fit%mse(1) <= 1.0e-12_dp)) error stop 'state recovery'
        if (.not. (lzz%mse(1) > 1.0e3_dp*max(fit%mse(1), 1.0e-15_dp))) error stop 'Markovian should fit worse'
    end subroutine synthetic

    subroutine deterministic()
        type(risvix_parameters) :: m
        complex(dp) :: f(3)
        real(dp) :: c(2), e

        m = risvix_parameters(0.75_dp, 6.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.02_dp)
        c = risvix_cumulants(m, 0.03_dp, 0.05_dp, 0.2_dp)
        call risvix_transform(m, 0.03_dp, 0.05_dp, 0.2_dp, [(0.0_dp, 3.0_dp), (1.0_dp, 0.0_dp), &
            (0.0_dp, 40.0_dp)], f)
        e = maxval(abs(f - exp([(0.0_dp, 3.0_dp), (1.0_dp, 0.0_dp), (0.0_dp, 40.0_dp)]*c(1))))
        print '(a,es10.2,a,es10.2)', 'no volatility or jumps: |f - exp(u mean)|', e, ', variance', c(2)
        if (.not. (e <= 1.0e-6_dp .and. c(2) == 0)) error stop 'deterministic transform'
    end subroutine deterministic

    subroutine cumulant_check()
        type(risvix_parameters) :: m
        complex(dp) :: f(3)
        real(dp) :: c(2), k1, k2, hu, e1, e2
        integer :: l, spy

        m = risvix_parameters(0.72_dp, 6.5_dp, 0.9_dp, 0.35_dp, 2.5_dp, 0.018_dp)
        c = risvix_cumulants(m, 0.03_dp, 0.045_dp, 0.25_dp)
        hu = 0.02_dp
        do l = 1, 2
            spy = merge(365, 2920, l == 1)
            call risvix_transform(m, 0.03_dp, 0.045_dp, 0.25_dp, cmplx([-hu, 0.0_dp, hu], 0.0_dp, dp), f, spy)
            k1 = real(log(f(3)) - log(f(1)), dp)/(2*hu)
            k2 = real(log(f(3)) - 2*log(f(2)) + log(f(1)), dp)/hu**2
            e1 = abs(k1/c(1) - 1)
            e2 = abs(k2/c(2) - 1)
            print '(a,i0,a,2es12.4,a,2es10.2)', 'rough cumulants, ', spy, ' steps/yr: transform', k1, k2, &
                '; relative errors', e1, e2
        end do
        print '(4x,a,2es12.4)', 'closed form mean, quadrature variance:', c
        if (.not. (e1 <= 1.0e-5_dp .and. e2 <= 2.0e-5_dp)) error stop 'cumulants'
    end subroutine cumulant_check

    subroutine markov_ode()
        type(risvix_parameters) :: m
        complex(dp) :: u(4), f(4), y(3), k1(3), k2(3), k3(3), k4(3), g
        real(dp) :: w, t, h, e
        integer :: i, j, n

        m = risvix_parameters(1.0_dp, 5.0_dp, 0.8_dp, 0.3_dp, 3.0_dp, 0.02_dp)
        u = [(0.0_dp, 5.0_dp), (0.0_dp, 60.0_dp), (0.0_dp, 400.0_dp), (2.0_dp, 0.0_dp)]
        t = 0.3_dp
        call risvix_transform(m, 0.035_dp, 0.04_dp, t, u, f, 2920)
        w = risvix_weight(1.0_dp, 5.0_dp, risvix_tau0)
        e = 0
        n = 20000
        h = t/n
        do i = 1, 4
            y = [u(i)*w, u(i)*(1 - w), (0.0_dp, 0.0_dp)]
            do j = 1, n
                k1 = rhs(m, y)
                k2 = rhs(m, y + h/2*k1)
                k3 = rhs(m, y + h/2*k2)
                k4 = rhs(m, y + h*k3)
                y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
            end do
            g = exp(y(3) + y(1)*0.035_dp + y(2)*0.04_dp)
            e = max(e, abs(f(i) - g)/max(abs(g), 1.0e-3_dp))
            print '(4x,a,2f8.1,a,es12.4,a,es10.2)', 'u', u(i), ': |f|', abs(g), ', |error|', abs(f(i) - g)
        end do
        print '(a,es10.2)', 'alpha = 1 transform against RK4 Markovian Riccati ODEs: largest error', e
        if (.not. (e <= 5.0e-5_dp)) error stop 'Markov transform'
    end subroutine markov_ode

    ! Markovian Riccati ODEs for (psi1, psi2, phi).
    pure function rhs(m, z) result(d)
        type(risvix_parameters), intent(in) :: m
        complex(dp), intent(in) :: z(3)
        complex(dp) :: d(3)

        d(1) = -m%kappa*z(1) + m%sigma_v**2/2*z(1)**2
        d(2) = m%kappa*z(1) + m%sigma_theta**2/2*z(2)**2
        d(3) = m%lambda*(1/(1 - m%mu*z(1)) - 1 - m%mu*z(1))
    end function rhs

    subroutine markov_mc()
        integer, parameter :: np = 100000, spd = 4
        type(risvix_parameters) :: m
        type(risvix_vix_result) :: o(5)
        real(dp) :: t, dt, v, th, w, x, z(4), kv(5), pay(np, 0:5), mean(0:5), se(0:5), dev
        integer :: p, k, n, j, seed_size
        integer, allocatable :: seed(:)

        m = risvix_parameters(1.0_dp, 6.0_dp, 0.5_dp, 0.25_dp, 2.0_dp, 0.02_dp)
        t = 0.25_dp
        n = nint(t*365*spd)
        dt = t/n
        w = risvix_weight(1.0_dp, m%kappa, risvix_tau0)
        call random_seed(size=seed_size)
        allocate(seed(seed_size))
        seed = 20261220
        call random_seed(put=seed)
        kv = [16.0_dp, 19.0_dp, 22.0_dp, 26.0_dp, 32.0_dp]
        do p = 1, np
            v = 0.03_dp
            th = 0.045_dp
            do k = 1, n
                call random_number(z)
                z(1:2) = sqrt(-2*log(1 - z(1)))*[cos(2*pi_*z(2)), sin(2*pi_*z(2))]
                v = v + m%kappa*(th - v)*dt + m%sigma_v*sqrt(max(v, 0.0_dp)*dt)*z(1) - m%lambda*m%mu*dt
                th = max(th + m%sigma_theta*sqrt(max(th, 0.0_dp)*dt)*z(2), 0.0_dp)
                if (z(3) < m%lambda*dt) v = v - m%mu*log(1 - z(4))
                v = max(v, 0.0_dp)
            end do
            x = th + (v - th)*w
            pay(p,0) = 100*sqrt(max(x, 0.0_dp))
            pay(p,1:5) = max(pay(p,0) - kv, 0.0_dp)
        end do
        mean = sum(pay, dim=1)/np
        do j = 0, 5
            se(j) = sqrt(sum((pay(:,j) - mean(j))**2)/(np - 1)/np)
        end do
        call risvix_vix_option_strip([(qf_call, j = 1, 5)], m, 0.03_dp, 0.045_dp, kv, t, 0.0_dp, o)
        dev = max(abs(o(1)%future - mean(0))/se(0), maxval(abs(o%price - mean(1:5))/se(1:5)))
        print '(a,2f9.4,a,f6.2)', 'Markovian VIX future, transform and Monte Carlo:', o(1)%future, mean(0), &
            '; largest |difference|/se over future and 5 calls', dev
        do j = 1, 5
            print '(4x,a,f6.1,3f9.4)', 'K', kv(j), o(j)%price, mean(j), se(j)
        end do
        if (.not. all(abs(o%price - mean(1:5)) <= 4*se(1:5) + 0.004_dp*mean(1:5)) .or. &
            .not. (abs(o(1)%future - mean(0)) <= 4*se(0) + 0.002_dp*mean(0))) error stop 'Markov Monte Carlo'
    end subroutine markov_mc

    subroutine cos_and_parity()
        type(risvix_parameters) :: m
        type(risvix_vix_result) :: a(4), b(4), c(4), f0
        real(dp) :: kv(4), e

        m = risvix_parameters(0.8_dp, 6.0_dp, 0.7_dp, 0.3_dp, 2.0_dp, 0.015_dp)
        kv = [15.0_dp, 20.0_dp, 25.0_dp, 35.0_dp]
        call risvix_vix_option_strip([qf_call, qf_call, qf_call, qf_call], m, 0.03_dp, 0.045_dp, kv, 0.15_dp, &
            0.04_dp, a)
        call risvix_vix_option_strip([qf_call, qf_call, qf_call, qf_call], m, 0.03_dp, 0.045_dp, kv, 0.15_dp, &
            0.04_dp, b, terms=1024)
        call risvix_vix_option_strip([qf_put, qf_put, qf_put, qf_put], m, 0.03_dp, 0.045_dp, kv, 0.15_dp, 0.04_dp, c)
        e = maxval(abs(a%price - b%price))
        print '(a,es10.2,a,f9.5)', 'COS 256 against 1024 terms: largest call difference', e, '; future', a(1)%future
        if (.not. (e <= 2.0e-5_dp)) error stop 'COS convergence'
        call risvix_vix_option_strip([qf_call, qf_call, qf_call, qf_call], m, 0.03_dp, 0.045_dp, kv, 0.15_dp, &
            0.04_dp, b, steps_per_year=1460)
        print '(a,es10.2)', 'transform grid 365 against 1460 steps a year: largest call difference', &
            maxval(abs(a%price - b%price))
        e = maxval(abs(a%price - c%price - exp(-0.04_dp*0.15_dp)*(a(1)%future - kv)))
        if (.not. (e <= 1.0e-12_dp)) error stop 'parity'
        f0 = risvix_vix_future(m, 0.03_dp, 0.045_dp, 0.0_dp)
        e = abs(f0%future - risvix_vix(0.8_dp, 6.0_dp, 0.03_dp, 0.045_dp, risvix_tau0))
        print '(a,f9.5,a,es10.2)', 'future at 0', f0%future, ', against spot VIX', e
        if (.not. (e <= 1.0e-12_dp)) error stop 'future at 0'
    end subroutine cos_and_parity

    subroutine option_recovery()
        type(risvix_parameters) :: truth, start, lo, hi
        type(risvix_option_slice) :: sl(2)
        type(risvix_vix_result) :: o(6)
        type(risvix_option_fit_result) :: fit
        real(dp) :: e(4)
        integer :: l, j

        truth = risvix_parameters(0.8_dp, 6.0_dp, 0.6_dp, 0.3_dp, 2.5_dp, 0.015_dp)
        do l = 1, 2
            sl(l)%maturity = merge(30.0_dp, 65.0_dp, l == 1)/365
            sl(l)%rate = 0.04_dp
            sl(l)%side = [qf_put, qf_put, qf_call, qf_call, qf_call, qf_call]
            sl(l)%strike = [15.0_dp, 18.0_dp, 20.0_dp, 23.0_dp, 27.0_dp, 33.0_dp]
            call risvix_vix_option_strip(sl(l)%side, truth, 0.03_dp, 0.045_dp, sl(l)%strike, sl(l)%maturity, &
                sl(l)%rate, o)
            sl(l)%price = o%price
        end do
        start = risvix_parameters(0.8_dp, 6.0_dp, 0.4_dp, 0.2_dp, 1.5_dp, 0.025_dp)
        lo = risvix_parameters(0.8_dp, 6.0_dp, 0.05_dp, 0.01_dp, 0.0_dp, 0.002_dp)
        hi = risvix_parameters(0.8_dp, 6.0_dp, 3.0_dp, 2.0_dp, 20.0_dp, 0.2_dp)
        fit = risvix_option_fit(sl, 0.03_dp, 0.045_dp, start, lo, hi)
        e = abs([fit%model%sigma_v, fit%model%sigma_theta, fit%model%lambda, fit%model%mu]/[0.6_dp, 0.3_dp, 2.5_dp, &
            0.015_dp] - 1)
        print '(a,i0,a,i0,a,es10.2,a,es10.2)', 'option fit: status ', fit%status, ', evaluations ', fit%evaluations, &
            ', rmse', fit%rmse, ', largest relative parameter error', maxval(e)
        print '(4x,a,4es12.4)', 'sigma_V sigma_theta lambda mu:', fit%model%sigma_v, fit%model%sigma_theta, &
            fit%model%lambda, fit%model%mu
        if (.not. (fit%rmse <= 1.0e-5_dp .and. maxval(e) <= 1.0e-2_dp)) error stop 'option recovery'
    end subroutine option_recovery
end program test_risvix



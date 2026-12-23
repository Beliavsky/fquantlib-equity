program test_commodity_options
    use qf_equity, only: dp, qf_call, qf_put
    use qf_commodity_nf
    use qf_commodity_pair
    use qf_commodity_options
    implicit none
    logical :: pass

    pass = .true.
    call check_one_factor()
    call check_cov_identities()
    call check_nf_options_mc()
    call check_pair_spread_mc()
    if (.not. pass) then
        print '(a)', 'test_commodity_options: FAILED'
        error stop 1
    end if
    print '(a)', 'test_commodity_options: all passed'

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

    subroutine seed(k)
        integer, intent(in) :: k
        integer :: n
        integer, allocatable :: s(:)

        call random_seed(size=n)
        allocate(s(n))
        s = 104729*k + [(61*n, n = 1, size(s))]
        call random_seed(put=s)
    end subroutine seed

    ! one random-walk factor: the implied volatility is sigma at any expiry
    ! and maturity, and the option is Black's
    subroutine check_one_factor()
        type(cnf_params) :: c
        real(dp) :: err, x(1)

        c = cnf_init(1, 1, cnf_season_none, 0)
        c%sigma(1) = 0.31_dp
        c%lambda(1) = 0.05_dp
        x = log(80.0_dp)
        err = max(abs(cno_implied_vol(c, 2001.0_dp, 2001.4_dp, 2001.9_dp, 2001.95_dp) - 0.31_dp), &
            abs(cno_implied_vol(c, 2001.0_dp, 2001.01_dp, 2004.0_dp, 2004.05_dp) - 0.31_dp))
        print '(a,es10.2,a,l2)', 'one factor: implied volatility = sigma, error', err, '; option after futures &
            &expiry is NaN', cno_option(c, x, 2001.0_dp, 2002.0_dp, 2001.5_dp, 2001.55_dp, qf_call, 80.0_dp, &
            1.0_dp) /= cno_option(c, x, 2001.0_dp, 2002.0_dp, 2001.5_dp, 2001.55_dp, qf_call, 80.0_dp, 1.0_dp)
        call expect(err < 1.0e-14_dp, 'one-factor implied volatility')
    end subroutine check_one_factor

    function nf_model() result(c)
        type(cnf_params) :: c

        c = cnf_init(2, 1, cnf_season_harmonic, 1)
        c%seas(1:2) = [0.08_dp, 0.03_dp]
        c%mu = 0.02_dp
        c%lambda(1:2) = [0.03_dp, -0.08_dp]
        c%sigma(1:2) = [0.2_dp, 0.5_dp]
        c%kappa(1:2) = [0.0_dp, 1.6_dp]
        c%corr(1, 2) = -0.15_dp
        c%corr(2, 1) = -0.15_dp
        c%sseas = .true.
        c%kappa_s = 0.6_dp
        c%sigma_s = 0.1_dp
        c%nvharm = 1
        c%vseas(1:2) = [0.5_dp, 0.2_dp]
    end function nf_model

    ! cov(T, T) is the variance, the covariance is symmetric, and the
    ! seasonal term makes contracts half a year apart in delivery less correlated
    subroutine check_cov_identities()
        type(cnf_params) :: c, c0
        real(dp) :: err, rj, rj0

        c = nf_model()
        err = abs(cno_cov(c, 2010.1_dp, 2010.6_dp, 2010.8_dp, 2010.875_dp, 2011.2_dp, 2011.375_dp) &
            - cno_cov(c, 2010.1_dp, 2010.6_dp, 2011.2_dp, 2011.375_dp, 2010.8_dp, 2010.875_dp))
        err = max(err, abs(cno_implied_vol(c, 2010.1_dp, 2010.6_dp, 2010.8_dp, 2010.875_dp)**2*0.5_dp &
            - cno_cov(c, 2010.1_dp, 2010.6_dp, 2010.8_dp, 2010.875_dp, 2010.8_dp, 2010.875_dp)))
        rj = corr(c, 2010.875_dp, 2011.375_dp)
        c0 = c
        c0%sseas = .false.
        rj0 = corr(c0, 2010.875_dp, 2011.375_dp)
        print '(a,es10.2,a,2f8.4)', 'covariance symmetric and equal to the variance: error', err, &
            ';  Dec/Jun correlation with and without stochastic seasonal', rj, rj0
        call expect(err < 1.0e-15_dp .and. rj < rj0, 'covariance identities')
    end subroutine check_cov_identities

    real(dp) function corr(c, d1, d2)
        type(cnf_params), intent(in) :: c
        real(dp), intent(in) :: d1, d2

        corr = cno_cov(c, 2010.1_dp, 2010.6_dp, d1 - 0.07_dp, d1, d2 - 0.07_dp, d2) &
            /sqrt(cno_cov(c, 2010.1_dp, 2010.6_dp, d1 - 0.07_dp, d1, d1 - 0.07_dp, d1) &
            *cno_cov(c, 2010.1_dp, 2010.6_dp, d2 - 0.07_dp, d2, d2 - 0.07_dp, d2))
    end function corr

    ! Euler Monte Carlo under Q from t to the expiry te: a call and a put on
    ! a December contract and a call on the December - June calendar spread
    subroutine check_nf_options_mc()
        type(cnf_params) :: c
        integer, parameter :: npath = 100000, nstep = 300
        real(dp), parameter :: t = 2010.3_dp, te = 2010.85_dp, t1 = 2010.9_dp, d1 = 2010.95_dp, &
            t2 = 2011.4_dp, d2 = 2011.45_dp
        real(dp) :: x0(4), x(4), dt, g, e1, e2, f1, f2, k1, ks, pc(3), sc(3), s2(3), mean(3), se(3), model(3), zz(3), &
            u, rho
        type(cno_spread_result) :: r
        integer :: i, j

        call seed(1)
        c = nf_model()
        x0 = [log(4.0_dp), 0.12_dp, 0.05_dp, -0.03_dp]
        rho = c%corr(1, 2)
        k1 = 1.05_dp*exp(cnf_log_futures(c, x0, t1 - t, d1, t))
        ks = exp(cnf_log_futures(c, x0, t1 - t, d1, t)) - exp(cnf_log_futures(c, x0, t2 - t, d2, t))
        dt = (te - t)/nstep
        sc = 0
        s2 = 0
        do i = 1, npath
            x = x0
            do j = 1, nstep
                u = t + (j - 0.5_dp)*dt
                g = cnf_vol_factor(c, u)
                e1 = normal()
                e2 = rho*e1 + sqrt(1 - rho**2)*normal()
                x(1) = x(1) + (c%mu - c%lambda(1))*dt + g*c%sigma(1)*sqrt(dt)*e1
                x(2) = x(2) + (-c%kappa(2)*x(2) - c%lambda(2))*dt + g*c%sigma(2)*sqrt(dt)*e2
                x(3) = x(3) - c%kappa_s*x(3)*dt + c%sigma_s*sqrt(dt)*normal()
                x(4) = x(4) - c%kappa_s*x(4)*dt + c%sigma_s*sqrt(dt)*normal()
            end do
            f1 = exp(cnf_log_futures(c, x, t1 - te, d1, te))
            f2 = exp(cnf_log_futures(c, x, t2 - te, d2, te))
            pc = [max(f1 - k1, 0.0_dp), max(k1 - f1, 0.0_dp), max(f1 - f2 - ks, 0.0_dp)]
            sc = sc + pc
            s2 = s2 + pc*pc
        end do
        mean = sc/npath
        se = sqrt((s2/npath - mean**2)/npath)
        model(1) = cno_option(c, x0, t, te, t1, d1, qf_call, k1, 1.0_dp)
        model(2) = cno_option(c, x0, t, te, t1, d1, qf_put, k1, 1.0_dp)
        r = cno_spread(c, x0, t, te, t1, d1, t2, d2, qf_call, ks, 1.0_dp, 1.0_dp, 1.0_dp)
        model(3) = r%price
        zz = (mean - model)/se
        print '(a,3(2f9.5,f6.2,2x))', 'N-factor options by MC (call, put, Dec-Jun spread): MC, model, z', &
            (mean(i), model(i), zz(i), i = 1, 3)
        print '(a,f9.5,a,f7.4,a,f7.4)', '    spread: Kirk', r%kirk, ', correlation', r%rho, &
            ', implied vol of the December contract', cno_implied_vol(c, t, te, t1, d1)
        call expect(all(abs(zz) < 4), 'N-factor options by Monte Carlo')
    end subroutine check_nf_options_mc

    ! common-trend pair: a weighted spread call 0.42 F_B - F_A by Euler MC under Q
    subroutine check_pair_spread_mc()
        type(cp_params) :: p
        integer, parameter :: npath = 100000, nstep = 200
        real(dp), parameter :: t = 2015.0_dp, te = 2015.45_dp, ta = 2015.5_dp, tb = 2015.55_dp
        real(dp) :: x0(3), x(3), l(3, 3), w(3), z(3), dt, d, za(3), fa, fb, k, pay, s, s2, mean, se, zs
        type(cno_spread_result) :: r
        logical :: mo(12, 2)
        integer :: i, j, m

        call seed(2)
        mo = .false.
        p = cp_init(cp_common, 2, 2, 1, 1, [.false., .false.], mo)
        p%mu(1) = 0.02_dp
        p%b = 1.0_dp
        p%cb = log(2.6_dp)
        p%lambda(1:3) = [0.02_dp, -0.04_dp, 0.03_dp]
        p%sigma(1:3) = [0.3_dp, 0.35_dp, 0.25_dp]
        p%kappa(1:3) = [0.0_dp, 1.2_dp, 2.0_dp]
        p%corr(1, 2:3) = [0.1_dp, 0.2_dp]
        p%corr(2, 3) = 0.6_dp
        p%corr(2:3, 1) = p%corr(1, 2:3)
        p%corr(3, 2) = p%corr(2, 3)
        l = 0
        l(1, 1) = 1
        l(2, 1) = p%corr(2, 1)
        l(2, 2) = sqrt(1 - l(2, 1)**2)
        l(3, 1) = p%corr(3, 1)
        l(3, 2) = (p%corr(3, 2) - l(3, 1)*l(2, 1))/l(2, 2)
        l(3, 3) = sqrt(1 - l(3, 1)**2 - l(3, 2)**2)
        x0 = [log(70.0_dp), 0.05_dp, -0.02_dp]
        call cp_measurement(p, 1, ta - t, 0.0_dp, d, za)
        fa = exp(d + dot_product(za, x0))
        call cp_measurement(p, 2, tb - t, 0.0_dp, d, za)
        fb = exp(d + dot_product(za, x0))
        k = 0.42_dp*fb - fa
        dt = (te - t)/nstep
        s = 0
        s2 = 0
        do i = 1, npath
            x = x0
            do j = 1, nstep
                do m = 1, 3
                    z(m) = normal()
                end do
                w = matmul(l, z)
                x = x + (-p%kappa(1:3)*x - p%lambda(1:3))*dt + p%sigma(1:3)*sqrt(dt)*w
                x(1) = x(1) + p%mu(1)*dt
            end do
            call cp_measurement(p, 1, ta - te, 0.0_dp, d, za)
            fa = exp(d + dot_product(za, x))
            call cp_measurement(p, 2, tb - te, 0.0_dp, d, za)
            fb = exp(d + dot_product(za, x))
            pay = max(0.42_dp*fb - fa - k, 0.0_dp)
            s = s + pay
            s2 = s2 + pay*pay
        end do
        mean = s/npath
        se = sqrt((s2/npath - mean**2)/npath)
        r = cpo_spread(p, x0, t, te, 2, tb, 0.0_dp, 1, ta, 0.0_dp, qf_call, k, 1.0_dp, 0.42_dp, 1.0_dp)
        zs = (mean - r%price)/se
        print '(a,2f9.5,a,f6.2,a,f9.5,a,f7.4)', 'pair spread call 0.42 F_B - F_A by MC: MC, model', mean, r%price, &
            '  z', zs, '  Kirk', r%kirk, '  correlation', r%rho
        call expect(abs(zs) < 4, 'pair spread option by Monte Carlo')
    end subroutine check_pair_spread_mc
end program test_commodity_options

program test_lifted_heston
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put
    use qf_mc_random, only: counter_normal
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use qf_vix_futures, only: heston_vix_future, heston_vix_future_result, heston_vix_option_strip, &
        heston_vix_option_result
    use qf_lifted_heston, only: lrh_parameters, lrh_result, lrh_vix_result, lrh_factors, lrh_factor_count, &
        lrh_expected_variance, lrh_log_transform, lrh_vix_affine, lrh_price_strip, lrh_vix_future, &
        lrh_vix_option_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, lrh_joint_fit_result, fit_lrh_spx_vix, lrh_spx_vix_residuals
    implicit none
    real(dp), parameter :: tau = 30.0_dp/365
    ! H = 1/2 is Heston: v0 0.04, kappa 2, theta 0.05, sigma 0.6, rho -0.7.
    type(lrh_parameters), parameter :: smooth = lrh_parameters(-0.7_dp, 0.5_dp, 0.6_dp, 2.0_dp, 0.05_dp, 0.04_dp)
    ! Rough Heston close to El Euch and Rosenbaum's SPX fits.
    type(lrh_parameters), parameter :: rough = lrh_parameters(-0.7_dp, 0.1_dp, 0.3_dp, 0.3_dp, 0.04_dp, 0.03_dp)
    real(dp) :: worst = 0
    integer(int64) :: c0, rate

    call system_clock(c0, rate)
    call heston_checks()
    call lap('Heston checks')
    call moment_checks()
    call lap('moment checks')
    call mc_checks()
    call lap('Monte Carlo checks')
    call joint_recovery()
    call lap('joint fit')
    print '(a,es9.2)', 'test_lifted_heston: all passed, worst relative error ', worst
contains
    subroutine lap(label)
        character(*), intent(in) :: label
        integer(int64) :: c1

        call system_clock(c1)
        print '(a,a,f8.1,a)', label, ':', real(c1 - c0, dp)/rate, ' s'
        c0 = c1
    end subroutine lap

    subroutine check(value, ref, tol, label)
        real(dp), intent(in) :: value, ref, tol
        character(*), intent(in) :: label
        real(dp) :: e

        e = abs(value - ref)/max(abs(ref), 1.0e-300_dp)
        worst = max(worst, e)
        if (.not. (e <= tol)) then
            print *, label, value, ref, e
            error stop 'mismatch'
        end if
    end subroutine check

    ! H = 1/2 against the Heston pricers: SPX calls and puts, VIX futures
    ! and options.
    subroutine heston_checks()
        type(heston_parameters), parameter :: hm = heston_parameters(0.04_dp, 2.0_dp, 0.05_dp, 0.6_dp, -0.7_dp)
        real(dp), parameter :: ks(5) = [3500.0_dp, 3800.0_dp, 4000.0_dp, 4200.0_dp, 4600.0_dp], &
            ts(3) = [0.05_dp, 0.25_dp, 1.0_dp], vk(4) = [0.8_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        type(lrh_result) :: o(10)
        type(heston_result) :: hr
        type(lrh_vix_result) :: vo(8), f
        type(heston_vix_option_result) :: ho(8)
        type(heston_vix_future_result) :: hf
        integer :: i, j, side(10)

        side = [(qf_call, i = 1, 5), (qf_put, i = 1, 5)]
        do j = 1, 3
            call lrh_price_strip(side, 4000.0_dp, [ks, ks], ts(j), 0.03_dp, 0.01_dp, smooth, o)
            do i = 1, 10
                hr = heston_price(side(i), 4000.0_dp, ks(1 + mod(i - 1, 5)), ts(j), 0.03_dp, 0.01_dp, hm)
                call check(o(i)%price + 4000, hr%price + 4000, 1.0e-8_dp, 'SPX vs Heston')
            end do
            print '(a,f5.2,a,5f11.5)', 'H = 1/2, T =', ts(j), ', calls:', o(1:5)%price
        end do
        do j = 1, 3
            f = lrh_vix_future(smooth, ts(j))
            hf = heston_vix_future(hm, ts(j))
            call check(f%future, hf%price, 1.0e-6_dp, 'VIX future vs Heston')
            call check(f%expected_square, hf%expected_square, 1.0e-9_dp, 'E[VIX^2] vs Heston')
            call lrh_vix_option_strip([(qf_call, i = 1, 4), (qf_put, i = 1, 4)], smooth, f%future*[vk, vk], ts(j), &
                0.03_dp, vo)
            call heston_vix_option_strip([(qf_call, i = 1, 4), (qf_put, i = 1, 4)], hm, f%future*[vk, vk], ts(j), &
                0.03_dp, ho)
            do i = 1, 8
                call check(vo(i)%price + f%future, ho(i)%price + f%future, 5.0e-5_dp, 'VIX option vs Heston')
            end do
            print '(a,f5.2,a,f9.5,a,4f9.5)', 'H = 1/2, T =', ts(j), ', VIX future', f%future, ', calls', &
                vo(1:4)%price
        end do
    end subroutine heston_checks

    ! Rough: E[VIX^2] = 1e4/tau (int_0^{T+tau} E V - int_0^T E V); the
    ! characteristic function at p = 1 is 1; its derivative in the VIX
    ! direction is the mean of beta.U_T; VIX parity; Jensen.
    subroutine moment_checks()
        real(dp) :: alpha, beta(lrh_factor_count(rough)), t, d, k(6)
        complex(dp) :: z(lrh_factor_count(rough)), lp, lm
        type(lrh_vix_result) :: f, o(12)
        integer :: i

        t = 0.1_dp
        f = lrh_vix_future(rough, t)
        call check(f%expected_square, 1.0e4_dp/tau*(lrh_expected_variance(rough, t + tau) - &
            lrh_expected_variance(rough, t)), 1.0e-8_dp, 'E[VIX^2] vs E V')
        z = 0
        call check(abs(lrh_log_transform(rough, (1.0_dp, 0.0_dp), z, 1.0_dp)) + 1, 1.0_dp, 1.0e-13_dp, &
            'martingale')
        call lrh_vix_affine(rough, t, alpha, beta)
        d = 1.0e-4_dp/f%expected_square
        z = cmplx(d*beta, 0.0_dp, dp)
        lp = lrh_log_transform(rough, (0.0_dp, 0.0_dp), z, t)
        lm = lrh_log_transform(rough, (0.0_dp, 0.0_dp), -z, t)
        call check(alpha + real(lp - lm, dp)/(2*d), f%expected_square, 1.0e-6_dp, 'mean from the transform')
        print '(a,f10.5,a,f10.5)', 'rough VIX future at 0.1:', f%future, ', sqrt E[VIX^2]', sqrt(f%expected_square)
        if (.not. (f%future < sqrt(f%expected_square))) error stop 'Jensen'
        k = f%future*[0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.3_dp, 1.6_dp]
        call lrh_vix_option_strip([(qf_call, i = 1, 6), (qf_put, i = 1, 6)], rough, [k, k], t, 0.03_dp, o)
        do i = 1, 6
            call check(o(i)%price - o(6+i)%price + k(i), exp(-0.03_dp*t)*(o(i)%future - k(i)) + k(i), 1.0e-12_dp, &
                'VIX parity')
        end do
        ! The future by the Laplace identity against the strip's, by COS.
        print '(a,2f12.7)', 'rough VIX future: Laplace, COS', f%future, o(1)%future
        call check(f%future, o(1)%future, 2.0e-5_dp, 'Laplace vs COS future')
        print '(a,6f9.5)', 'rough VIX calls:', o(1:6)%price
    end subroutine moment_checks

    ! Rough: VIX future and options, and SPX calls, against Monte Carlo of the
    ! lifted factors (exact-OU-weight steps of 1/20000, V+ in the
    ! coefficients), with VIX^2 = alpha + beta.U_T at expiry.
    subroutine mc_checks()
        integer, parameter :: npath = 20000, nsteps = 2000
        real(dp), parameter :: t = 0.1_dp, ks(3) = [3800.0_dp, 4000.0_dp, 4200.0_dp]
        integer :: n, i, j, k, side(3)
        real(dp), allocatable :: c(:), x(:), u(:), e1(:), e2(:), en(:), beta(:)
        real(dp) :: dt, v, vp, z1, z2, lns, alpha, vx, sv(4), sv2(4), ss(3), ss2(3), g0k, vk(3), m, se
        type(lrh_vix_result) :: f, o(3)
        type(lrh_result) :: so(3)

        n = lrh_factor_count(rough)
        allocate(c(n), x(n), u(n), e1(n), e2(n), en(n), beta(n))
        call lrh_factors(rough, c, x)
        call lrh_vix_affine(rough, t, alpha, beta)
        dt = t/nsteps
        e1 = exp(-x*dt)
        e2 = (1 - e1)/x
        en = sqrt((1 - e1**2)/(2*x))
        f = lrh_vix_future(rough, t)
        vk = f%future*[0.9_dp, 1.1_dp, 1.4_dp]
        sv = 0
        sv2 = 0
        ss = 0
        ss2 = 0
        do i = 1, npath
            u = 0
            lns = 0
            do k = 1, nsteps
                g0k = rough%v0 + rough%lambda*rough%theta*sum(c*(1 - exp(-x*(k - 1)*dt))/x)
                v = g0k + dot_product(c, u)
                vp = max(v, 0.0_dp)
                z1 = counter_normal(int(i, int64)*nsteps*2 + 2*k, 991_int64, 7_int64)
                z2 = counter_normal(int(i, int64)*nsteps*2 + 2*k + 1, 991_int64, 7_int64)
                u = e1*u - e2*rough%lambda*vp + en*rough%nu*sqrt(vp)*z1
                lns = lns - 0.5_dp*vp*dt + sqrt(vp*dt)*(rough%rho*z1 + sqrt(1 - rough%rho**2)*z2)
            end do
            vx = sqrt(max(alpha + dot_product(beta, u), 0.0_dp))
            sv(1) = sv(1) + vx
            sv2(1) = sv2(1) + vx**2
            do j = 1, 3
                sv(1+j) = sv(1+j) + max(vx - vk(j), 0.0_dp)
                sv2(1+j) = sv2(1+j) + max(vx - vk(j), 0.0_dp)**2
                ss(j) = ss(j) + max(4000*exp(lns) - ks(j), 0.0_dp)
                ss2(j) = ss2(j) + max(4000*exp(lns) - ks(j), 0.0_dp)**2
            end do
        end do
        call lrh_vix_option_strip([qf_call, qf_call, qf_call], rough, vk, t, 0.0_dp, o)
        side = qf_call
        call lrh_price_strip(side, 4000.0_dp, ks, t, 0.0_dp, 0.0_dp, rough, so)
        do j = 1, 4
            m = sv(j)/npath
            se = sqrt(max(sv2(j)/npath - m**2, 0.0_dp)/npath)
            if (j == 1) then
                print '(a,3f10.5)', 'rough VIX future: Fourier, MC, se', f%future, m, se
                call check(f%future, m, (4*se + 2.0e-3_dp*m)/m, 'VIX future vs MC')
            else
                print '(a,f5.2,a,3f10.5)', 'rough VIX call at', vk(j-1)/f%future, ' F: Fourier, MC, se', &
                    o(j-1)%price, m, se
                call check(o(j-1)%price, m, (4*se + 2.0e-3_dp*f%future)/m, 'VIX call vs MC')
            end if
        end do
        do j = 1, 3
            m = ss(j)/npath
            se = sqrt(max(ss2(j)/npath - m**2, 0.0_dp)/npath)
            print '(a,f7.0,a,3f10.4)', 'rough SPX call at', ks(j), ': Fourier, MC, se', so(j)%price, m, se
            call check(so(j)%price, m, (4*se + 0.1_dp)/m, 'SPX call vs MC')
        end do
    end subroutine mc_checks

    ! A small market priced by the rough model: zero residuals at the truth,
    ! and the fit from a perturbed start recovers it.
    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(lrh_result) :: p(5)
        type(lrh_vix_result) :: f, o(4)
        type(lrh_joint_fit_result) :: fit
        type(lrh_parameters) :: start, lower, upper
        real(dp) :: ft(2), fp(2), res(5*2 + 2 + 4*2), b(3), mny(5), vm(4)
        integer :: k
        logical :: ok

        mny = [0.85_dp, 0.95_dp, 1.0_dp, 1.05_dp, 1.12_dp]
        vm = [0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        do k = 1, 2
            sl(k)%spot = s0
            sl(k)%maturity = merge(0.1_dp, 0.4_dp, k == 1)
            sl(k)%rate = r
            sl(k)%dividend_yield = q
            sl(k)%strike = s0*exp((r - q)*sl(k)%maturity)*mny
            sl(k)%side = merge(qf_call, qf_put, mny >= 1)
            call lrh_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, rough, p)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = lrh_vix_future(rough, ft(k))
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call lrh_vix_option_strip(vl(k)%side, rough, vl(k)%strike, ft(k), r, o)
            vl(k)%price = o%price
        end do
        call lrh_spx_vix_residuals(rough, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) then
            print *, 'ok', ok, ' block rmse', b
            print *, 'res', res
            error stop 'residuals at the truth'
        end if
        start = lrh_parameters(-0.6_dp, 0.13_dp, 0.25_dp, 0.4_dp, 0.035_dp, 0.033_dp)
        lower = lrh_parameters(-1.0_dp, 0.01_dp, 0.01_dp, 0.01_dp, 0.001_dp, 0.001_dp)
        upper = lrh_parameters(1.0_dp, 0.5_dp, 5.0_dp, 20.0_dp, 1.0_dp, 1.0_dp)
        fit = fit_lrh_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp])
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,6f10.5)', '  fitted', fit%model%rho, fit%model%h, fit%model%nu, fit%model%lambda, &
            fit%model%theta, fit%model%v0
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'joint fit'
        call check(fit%model%h, rough%h, 1.0e-3_dp, 'fit H')
        call check(fit%model%nu, rough%nu, 1.0e-3_dp, 'fit nu')
        call check(fit%model%rho, rough%rho, 1.0e-3_dp, 'fit rho')
    end subroutine joint_recovery
end program test_lifted_heston

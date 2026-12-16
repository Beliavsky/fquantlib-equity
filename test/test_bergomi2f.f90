program test_bergomi2f
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, iv_result
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_implied_vol
    use qf_mc_random, only: counter_normal
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, bergomi2f_joint_fit_result, fit_bergomi2f_spx_vix, &
        bergomi2f_spx_vix_residuals
    use qf_bergomi2f, only: bergomi2f_parameters, bergomi2f_result, bergomi2f_vix_result, bergomi2f_price_strip, &
        bergomi2f_vix_future, bergomi2f_vix_option_strip, bergomi2f_forward_variance
    implicit none
    type(bergomi2f_parameters), parameter :: base = bergomi2f_parameters(1.5_dp, 0.25_dp, 8.0_dp, 0.35_dp, &
        0.3_dp, -0.7_dp, -0.5_dp, 0.03_dp, 0.05_dp, 2.0_dp)
    real(dp) :: worst = 0

    call vix_references()
    call deterministic_limit()
    call spx_brute_force()
    call spx_checks()
    call joint_recovery()
    print '(a,es9.2)', 'test_bergomi2f: all passed, worst relative error ', worst
contains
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

    ! References: scipy, in the factor variables, with 64-point Gauss-Legendre
    ! in time and adaptive quadrature in (z1, z2) split at the roots.
    subroutine vix_references()
        type(bergomi2f_parameters) :: m(4)
        type(bergomi2f_vix_result) :: f, o(2)
        real(dp) :: t(4), k(4), fref(4), cref(4), eref(4), iv(2), mk(2)
        type(iv_result) :: ivr
        integer :: i

        m = base
        m(4) = bergomi2f_parameters(1.2_dp, 0.0_dp, 6.0_dp, 0.35_dp, 0.3_dp, -0.7_dp, -0.5_dp, 0.03_dp, 0.05_dp, &
            2.0_dp)
        t = [0.1_dp, 0.1_dp, 0.5_dp, 0.2_dp]
        k = [20.0_dp, 30.0_dp, 25.0_dp, 22.0_dp]
        fref = [17.948801275266245_dp, 17.948801275266245_dp, 19.14812660655434_dp, 18.75640631474656_dp]
        cref = [1.2588368034652593_dp, 0.09254458185101241_dp, 1.332125206661791_dp, 0.8649047349248407_dp]
        eref = [349.00431698467474_dp, 349.00431698467474_dp, 432.1532661645515_dp, 376.3751907333385_dp]
        do i = 1, 4
            f = bergomi2f_vix_future(m(i), t(i))
            call check(f%future, fref(i), 1.0e-10_dp, 'B2F VIX future')
            call check(f%expected_square, eref(i), 1.0e-12_dp, 'B2F E[VIX^2]')
            call bergomi2f_vix_option_strip([qf_call, qf_put], m(i), [k(i), k(i)], t(i), 0.02_dp, o)
            if (any(o%status /= qf_ok)) error stop 'B2F VIX status'
            call check(o(1)%price, cref(i), 1.0e-9_dp, 'B2F VIX call')
            call check(o(1)%price - o(2)%price, exp(-0.02_dp*t(i))*(f%future - k(i)), 1.0e-11_dp, 'B2F VIX parity')
        end do
        ! VIX is close to lognormal: the smile is nearly flat, slightly upward.
        f = bergomi2f_vix_future(base, 0.1_dp)
        mk = [1.0_dp, 1.4_dp]*f%future
        call bergomi2f_vix_option_strip([qf_call, qf_call], base, mk, 0.1_dp, 0.0_dp, o)
        do i = 1, 2
            ivr = vix_option_implied_vol(qf_call, f%future, mk(i), 0.1_dp, 0.0_dp, o(i)%price)
            iv(i) = ivr%vol
        end do
        print '(a,2f8.4)', 'B2F VIX implied vols at F and 1.4 F:', iv
        if (.not. (iv(2) > iv(1) .and. iv(2) < iv(1) + 0.05_dp)) error stop 'B2F VIX smile: slightly upward'
    end subroutine vix_references

    ! nu = 0: deterministic variance xi0(t). VIX is the forward-variance
    ! integral; SPX is Black-Scholes on int xi0.
    subroutine deterministic_limit()
        type(bergomi2f_parameters) :: m
        type(bergomi2f_vix_result) :: f
        type(bergomi2f_result) :: o(3)
        real(dp) :: w, ev, kk(3)
        integer :: i

        m = base
        m%nu = 0
        m%rho_s1 = 0      ! with spot-vol correlation the spot still loads on W: Monte Carlo noise
        m%rho_s2 = 0
        f = bergomi2f_vix_future(m, 0.3_dp)
        ev = 0
        do i = 1, 4000
            ev = ev + bergomi2f_forward_variance(m, 0.3_dp + (i - 0.5_dp)*vix_term_30d/4000)
        end do
        call check(f%future, sqrt(1.0e4_dp*ev/4000), 1.0e-8_dp, 'nu = 0 VIX')
        ! int_0^T xi0 = xi_inf T + (xi0 - xi_inf)(1 - e^{-k T})/k
        w = 0.05_dp*0.5_dp + (0.03_dp - 0.05_dp)*(1 - exp(-2.0_dp*0.5_dp))/2.0_dp
        kk = [80.0_dp, 100.0_dp, 120.0_dp]
        call bergomi2f_price_strip([qf_put, qf_call, qf_call], 100.0_dp, kk, 0.5_dp, 0.03_dp, 0.01_dp, m, o, 64, 2000)
        do i = 1, 3
            call check(o(i)%price, bs(merge(qf_put, qf_call, i == 1), 100.0_dp, kk(i), 0.5_dp, 0.03_dp, 0.01_dp, &
                w), 1.0e-6_dp, 'nu = 0 Black-Scholes')
        end do
    end subroutine deterministic_limit

    ! An independent scheme: log-Euler on S itself, exact factor transitions,
    ! its own random numbers, 4000 steps a year.
    subroutine spx_brute_force()
        integer, parameter :: npath = 65536, nstep = 1000
        real(dp), parameter :: t = 0.25_dp, s0 = 100, r = 0.03_dp, q = 0.01_dp
        type(bergomi2f_result) :: o(5)
        real(dp) :: kk(5), sum1(5), sum2(5), dt, e1, e2, v1, v2, c12, s11, s21, s22, x1, x2, w1, w2, ls, sig, &
            al, ra(2), re2, det, pay, mean, se, z(3)
        integer :: p, i, l, side(5)
        integer(int64) :: idx

        kk = [85.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 115.0_dp]
        side = [qf_put, qf_put, qf_call, qf_call, qf_call]
        call bergomi2f_price_strip(side, s0, kk, t, r, q, base, o, 65536, 1000)
        dt = t/nstep
        e1 = exp(-base%k1*dt)
        e2 = exp(-base%k2*dt)
        v1 = (1 - exp(-2*base%k1*dt))/(2*base%k1)
        v2 = (1 - exp(-2*base%k2*dt))/(2*base%k2)
        c12 = base%rho12*(1 - exp(-(base%k1 + base%k2)*dt))/(base%k1 + base%k2)
        s11 = sqrt(v1)
        s21 = c12/s11
        s22 = sqrt(v2 - s21*s21)
        al = 1/sqrt((1 - base%theta)**2 + base%theta**2 + 2*base%rho12*base%theta*(1 - base%theta))
        det = 1 - base%rho12**2
        ra(1) = (base%rho_s1 - base%rho12*base%rho_s2)/det
        ra(2) = (base%rho_s2 - base%rho12*base%rho_s1)/det
        re2 = ra(1)*base%rho_s1 + ra(2)*base%rho_s2
        sum1 = 0
        sum2 = 0
        do p = 1, npath
            x1 = 0
            x2 = 0
            ls = log(s0) + (r - q)*t
            do i = 0, nstep - 1
                idx = (int(p - 1, int64)*nstep + i)*3
                z = counter_normal([idx, idx + 1, idx + 2], 99_int64, 12345_int64)
                sig = sigma_at(i*dt, x1, x2, al)
                w1 = s11*z(1)
                w2 = s21*z(1) + s22*z(2)
                ls = ls - 0.5_dp*sig*sig*dt + sig*(ra(1)*w1*sqrt(dt/v1) + ra(2)*w2*sqrt(dt/v2) + &
                    sqrt(1 - re2)*sqrt(dt)*z(3))
                x1 = e1*x1 + w1
                x2 = e2*x2 + w2
            end do
            do l = 1, 5
                pay = max(side(l)*(exp(ls) - kk(l)), 0.0_dp)
                sum1(l) = sum1(l) + pay
                sum2(l) = sum2(l) + pay*pay
            end do
        end do
        do l = 1, 5
            mean = exp(-r*t)*sum1(l)/npath
            se = exp(-r*t)*sqrt(max(sum2(l)/npath - (sum1(l)/npath)**2, 0.0_dp)/npath)
            print '(a,f8.3,3f10.5)', 'B2F SPX K, conditional, brute force, combined se:', kk(l), o(l)%price, mean, &
                sqrt(se**2 + o(l)%standard_error**2)
            if (abs(o(l)%price - mean) > 4*sqrt(se**2 + o(l)%standard_error**2)) error stop 'B2F SPX brute force'
        end do
    end subroutine spx_brute_force

    pure real(dp) function sigma_at(t, x1, x2, al)
        real(dp), intent(in) :: t, x1, x2, al
        real(dp) :: v1, v2, c12, ch, th

        th = base%theta
        v1 = (1 - exp(-2*base%k1*t))/(2*base%k1)
        v2 = (1 - exp(-2*base%k2*t))/(2*base%k2)
        c12 = base%rho12*(1 - exp(-(base%k1 + base%k2)*t))/(base%k1 + base%k2)
        ch = al*al*((1 - th)**2*v1 + th**2*v2 + 2*th*(1 - th)*c12)
        sigma_at = sqrt(bergomi2f_forward_variance(base, t))*exp(base%nu*al*((1 - th)*x1 + th*x2) - base%nu**2*ch)
    end function sigma_at

    subroutine spx_checks()
        type(bergomi2f_result) :: o(6), o2(6)
        real(dp) :: k(3)
        integer :: i

        k = [4500.0_dp, 5000.0_dp, 5400.0_dp]
        call bergomi2f_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, base, o, 16384, 500)
        do i = 1, 3
            call check(o(i)%price - o(i+3)%price, 5000*exp(-0.012_dp*0.25_dp) - k(i)*exp(-0.04_dp*0.25_dp), &
                1.0e-11_dp, 'SPX parity')
        end do
        call bergomi2f_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, base, o2, 16384, 500)
        if (any(o2%price /= o%price)) error stop 'B2F SPX not reproducible'
    end subroutine spx_checks

    real(dp) function bs(side, s, k, t, r, q, w)
        integer, intent(in) :: side
        real(dp), intent(in) :: s, k, t, r, q, w
        real(dp) :: f, d1

        f = s*exp((r - q)*t)
        d1 = (log(f/k) + 0.5_dp*w)/sqrt(w)
        bs = exp(-r*t)*side*(f*0.5_dp*erfc(-side*d1/sqrt(2.0_dp)) - k*0.5_dp*erfc(-side*(d1 - sqrt(w))/sqrt(2.0_dp)))
    end function bs

    ! A small market priced by the model with the fit's own Monte Carlo
    ! settings: the residuals vanish at the truth, and the fit from a start
    ! close by returns to rmse ~ 0.
    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        integer, parameter :: paths = 4096, steps = 250
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(bergomi2f_result) :: p(5)
        type(bergomi2f_vix_result) :: f, o(4)
        type(bergomi2f_joint_fit_result) :: fit
        type(bergomi2f_parameters) :: start, lower, upper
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
            call bergomi2f_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, base, p, paths, steps)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = bergomi2f_vix_future(base, ft(k))
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call bergomi2f_vix_option_strip(vl(k)%side, base, vl(k)%strike, ft(k), r, o)
            vl(k)%price = o%price
        end do
        call bergomi2f_spx_vix_residuals(base, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok, paths, steps)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) error stop 'B2F residuals at the truth'
        ! Ten parameters on this little data have flat directions (theta, k2,
        ! rho12 trade off): from 10% off the fit is still creeping after 100
        ! iterations (rmse 3e-6). From about 3% off it converges.
        start = bergomi2f_parameters(1.46_dp, 0.258_dp, 7.8_dp, 0.36_dp, 0.29_dp, -0.68_dp, -0.485_dp, 0.0309_dp, &
            0.0485_dp, 2.06_dp)
        lower = bergomi2f_parameters(0.1_dp, 0.0_dp, 1.0_dp, 0.01_dp, -0.9_dp, -0.99_dp, -0.99_dp, 0.001_dp, &
            0.001_dp, 0.01_dp)
        upper = bergomi2f_parameters(5.0_dp, 1.0_dp, 50.0_dp, 5.0_dp, 0.9_dp, 0.5_dp, 0.5_dp, 1.0_dp, 1.0_dp, 50.0_dp)
        fit = fit_bergomi2f_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp], 40, paths, steps)
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'B2F joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,10f9.4)', '  fitted', fit%model%nu, fit%model%theta, fit%model%k1, fit%model%k2, fit%model%rho12, &
            fit%model%rho_s1, fit%model%rho_s2, fit%model%xi0, fit%model%xi_inf, fit%model%xi_kappa
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'B2F joint fit'
    end subroutine joint_recovery
end program test_bergomi2f

program test_pdv
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, iv_result
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_implied_vol
    use qf_mc_random, only: counter_normal
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, pdv_joint_fit_result, fit_pdv_spx_vix, pdv_spx_vix_residuals
    use qf_pdv, only: pdv_parameters, pdv_result, pdv_vix_result, pdv_price_strip, pdv_vix_future, &
        pdv_vix_option_strip, pdv_sigma, pdv_with_history
    implicit none
    type(pdv_parameters), parameter :: base = pdv_parameters(0.05_dp, -0.08_dp, 0.65_dp, 50.0_dp, 8.0_dp, 0.3_dp, &
        30.0_dp, 3.0_dp, 0.4_dp, 0.0_dp, 0.0_dp, 0.03_dp, 0.03_dp)
    real(dp) :: worst = 0
    type(pdv_parameters) :: dm          ! the model of deterministic_limit

    call history()
    call deterministic_limit()
    call vix_nested()
    call spx_brute_force()
    call spx_checks()
    call joint_recovery()
    print '(a,es9.2)', 'test_pdv: all passed, worst relative error ', worst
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

    ! A long run of equal returns e drives R1,j to e/dt and R2,j to e^2/dt.
    subroutine history()
        type(pdv_parameters) :: m
        real(dp) :: r(5000)

        r = -0.004_dp
        m = pdv_with_history(base, r, 1.0_dp/252)
        call check(m%r10, -0.004_dp*252, 1.0e-12_dp, 'history R1,0')
        call check(m%r11, -0.004_dp*252, 1.0e-12_dp, 'history R1,1')
        call check(m%r20, 0.004_dp**2*252, 1.0e-12_dp, 'history R2,0')
        call check(m%r21, 0.004_dp**2*252, 1.0e-12_dp, 'history R2,1')
        call check(pdv_sigma(m), 0.05_dp + 0.08_dp*1.008_dp + 0.65_dp*0.004_dp*sqrt(252.0_dp), 1.0e-12_dp, &
            'history sigma')
    end subroutine history

    ! beta1 = 0: sigma follows an ODE, sigma = beta0 + beta2 sqrt(R2) with
    ! R2,j' = lambda2,j (sigma^2 - R2,j). VIX is deterministic and SPX is
    ! Black-Scholes on int sigma^2; the reference integrates the ODE by RK4.
    subroutine deterministic_limit()
        integer, parameter :: nrk = 200000
        real(dp), parameter :: t = 0.3_dp
        type(pdv_parameters) :: m
        type(pdv_vix_result) :: f
        type(pdv_result) :: o(3)
        real(dp) :: y(2), h, iv_spx, iv_vix, kk(3), ref
        integer :: i

        m = base
        m%beta1 = 0
        m%r20 = 0.06_dp
        m%r21 = 0.01_dp
        dm = m
        h = (t + vix_term_30d)/nrk
        y = [m%r20, m%r21]
        iv_spx = 0
        iv_vix = 0
        do i = 1, nrk
            if (i*h <= t + 1.0e-12_dp) then
                iv_spx = iv_spx + h*(sig2(y) + 4*sig2(y + 0.5_dp*h*rhs(y)) + sig2(rk4(y, h)))/6
            else
                iv_vix = iv_vix + h*(sig2(y) + 4*sig2(y + 0.5_dp*h*rhs(y)) + sig2(rk4(y, h)))/6
            end if
            y = rk4(y, h)
        end do
        f = pdv_vix_future(m, t, paths=64, steps_per_year=20000)
        if (f%status /= qf_ok) error stop 'PDV VIX status'
        ref = 100*sqrt(iv_vix/vix_term_30d)
        print '(a,2f12.6)', 'PDV beta1 = 0 VIX future, ODE:', f%future, ref
        call check(f%future, ref, 2.0e-4_dp, 'beta1 = 0 VIX')
        kk = [80.0_dp, 100.0_dp, 120.0_dp]
        call pdv_price_strip([qf_put, qf_call, qf_call], 100.0_dp, kk, t, 0.03_dp, 0.01_dp, m, o, 16384, 5000)
        do i = 1, 3
            ref = bs(merge(qf_put, qf_call, i == 1), 100.0_dp, kk(i), t, 0.03_dp, 0.01_dp, iv_spx)
            print '(a,f6.1,3f11.6)', 'PDV beta1 = 0 SPX K, MC, Black-Scholes, se:', kk(i), o(i)%price, ref, &
                o(i)%standard_error
            if (abs(o(i)%price - ref) > 4*o(i)%standard_error + 2.0e-4_dp*ref) error stop 'beta1 = 0 SPX'
        end do
    end subroutine deterministic_limit

    pure real(dp) function sig2(r2)
        real(dp), intent(in) :: r2(2)

        sig2 = (dm%beta0 + dm%beta2*sqrt((1 - dm%theta2)*r2(1) + dm%theta2*r2(2)))**2
    end function sig2

    pure function rhs(r2) result(d)
        real(dp), intent(in) :: r2(2)
        real(dp) :: d(2)

        d = [dm%lambda20, dm%lambda21]*(sig2(r2) - r2)
    end function rhs

    pure function rk4(r2, dh) result(out)
        real(dp), intent(in) :: r2(2), dh
        real(dp) :: out(2), k1(2), k2(2), k3(2), k4(2)

        k1 = rhs(r2)
        k2 = rhs(r2 + 0.5_dp*dh*k1)
        k3 = rhs(r2 + 0.5_dp*dh*k2)
        k4 = rhs(r2 + dh*k3)
        out = r2 + dh*(k1 + 2*k2 + 2*k3 + k4)/6
    end function rk4

    ! The same scheme coded independently, VIX by nested Monte Carlo: each of
    ! the outer paths gets its own inner_pairs antithetic pairs over 30 days.
    ! Its own random numbers. Agreement within 4 combined standard errors.
    subroutine vix_nested()
        integer, parameter :: nouter = 8000, inner_pairs = 200, sps = 500
        real(dp), parameter :: t = 0.15_dp
        type(pdv_vix_result) :: o(4), f
        real(dp) :: kk(4), s(4), st(4), sgn, acc, v, s1(5), s2(5), mean, se, dt, iv(2)
        type(iv_result) :: ivr
        integer :: n, ni, p, i, j, k, l, side(4)
        integer(int64) :: idx

        f = pdv_vix_future(base, t, paths=65536, steps_per_year=sps)
        kk = f%future*[0.85_dp, 1.0_dp, 1.3_dp, 1.6_dp]
        side = [qf_put, qf_call, qf_call, qf_call]
        call pdv_vix_option_strip(side, base, kk, t, 0.0_dp, o, paths=65536, steps_per_year=sps)
        n = ceiling(t*sps)
        ni = max(8, ceiling(vix_term_30d*sps))
        s1 = 0
        s2 = 0
        do p = 1, nouter
            s = [base%r10, base%r11, base%r20, base%r21]
            dt = t/n
            do i = 1, n
                idx = int(p - 1, int64)*n + i - 1
                call step(s, counter_normal(idx, 101_int64, 777_int64), dt)
            end do
            st = s
            acc = 0
            do j = 1, inner_pairs
                do k = 1, 2
                    sgn = merge(1.0_dp, -1.0_dp, k == 1)
                    s = st
                    dt = vix_term_30d/ni
                    do i = 1, ni
                        idx = (int(p - 1, int64)*inner_pairs + j - 1)*ni + i - 1
                        acc = acc + sig(s)**2/ni
                        call step(s, sgn*counter_normal(idx, 102_int64, 777_int64), dt)
                    end do
                end do
            end do
            v = 100*sqrt(acc/(2*inner_pairs))
            s1(5) = s1(5) + v
            s2(5) = s2(5) + v*v
            do l = 1, 4
                s1(l) = s1(l) + max(side(l)*(v - kk(l)), 0.0_dp)
                s2(l) = s2(l) + max(side(l)*(v - kk(l)), 0.0_dp)**2
            end do
        end do
        do l = 1, 5
            mean = s1(l)/nouter
            se = sqrt(max(s2(l)/nouter - mean**2, 0.0_dp)/nouter)
            if (l <= 4) then
                print '(a,f8.3,3f10.5)', 'PDV VIX K, regression, nested, combined se:', kk(l), o(l)%price, mean, &
                    sqrt(se**2 + o(l)%standard_error**2)
                if (abs(o(l)%price - mean) > 4*sqrt(se**2 + o(l)%standard_error**2)) error stop 'PDV VIX nested'
            else
                print '(a,3f10.5)', 'PDV VIX future, regression, nested, nested se:', f%future, mean, se
                if (abs(f%future - mean) > 4*se) error stop 'PDV VIX future nested'
            end if
        end do
        ! Parity: call - put = e^{-rT}(F - K).
        call pdv_vix_option_strip([qf_call, qf_put], base, [kk(3), kk(3)], t, 0.02_dp, o(1:2), paths=65536, &
            steps_per_year=sps)
        call check(o(1)%price - o(2)%price, exp(-0.02_dp*t)*(f%future - kk(3)), 1.0e-11_dp, 'PDV VIX parity')
        if (.not. (o(1)%expected_square >= f%future**2)) error stop 'PDV E[VIX^2] < F^2'
        call pdv_vix_option_strip([qf_call, qf_call], base, f%future*[1.0_dp, 1.4_dp], t, 0.0_dp, o(1:2), &
            paths=65536, steps_per_year=sps)
        do l = 1, 2
            ivr = vix_option_implied_vol(qf_call, f%future, f%future*merge(1.0_dp, 1.4_dp, l == 1), t, 0.0_dp, &
                o(l)%price)
            iv(l) = ivr%vol
        end do
        print '(a,2f8.4)', 'PDV VIX implied vols at F and 1.4 F:', iv
        f = pdv_vix_future(base, 0.0_dp, paths=65536, steps_per_year=sps)
        print '(a,2f10.4)', 'PDV spot VIX, 100 sigma_0:', f%future, 100*pdv_sigma(base)
    end subroutine vix_nested

    pure real(dp) function sig(s)
        real(dp), intent(in) :: s(4)

        sig = base%beta0 + base%beta1*((1 - base%theta1)*s(1) + base%theta1*s(2)) + &
            base%beta2*sqrt(max((1 - base%theta2)*s(3) + base%theta2*s(4), 0.0_dp))
        sig = min(base%sigma_max, max(base%sigma_min, sig))
    end function sig

    pure subroutine step(s, z, dt)
        real(dp), intent(inout) :: s(4)
        real(dp), intent(in) :: z, dt
        real(dp) :: v, r, lam(4)

        lam = [base%lambda10, base%lambda11, base%lambda20, base%lambda21]
        v = sig(s)
        r = v*sqrt(dt)*z
        s(1:2) = exp(-lam(1:2)*dt)*s(1:2) + (1 - exp(-lam(1:2)*dt))/dt*r
        s(3:4) = exp(-lam(3:4)*dt)*s(3:4) + (1 - exp(-lam(3:4)*dt))*v*v
    end subroutine step

    ! Plain Monte Carlo of the same scheme, without controls, its own random numbers.
    subroutine spx_brute_force()
        integer, parameter :: npath = 65536, sps = 1000
        real(dp), parameter :: t = 0.25_dp, s0 = 100, r = 0.03_dp, q = 0.01_dp
        type(pdv_result) :: o(5)
        real(dp) :: kk(5), sum1(5), sum2(5), dt, s(4), ls, v, z, pay, mean, se
        integer :: p, i, l, side(5), n
        integer(int64) :: idx

        kk = [85.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 115.0_dp]
        side = [qf_put, qf_put, qf_call, qf_call, qf_call]
        call pdv_price_strip(side, s0, kk, t, r, q, base, o, 65536, sps)
        n = ceiling(t*sps)
        dt = t/n
        sum1 = 0
        sum2 = 0
        do p = 1, npath
            s = [base%r10, base%r11, base%r20, base%r21]
            ls = log(s0) + (r - q)*t
            do i = 1, n
                idx = int(p - 1, int64)*n + i - 1
                z = counter_normal(idx, 99_int64, 12345_int64)
                v = sig(s)
                ls = ls - 0.5_dp*v*v*dt + v*sqrt(dt)*z
                call step(s, z, dt)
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
            print '(a,f8.3,3f10.5)', 'PDV SPX K, controlled, plain, combined se:', kk(l), o(l)%price, mean, &
                sqrt(se**2 + o(l)%standard_error**2)
            if (abs(o(l)%price - mean) > 4*sqrt(se**2 + o(l)%standard_error**2)) error stop 'PDV SPX brute force'
        end do
    end subroutine spx_brute_force

    subroutine spx_checks()
        type(pdv_result) :: o(6), o2(6)
        real(dp) :: k(3)
        integer :: i

        k = [4500.0_dp, 5000.0_dp, 5400.0_dp]
        call pdv_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, base, o, 16384, 500)
        do i = 1, 3
            call check(o(i)%price - o(i+3)%price, 5000*exp(-0.012_dp*0.25_dp) - k(i)*exp(-0.04_dp*0.25_dp), &
                1.0e-11_dp, 'PDV SPX parity')
        end do
        call pdv_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, base, o2, 16384, 500)
        if (any(o2%price /= o%price)) error stop 'PDV SPX not reproducible'
    end subroutine spx_checks

    real(dp) function bs(side, s, k, t, r, q, w)
        integer, intent(in) :: side
        real(dp), intent(in) :: s, k, t, r, q, w
        real(dp) :: f, d1

        f = s*exp((r - q)*t)
        d1 = (log(f/k) + 0.5_dp*w)/sqrt(w)
        bs = exp(-r*t)*side*(f*0.5_dp*erfc(-side*d1/sqrt(2.0_dp)) - k*0.5_dp*erfc(-side*(d1 - sqrt(w))/sqrt(2.0_dp)))
    end function bs

    ! A small market priced by the model with the fit's Monte Carlo settings:
    ! the residuals vanish at the truth, and the fit from a start close by
    ! returns to rmse ~ 0.
    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        integer, parameter :: paths = 4096, steps = 250
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(pdv_result) :: p(5)
        type(pdv_vix_result) :: f, o(4)
        type(pdv_joint_fit_result) :: fit
        type(pdv_parameters) :: start, lower, upper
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
            call pdv_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, base, p, paths, steps)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = pdv_vix_future(base, ft(k), paths=paths, steps_per_year=steps)
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call pdv_vix_option_strip(vl(k)%side, base, vl(k)%strike, ft(k), r, o, paths=paths, steps_per_year=steps)
            vl(k)%price = o%price
        end do
        call pdv_spx_vix_residuals(base, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok, paths, steps)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) error stop 'PDV residuals at the truth'
        start = pdv_parameters(0.0515_dp, -0.0776_dp, 0.63_dp, 51.5_dp, 7.8_dp, 0.29_dp, 30.9_dp, 2.9_dp, 0.41_dp, &
            0.01_dp, 0.01_dp, 0.0309_dp, 0.0309_dp)
        lower = pdv_parameters(0.001_dp, -1.0_dp, 0.0_dp, 1.0_dp, 0.1_dp, 0.0_dp, 1.0_dp, 0.1_dp, 0.0_dp, -5.0_dp, &
            -5.0_dp, 1.0e-4_dp, 1.0e-4_dp)
        upper = pdv_parameters(0.5_dp, 0.5_dp, 0.99_dp, 500.0_dp, 100.0_dp, 1.0_dp, 500.0_dp, 100.0_dp, 1.0_dp, &
            5.0_dp, 5.0_dp, 1.0_dp, 1.0_dp)
        fit = fit_pdv_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp], 40, paths, steps)
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'PDV joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,11f9.4)', '  fitted', fit%model%beta0, fit%model%beta1, fit%model%beta2, fit%model%lambda10, &
            fit%model%lambda11, fit%model%theta1, fit%model%lambda20, fit%model%lambda21, fit%model%theta2, &
            fit%model%r10, fit%model%r20
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'PDV joint fit'
    end subroutine joint_recovery
end program test_pdv

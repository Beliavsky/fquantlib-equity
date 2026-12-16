program test_rbergomi
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, iv_result
    use qf_mc_random, only: counter_normal
    use qf_vix_options, only: vix_option_implied_vol
    use qf_rbergomi, only: rbergomi_parameters, rbergomi_result, rbergomi_vix_result, rbergomi_factors, &
        rbergomi_covariance, rbergomi_vix_square, rbergomi_vix_future, rbergomi_vix_option_strip, &
        rbergomi_price_strip, rbergomi_forward_variance, rbergomi_vix_nodes
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, rbergomi_joint_fit_result, fit_rbergomi_spx_vix, &
        rbergomi_spx_vix_residuals
    implicit none
    real(dp), parameter :: tau = 30.0_dp/365
    ! Close to Bayer, Friz and Gatheral's SPX parameters (H = 0.07, eta = 1.9,
    ! rho = -0.9), with an upward forward variance curve.
    type(rbergomi_parameters), parameter :: base = rbergomi_parameters(-0.9_dp, 0.1_dp, 1.9_dp, 0.03_dp, &
        0.05_dp, 3.0_dp)
    real(dp) :: worst = 0

    call variance_checks()
    call vix_checks()
    call spx_checks()
    call joint_recovery()
    print '(a,es9.2)', 'test_rbergomi: all passed, worst relative error ', worst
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

    ! The scaled kernel sum_i w_i e^{-gamma_i t} against sqrt(2H) t^(H-1/2);
    ! the covariance formula against a fine quadrature of the lifted kernel
    ! squared; and the decomposition behind the VIX formula,
    ! Var X_{T+s} = c(s)' S(T) c(s) + w' S(s) w, c(s) = w e^{-gamma s}. (Var X
    ! of the lift is below t^(2H): it lacks the variance from rates above 2000
    ! a year, very fast noise that averages out of integrated variance and VIX;
    ! the compensator uses the lift's own variance, so E[V] = xi0 exactly.)
    subroutine variance_checks()
        real(dp) :: w(12), g(12), c(12), t, x, h, q
        real(dp), parameter :: ts(4) = [0.02_dp, 0.1_dp, 0.5_dp, 2.0_dp]
        integer :: i, j

        call rbergomi_factors(base, w, g)
        do i = 1, 4
            t = ts(i)
            call check(sum(w*exp(-g*t)), sqrt(2*base%h)*t**(base%h - 0.5_dp), 3.0e-3_dp, 'rBergomi kernel')
        end do
        t = 0.05_dp
        q = 0
        h = (log(t) - log(1.0e-12_dp))/200000
        do j = 1, 200000
            x = log(1.0e-12_dp) + (j - 0.5_dp)*h
            q = q + h*exp(x)*sum(w*exp(-g*exp(x)))**2
        end do
        q = q + 1.0e-12_dp*sum(w)**2
        print '(a,3f10.6)', 'rBergomi Var X at 0.05: covariance formula, quadrature, t^2H', &
            dot_product(w, matmul(rbergomi_covariance(g, t), w)), q, t**(2*base%h)
        call check(dot_product(w, matmul(rbergomi_covariance(g, t), w)), q, 1.0e-6_dp, 'rBergomi covariance')
        c = w*exp(-g*0.03_dp)
        call check(dot_product(w, matmul(rbergomi_covariance(g, 0.33_dp), w)), &
            dot_product(c, matmul(rbergomi_covariance(g, 0.3_dp), c)) + &
            dot_product(w, matmul(rbergomi_covariance(g, 0.03_dp), w)), 1.0e-12_dp, 'variance decomposition')
    end subroutine variance_checks

    subroutine vix_checks()
        integer, parameter :: nk = 5
        type(rbergomi_vix_result) :: o(2*nk), f0, f1
        type(iv_result) :: iv
        real(dp) :: a(rbergomi_vix_nodes), c(rbergomi_vix_nodes, 12), b(rbergomi_vix_nodes), k(nk), y(12), &
            exact, fine, mean, se, t, w(12), g(12), u, h
        integer :: i, j

        t = 0.1_dp
        ! E[VIX^2] = 1e4/tau int xi0 (the quadrature's sum of weights).
        call rbergomi_vix_square(base, t, a, c, b)
        exact = 1.0e4_dp/tau*(base%xi_inf*tau + (base%xi0 - base%xi_inf)*exp(-base%xi_kappa*t)* &
            (1 - exp(-base%xi_kappa*tau))/base%xi_kappa)
        call check(sum(a), exact, 1.0e-12_dp, 'rBergomi E[VIX^2]')
        ! VIX^2 at one state against a fine midpoint rule.
        y = [(0.05_dp*(-1)**i/sqrt(real(i, dp)), i = 1, 12)]
        call rbergomi_factors(base, w, g)
        fine = 0
        h = tau/400000
        do j = 1, 400000
            u = (j - 0.5_dp)*h
            fine = fine + h*rbergomi_forward_variance(base, t + u)*exp(base%eta*dot_product(w*exp(-g*u), y) - &
                0.5_dp*base%eta**2*dot_product(w*exp(-g*u), matmul(rbergomi_covariance(g, t), w*exp(-g*u))))
        end do
        fine = 1.0e4_dp/tau*fine
        print '(a,2es20.12)', 'rBergomi VIX^2 at a state: Gauss-Legendre, fine midpoint', &
            sum(a*exp(base%eta*matmul(c, y) - b)), fine
        call check(sum(a*exp(base%eta*matmul(c, y) - b)), fine, 1.0e-8_dp, 'rBergomi VIX^2 quadrature')
        ! Spot VIX, parity, Jensen, the VIX smile.
        f0 = rbergomi_vix_future(base, 0.0_dp)
        call check(f0%future, sqrt(f0%expected_square), 1.0e-12_dp, 'rBergomi spot VIX')
        f1 = rbergomi_vix_future(base, t)
        k = f1%future*[0.8_dp, 0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        call rbergomi_vix_option_strip([(qf_call, i = 1, nk), (qf_put, i = 1, nk)], base, [k, k], t, 0.03_dp, o)
        do i = 1, nk
            ! Offset by K: the at-the-money difference is zero.
            call check(o(i)%price - o(nk+i)%price + k(i), exp(-0.03_dp*t)*(o(i)%future - k(i)) + k(i), &
                1.0e-12_dp, 'rBergomi VIX parity')
        end do
        call check(o(1)%future, f1%future, 1.0e-12_dp, 'rBergomi future: strip and future')
        if (.not. (f1%future < sqrt(f1%expected_square))) error stop 'rBergomi Jensen'
        write(*, '(a,f8.4,a)', advance='no') 'rBergomi VIX future at 0.1:', f1%future, '; call implied vols at 0.8 0.9 1 1.2 1.5 F:'
        do i = 1, nk
            iv = vix_option_implied_vol(qf_call, o(1)%future, k(i), t, 0.03_dp, o(i)%price)
            write(*, '(f8.4)', advance='no') iv%vol
        end do
        write(*, *)
        ! The future from Y_T sampled through the SPX scheme (its own time
        ! steps, independent code) against exact sampling.
        call scheme_future(t, mean, se)
        print '(a,3f10.5)', 'rBergomi VIX future: exact sampling, through time steps (and se)', f1%future, mean, se
        if (abs(mean - f1%future) > 4*se + 1.0e-3_dp*f1%future) error stop 'rBergomi future: sampling'
    end subroutine vix_checks

    ! Time steps of the factors (dt = 1/20000, each factor's exact OU step,
    ! one normal shared), then VIX from the formula.
    subroutine scheme_future(t, mean, se)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: mean, se
        integer, parameter :: np = 20000
        real(dp) :: a(rbergomi_vix_nodes), c(rbergomi_vix_nodes, 12), b(rbergomi_vix_nodes), w(12), g(12), y(12), &
            dt, v, s1, s2
        integer :: j, i, n
        integer(int64) :: cnt

        call rbergomi_vix_square(base, t, a, c, b)
        call rbergomi_factors(base, w, g)
        n = nint(t*20000)
        dt = t/n
        s1 = 0
        s2 = 0
        cnt = 0
        do j = 1, np
            y = 0
            do i = 1, n
                cnt = cnt + 1
                y = y*exp(-g*dt) + sqrt(-em1(-2*g*dt)/(2*g))*counter_normal(cnt, 61_int64, 5_int64)
            end do
            v = sqrt(sum(a*exp(base%eta*matmul(c, y) - b)))
            s1 = s1 + v
            s2 = s2 + v*v
        end do
        mean = s1/np
        se = sqrt(max(s2/np - mean**2, 0.0_dp)/np)
    end subroutine scheme_future

    pure elemental real(dp) function em1(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            em1 = x*(1 + x*(0.5_dp + x/6))
        else
            em1 = exp(x) - 1
        end if
    end function em1

    ! SPX: put-call parity (exact), and against plain Monte Carlo of ln S
    ! (Euler factors with fine steps, the exact continuous compensator, its
    ! own W' and random numbers).
    subroutine spx_checks()
        type(rbergomi_result) :: o(6)
        real(dp) :: k(3), ref(3), se(3), s0, r, q, t
        integer :: i

        s0 = 5000
        r = 0.04_dp
        q = 0.012_dp
        t = 0.25_dp
        k = [4500.0_dp, 5000.0_dp, 5400.0_dp]
        call rbergomi_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], s0, [k, k], t, r, q, base, o)
        do i = 1, 3
            call check(o(i)%price - o(i+3)%price, s0*exp(-q*t) - k(i)*exp(-r*t), 1.0e-11_dp, 'rBergomi SPX parity')
        end do
        call plain(s0, k, t, r, q, ref, se)
        print '(a,3f10.4,a,3f10.4,a,3f8.4,a,3f8.4)', 'rBergomi SPX calls:', o(1:3)%price, '; plain MC', ref, &
            '; se', o(1:3)%standard_error, ',', se
        do i = 1, 3
            if (abs(o(i)%price - ref(i)) > 4*sqrt(se(i)**2 + o(i)%standard_error**2) + 2.0e-3_dp*ref(i)) &
                error stop 'rBergomi SPX vs plain Monte Carlo'
        end do
    end subroutine spx_checks

    subroutine plain(s0, k, t, r, q, ref, se)
        real(dp), intent(in) :: s0, k(:), t, r, q
        real(dp), intent(out) :: ref(:), se(:)
        integer, parameter :: np = 40000
        real(dp) :: w(12), g(12), y(12), dt, v, x, dw, s1(size(k)), s2(size(k)), p(size(k))
        real(dp), allocatable :: xi(:), hv(:)
        integer :: j, i, n
        integer(int64) :: c

        call rbergomi_factors(base, w, g)
        n = ceiling(t*20000)
        dt = t/n
        allocate(xi(n), hv(n))
        do i = 1, n
            xi(i) = rbergomi_forward_variance(base, (i - 1)*dt)
            hv(i) = 0.5_dp*base%eta**2*dot_product(w, matmul(rbergomi_covariance(g, (i - 1)*dt), w))
        end do
        c = 0
        s1 = 0
        s2 = 0
        do j = 1, np
            y = 0
            x = 0
            do i = 1, n
                c = c + 1
                v = xi(i)*exp(base%eta*dot_product(w, y) - hv(i))
                dw = sqrt(dt)*counter_normal(c, 64_int64, 5_int64)
                x = x - 0.5_dp*v*dt + sqrt(v)*(base%rho*dw + sqrt(1 - base%rho**2)*sqrt(dt)* &
                    counter_normal(c, 65_int64, 5_int64))
                y = y - g*y*dt + dw
            end do
            p = max(s0*exp((r - q)*t + x) - k, 0.0_dp)*exp(-r*t)
            s1 = s1 + p
            s2 = s2 + p*p
        end do
        ref = s1/np
        se = sqrt(max(s2/np - ref**2, 0.0_dp)/np)
    end subroutine plain

    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        integer, parameter :: paths = 4096, steps = 250
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(rbergomi_result) :: p(5)
        type(rbergomi_vix_result) :: f, o(4)
        type(rbergomi_joint_fit_result) :: fit
        type(rbergomi_parameters) :: start, lower, upper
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
            call rbergomi_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, base, p, paths, steps)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = rbergomi_vix_future(base, ft(k), paths=paths)
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call rbergomi_vix_option_strip(vl(k)%side, base, vl(k)%strike, ft(k), r, o, paths=paths)
            vl(k)%price = o%price
        end do
        call rbergomi_spx_vix_residuals(base, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok, paths, steps)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) error stop 'rBergomi residuals at the truth'
        start = rbergomi_parameters(-0.8_dp, 0.13_dp, 1.6_dp, 0.033_dp, 0.045_dp, 3.3_dp)
        lower = rbergomi_parameters(-1.0_dp, 0.01_dp, 0.1_dp, 0.001_dp, 0.001_dp, 0.01_dp)
        upper = rbergomi_parameters(1.0_dp, 0.49_dp, 5.0_dp, 1.0_dp, 1.0_dp, 50.0_dp)
        fit = fit_rbergomi_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp], paths=paths, &
            steps_per_year=steps)
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'rBergomi joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,6f10.5)', '  fitted', fit%model%rho, fit%model%h, fit%model%eta, fit%model%xi0, fit%model%xi_inf, &
            fit%model%xi_kappa
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'rBergomi joint fit'
        call check(fit%model%h, base%h, 1.0e-4_dp, 'rBergomi fit H')
        call check(fit%model%eta, base%eta, 1.0e-4_dp, 'rBergomi fit eta')
        call check(fit%model%rho, base%rho, 1.0e-4_dp, 'rBergomi fit rho')
    end subroutine joint_recovery
end program test_rbergomi

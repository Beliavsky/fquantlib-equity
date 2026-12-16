program test_qrheston
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok
    use qf_mc_random, only: counter_normal
    use qf_qrheston, only: qrh_parameters, qrh_result, qrh_vix_result, qrh_kernel, qrh_variance_functional, &
        qrh_expected_variance, qrh_vix_future, qrh_vix_option_strip, qrh_price_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, qrh_joint_fit_result, fit_qrh_spx_vix, qrh_spx_vix_residuals
    implicit none
    real(dp), parameter :: tau = 30.0_dp/365
    ! V0 = 0.4 * 0.3^2 + 0.004 = 0.04; falls raise V while Z < b.
    type(qrh_parameters), parameter :: base = qrh_parameters(0.7_dp, 0.6_dp, 1.2_dp, 0.1_dp, 0.4_dp, 0.3_dp, &
        0.004_dp, 0.0_dp)
    real(dp) :: worst = 0

    call kernel_check()
    call functional_check()
    call forward_moments_check()
    call vix_checks()
    call spx_checks()
    call joint_recovery()
    print '(a,es9.2)', 'test_qrheston: all passed, worst relative error ', worst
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

    ! The factor sum against the kernel t^(alpha-1)/Gamma(alpha) away from
    ! the ends of the rate grid.
    subroutine kernel_check()
        real(dp) :: w(20), g(20), t
        real(dp), parameter :: ts(4) = [0.02_dp, 0.1_dp, 0.5_dp, 2.0_dp]
        integer :: i, n
        type(qrh_parameters) :: m

        do n = 12, 20, 8
            m = base
            m%factors = n
            call qrh_kernel(m, w(:n), g(:n))
            do i = 1, 4
                t = ts(i)
                print '(a,i0,a,f5.2,a,2f10.5)', 'QRH kernel, ', n, ' factors, t =', t, ': sum, exact', &
                    sum(w(:n)*exp(-g(:n)*t)), t**(m%alpha - 1)/gamma(m%alpha)
                call check(sum(w(:n)*exp(-g(:n)*t)), t**(m%alpha - 1)/gamma(m%alpha), 3.0e-3_dp, 'kernel')
            end do
        end do
    end subroutine kernel_check

    ! Independent Euler simulation of Y from y, fine steps: mean of int V.
    subroutine mc_integral(m, y0, s, npaths, mean, se)
        type(qrh_parameters), intent(in) :: m
        real(dp), intent(in) :: y0(:), s
        integer, intent(in) :: npaths
        real(dp), intent(out) :: mean, se
        real(dp) :: w(m%factors), g(m%factors), y(m%factors), dt, z, v, acc, s1, s2
        integer :: n, j, i
        integer(int64) :: c

        call qrh_kernel(m, w, g)
        n = ceiling(s*20000)
        dt = s/n
        s1 = 0
        s2 = 0
        c = 0
        do j = 1, npaths
            y = y0
            acc = 0
            do i = 1, n
                c = c + 1
                z = m%z0 + dot_product(w, y)
                v = m%a*(z - m%b)**2 + m%c
                acc = acc + v*dt
                y = y + (-g*y + m%lambda*(m%theta - z))*dt + sqrt(v*dt)*counter_normal(c, 91_int64, 7_int64)
            end do
            s1 = s1 + acc
            s2 = s2 + acc*acc
        end do
        mean = s1/npaths
        se = sqrt(max(s2/npaths - mean**2, 0.0_dp)/npaths)
    end subroutine mc_integral

    ! f(s, y) = E[int_0^s V du | Y_0 = y] from the moment ODEs against Monte
    ! Carlo, from Y = 0 over half a year and from a displaced state over 30
    ! days, within 4 standard errors plus 0.2% (Euler bias).
    subroutine functional_check()
        real(dp) :: f0, g(12), q(12, 12), y(12), mean, se, exact
        integer :: i

        exact = qrh_expected_variance(base, 0.5_dp)
        call mc_integral(base, [(0.0_dp, i = 1, 12)], 0.5_dp, 4000, mean, se)
        print '(a,3es13.5)', 'QRH int_0^0.5 E[V]: ODE, Monte Carlo, se', exact, mean, se
        if (abs(exact - mean) > 4*se + 2.0e-3_dp*exact) error stop 'QRH expected variance'
        y = [(0.08_dp*(-1)**i, i = 1, 12)]
        y(1:3) = -0.15_dp
        call qrh_variance_functional(base, tau, f0, g, q)
        exact = f0 + dot_product(g, y) + dot_product(y, matmul(q, y))
        call mc_integral(base, y, tau, 8000, mean, se)
        print '(a,3es13.5)', 'QRH 30-day int V from a displaced state: ODE, Monte Carlo, se', exact, mean, se
        if (abs(exact - mean) > 4*se + 2.0e-3_dp*exact) error stop 'QRH variance functional'
        if (abs(qrh_expected_variance(base, 0.0_dp)) > 0) error stop 'QRH f(0)'
        ! Shifting z0, b and theta together leaves the model unchanged.
        call check(qrh_expected_variance(shifted(0.07_dp), 0.5_dp), qrh_expected_variance(base, 0.5_dp), 1.0e-12_dp, &
            'QRH shift invariance')
    end subroutine functional_check

    pure type(qrh_parameters) function shifted(delta) result(m)
        real(dp), intent(in) :: delta

        m = base
        m%z0 = m%z0 + delta
        m%b = m%b + delta
        m%theta = m%theta + delta
    end function shifted

    ! The backward functional against forward moment equations (derived
    ! separately): m = E[Y], M = E[Y Y'] from Y_0 = y,
    !   m' = A m + beta,  M' = A M + M A' + beta m' + m beta' + E[V] e e',
    ! E[V] = a (d^2 + 2 d w.m + w'M w) + c, integrated by RK4 with small steps
    ! along with int E[V].
    subroutine forward_moments_check()
        integer, parameter :: n = 12, steps = 20000
        real(dp) :: w(n), g(n), amat(n, n), beta(n), y(n), m(n), mm(n, n), f0, gg(n), q(n, n), s, h, iv, &
            km(n, 4), kmm(n, n, 4), kv(4), d, exact
        integer :: i, j, st

        call qrh_kernel(base, w, g)
        do i = 1, n
            amat(i, :) = -base%lambda*w
            amat(i, i) = amat(i, i) - g(i)
        end do
        beta = base%lambda*(base%theta - base%z0)
        d = base%z0 - base%b
        y = [(0.08_dp*(-1)**i, i = 1, n)]
        y(1:3) = -0.15_dp
        do j = 1, 2
            s = merge(tau, 0.5_dp, j == 1)
            m = y
            mm = spread(y, 2, n)*spread(y, 1, n)
            iv = 0
            h = s/steps
            do st = 1, steps
                call rates(amat, beta, w, d, m, mm, km(:, 1), kmm(:, :, 1), kv(1))
                call rates(amat, beta, w, d, m + 0.5_dp*h*km(:, 1), mm + 0.5_dp*h*kmm(:, :, 1), km(:, 2), kmm(:, :, 2), kv(2))
                call rates(amat, beta, w, d, m + 0.5_dp*h*km(:, 2), mm + 0.5_dp*h*kmm(:, :, 2), km(:, 3), kmm(:, :, 3), kv(3))
                call rates(amat, beta, w, d, m + h*km(:, 3), mm + h*kmm(:, :, 3), km(:, 4), kmm(:, :, 4), kv(4))
                m = m + h/6*(km(:, 1) + 2*km(:, 2) + 2*km(:, 3) + km(:, 4))
                mm = mm + h/6*(kmm(:, :, 1) + 2*kmm(:, :, 2) + 2*kmm(:, :, 3) + kmm(:, :, 4))
                iv = iv + h/6*(kv(1) + 2*kv(2) + 2*kv(3) + kv(4))
            end do
            call qrh_variance_functional(base, s, f0, gg, q)
            exact = f0 + dot_product(gg, y) + dot_product(y, matmul(q, y))
            print '(a,f6.3,a,2es20.12)', 'QRH int E[V] over', s, ' from a displaced state: backward, forward', &
                exact, iv
            call check(exact, iv, 1.0e-8_dp, 'QRH backward vs forward moments')
        end do
    end subroutine forward_moments_check

    ! Forward moment rates (forward_moments_check).
    subroutine rates(amat, beta, w, d, mv, mmv, dm, dmm, dv)
        real(dp), intent(in) :: amat(:,:), beta(:), w(:), d, mv(:), mmv(:,:)
        real(dp), intent(out) :: dm(:), dmm(:,:), dv
        real(dp) :: ev
        integer :: n

        n = size(mv)
        ev = base%a*(d*d + 2*d*dot_product(w, mv) + dot_product(w, matmul(mmv, w))) + base%c
        dm = matmul(amat, mv) + beta
        dmm = matmul(amat, mmv) + matmul(mmv, transpose(amat)) + spread(beta, 2, n)*spread(mv, 1, n) + &
            spread(mv, 2, n)*spread(beta, 1, n) + ev
        dv = ev
    end subroutine rates

    ! Prices from the model at the truth (both Monte Carlos with the fit's
    ! settings and fixed random numbers), then a fit from a perturbed start
    ! recovers it.
    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        integer, parameter :: paths = 4096, steps = 250
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(qrh_result) :: p(5)
        type(qrh_vix_result) :: f, o(4)
        type(qrh_joint_fit_result) :: fit
        type(qrh_parameters) :: start, lower, upper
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
            call qrh_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, base, p, paths, steps)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = qrh_vix_future(base, ft(k), paths=paths, steps_per_year=steps)
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call qrh_vix_option_strip(vl(k)%side, base, vl(k)%strike, ft(k), r, o, paths=paths, &
                steps_per_year=steps)
            vl(k)%price = o%price
        end do
        call qrh_spx_vix_residuals(base, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok, paths, steps)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) error stop 'QRH residuals at the truth'
        start = qrh_parameters(0.6_dp, 0.65_dp, 1.0_dp, 0.12_dp, 0.45_dp, 0.27_dp, 0.0045_dp, 0.0_dp)
        lower = qrh_parameters(-1.0_dp, 0.51_dp, 0.01_dp, -1.0_dp, 0.01_dp, -1.0_dp, 1.0e-4_dp, -1.0_dp)
        upper = qrh_parameters(1.0_dp, 0.99_dp, 20.0_dp, 1.0_dp, 5.0_dp, 1.0_dp, 0.1_dp, 1.0_dp)
        fit = fit_qrh_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp], paths=paths, &
            steps_per_year=steps)
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'QRH joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,7f10.5)', '  fitted', fit%model%rho, fit%model%alpha, fit%model%lambda, fit%model%theta, &
            fit%model%a, fit%model%b, fit%model%c
        print '(a,7f10.5)', '  truth ', base%rho, base%alpha, base%lambda, base%theta, base%a, base%b, base%c
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'QRH joint fit'
        call check(fit%model%alpha, base%alpha, 1.0e-4_dp, 'QRH fit alpha')
        call check(fit%model%b, base%b, 1.0e-4_dp, 'QRH fit b')
        call check(fit%model%theta, base%theta, 1.0e-4_dp, 'QRH fit theta')
        call check(fit%model%rho, base%rho, 1.0e-4_dp, 'QRH fit rho')
    end subroutine joint_recovery

    ! Futures and options: put-call parity (exact), E[VIX^2] >= future^2,
    ! spot VIX at maturity 0 from the functional, time-step convergence, and
    ! a brute-force nested Monte Carlo of the future and a call.
    subroutine vix_checks()
        type(qrh_vix_result) :: o(4), f, f2, f0r
        real(dp) :: k(2), ref(2), se(2)
        integer :: i

        k = [18.0_dp, 26.0_dp]
        call qrh_vix_option_strip([qf_call, qf_call, qf_put, qf_put], base, [k, k], 0.1_dp, 0.03_dp, o)
        do i = 1, 2
            call check(o(i)%price - o(i+2)%price, exp(-0.03_dp*0.1_dp)*(o(i)%future - k(i)), 1.0e-12_dp, &
                'QRH VIX parity')
        end do
        print '(a,4f9.4,a,2f9.4)', 'QRH VIX calls/puts 18, 26 at 0.1:', o%price, '; future, sqrt E[VIX^2]', &
            o(1)%future, sqrt(o(1)%expected_square)
        if (.not. (o(1)%future < sqrt(o(1)%expected_square))) error stop 'QRH Jensen'
        f0r = qrh_vix_future(base, 0.0_dp)
        call check(f0r%future, sqrt(f0r%expected_square), 1.0e-12_dp, 'QRH spot VIX')
        call check(f0r%future, 100*sqrt(qrh_expected_variance(base, tau)/tau), 1.0e-12_dp, 'QRH spot VIX (2)')
        f = qrh_vix_future(base, 0.25_dp)
        f2 = qrh_vix_future(base, 0.25_dp, steps_per_year=4000)
        print '(a,4f10.5)', 'QRH VIX future at 0.25, 1000 and 4000 steps/year, se:', f%future, f2%future, &
            f%standard_error, f2%standard_error
        call check(f%future, f2%future, 3.0e-3_dp, 'QRH VIX future steps')
        call nested(0.1_dp, k(2), ref, se)
        print '(a,4f10.5)', 'QRH nested Monte Carlo future, call 26 (and se):', ref(1), ref(2), se
        if (abs(o(1)%future - ref(1)) > 4*se(1) + 2.0e-3_dp*ref(1)) error stop 'QRH VIX future vs nested'
        if (abs(o(2)%price/exp(-0.03_dp*0.1_dp) - ref(2)) > 4*se(2) + 5.0e-3_dp*ref(2)) &
            error stop 'QRH VIX call vs nested'
    end subroutine vix_checks

    ! Outer Euler paths to t (fine steps), VIX from 200 inner paths each.
    subroutine nested(t, strike, ref, se)
        real(dp), intent(in) :: t, strike
        real(dp), intent(out) :: ref(2), se(2)
        integer, parameter :: nout = 3000, nin = 200
        real(dp) :: w(12), g(12), y(12), x(12), dt, z, v, acc, vx, s1(2), s2(2), p(2)
        integer :: o, j, i, n, ni
        integer(int64) :: c

        call qrh_kernel(base, w, g)
        n = ceiling(t*8000)
        dt = t/n
        ni = ceiling(tau*8000)
        c = 0
        s1 = 0
        s2 = 0
        do o = 1, nout
            y = 0
            do i = 1, n
                c = c + 1
                z = base%z0 + dot_product(w, y)
                v = base%a*(z - base%b)**2 + base%c
                y = y + (-g*y + base%lambda*(base%theta - z))*dt + sqrt(v*dt)*counter_normal(c, 92_int64, 7_int64)
            end do
            acc = 0
            do j = 1, nin
                x = y
                do i = 1, ni
                    c = c + 1
                    z = base%z0 + dot_product(w, x)
                    v = base%a*(z - base%b)**2 + base%c
                    acc = acc + v*tau/ni
                    x = x + (-g*x + base%lambda*(base%theta - z))*tau/ni + &
                        sqrt(v*tau/ni)*counter_normal(c, 93_int64, 7_int64)
                end do
            end do
            vx = 100*sqrt(acc/nin/tau)
            p = [vx, max(vx - strike, 0.0_dp)]
            s1 = s1 + p
            s2 = s2 + p*p
        end do
        ref = s1/nout
        se = sqrt(max(s2/nout - ref**2, 0.0_dp)/nout)
    end subroutine nested

    ! SPX: put-call parity (exact), against plain Monte Carlo of ln S with
    ! an independent W' (Euler, own random numbers), and rho = 1 (the paper's
    ! model) against plain Monte Carlo too.
    subroutine spx_checks()
        type(qrh_result) :: o(6)
        type(qrh_parameters) :: m
        real(dp) :: k(3), ref(3), se(3), s0, r, q, t
        integer :: i, j

        s0 = 5000
        r = 0.04_dp
        q = 0.012_dp
        t = 0.25_dp
        k = [4500.0_dp, 5000.0_dp, 5400.0_dp]
        do j = 1, 2
            m = base
            if (j == 2) m%rho = 1
            call qrh_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], s0, [k, k], t, r, q, m, o)
            do i = 1, 3
                call check(o(i)%price - o(i+3)%price, s0*exp(-q*t) - k(i)*exp(-r*t), 1.0e-11_dp, 'QRH SPX parity')
            end do
            call plain(m, s0, k, t, r, q, ref, se)
            print '(a,f4.1,a,3f10.4,a,3f10.4,a,3f8.4)', 'QRH SPX calls, rho', m%rho, ':', o(1:3)%price, &
                '; plain MC', ref, '; se', se
            do i = 1, 3
                if (abs(o(i)%price - ref(i)) > 4*sqrt(se(i)**2 + o(i)%standard_error**2) + 1.0e-3_dp*ref(i)) &
                    error stop 'QRH SPX vs plain Monte Carlo'
            end do
        end do
    end subroutine spx_checks

    subroutine plain(m, s0, k, t, r, q, ref, se)
        type(qrh_parameters), intent(in) :: m
        real(dp), intent(in) :: s0, k(:), t, r, q
        real(dp), intent(out) :: ref(:), se(:)
        integer, parameter :: np = 40000
        real(dp) :: w(12), g(12), y(12), dt, z, v, x, dw, s1(size(k)), s2(size(k)), p(size(k))
        integer :: j, i, n
        integer(int64) :: c

        call qrh_kernel(m, w, g)
        n = ceiling(t*4000)
        dt = t/n
        c = 0
        s1 = 0
        s2 = 0
        do j = 1, np
            y = 0
            x = 0
            do i = 1, n
                c = c + 1
                z = m%z0 + dot_product(w, y)
                v = m%a*(z - m%b)**2 + m%c
                dw = sqrt(dt)*counter_normal(c, 94_int64, 7_int64)
                x = x - 0.5_dp*v*dt + sqrt(v)*(m%rho*dw + sqrt(1 - m%rho**2)*sqrt(dt)* &
                    counter_normal(c, 95_int64, 7_int64))
                y = y + (-g*y + m%lambda*(m%theta - z))*dt + sqrt(v)*dw
            end do
            p = max(s0*exp((r - q)*t + x) - k, 0.0_dp)*exp(-r*t)
            s1 = s1 + p
            s2 = s2 + p*p
        end do
        ref = s1/np
        se = sqrt(max(s2/np - ref**2, 0.0_dp)/np)
    end subroutine plain
end program test_qrheston

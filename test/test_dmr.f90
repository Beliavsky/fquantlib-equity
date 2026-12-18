program test_dmr
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, iv_result
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_implied_vol
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, dmr_joint_fit_result, fit_dmr_spx_vix, dmr_spx_vix_residuals
    use qf_mc_random, only: counter_pair
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_dmr, only: dmr_parameters, dmr_result, dmr_vix_result, dmr_price_strip, dmr_vix_future, &
        dmr_vix_option_strip, dmr_forward_variance, dmr_vix_coefficients
    implicit none
    ! v0 vp0 kappa1 kappa2 theta eta1 eta2 alpha beta rho1 rho2 rho12
    type(dmr_parameters), parameter :: lognormal = dmr_parameters(0.04_dp, 0.045_dp, 8.0_dp, 0.5_dp, 0.05_dp, &
        2.0_dp, 0.7_dp, 1.0_dp, 1.0_dp, -0.7_dp, -0.4_dp, 0.3_dp)
    real(dp) :: worst = 0

    call coefficients()
    call deterministic_limit()
    call heston_limit()
    call parity_and_smile()
    call elastic_variance()
    call joint_recovery()
    print '(a,es9.2)', 'test_dmr: all passed, worst relative error ', worst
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

    ! c0 + c1 v + c2 v' against the window average of E[v], by a fine
    ! midpoint rule, for kappa1 far from, equal to and close to kappa2.
    subroutine coefficients()
        type(dmr_parameters) :: m
        real(dp) :: c0, c1, c2, avg, k2(3)
        integer :: i, j

        k2 = [0.5_dp, 8.0_dp, 8.0_dp + 1.0e-9_dp]
        do j = 1, 3
            m = lognormal
            m%kappa2 = k2(j)
            call dmr_vix_coefficients(m, vix_term_30d, c0, c1, c2)
            avg = 0
            do i = 1, 200000
                avg = avg + dmr_forward_variance(m, (i - 0.5_dp)*vix_term_30d/200000)
            end do
            avg = avg/200000
            call check(c0 + c1*m%v0 + c2*m%vp0, avg, 1.0e-10_dp, 'VIX^2 coefficients')
        end do
    end subroutine coefficients

    ! eta1 = eta2 = 0: deterministic variance. VIX and SPX are closed forms in
    ! the forward variance, up to the scheme's O(dt) drift error.
    subroutine deterministic_limit()
        type(dmr_parameters) :: m
        type(dmr_vix_result) :: f
        type(dmr_result) :: o(3)
        real(dp) :: ev, w, kk(3), t
        integer :: i

        m = lognormal
        m%eta1 = 0
        m%eta2 = 0
        m%rho1 = 0        ! with spot-vol correlation the spot still loads on W: Monte Carlo noise
        m%rho2 = 0
        t = 0.3_dp
        f = dmr_vix_future(m, t, paths=64, steps_per_year=20000)
        ev = 0
        do i = 1, 20000
            ev = ev + dmr_forward_variance(m, t + (i - 0.5_dp)*vix_term_30d/20000)
        end do
        call check(f%future, sqrt(1.0e4_dp*ev/20000), 2.0e-4_dp, 'eta = 0 VIX')
        w = 0
        do i = 1, 20000
            w = w + dmr_forward_variance(m, (i - 0.5_dp)*0.5_dp/20000)*0.5_dp/20000
        end do
        kk = [80.0_dp, 100.0_dp, 120.0_dp]
        call dmr_price_strip([qf_put, qf_call, qf_call], 100.0_dp, kk, 0.5_dp, 0.03_dp, 0.01_dp, m, o, 64, 20000)
        do i = 1, 3
            call check(o(i)%price, bs(merge(qf_put, qf_call, i == 1), 100.0_dp, kk(i), 0.5_dp, 0.03_dp, 0.01_dp, &
                w), 2.0e-4_dp, 'eta = 0 Black-Scholes')
        end do
    end subroutine deterministic_limit

    ! eta2 = 0, v' = theta, alpha = 1/2: v is a CIR process and the model is
    ! Heston (kappa1, theta, eta1, rho1). SPX, VIX futures and VIX options
    ! against the Heston pricers.
    subroutine heston_limit()
        type(dmr_parameters) :: m
        type(heston_parameters) :: h
        type(dmr_result) :: o(5)
        type(heston_result) :: hr(5)
        type(dmr_vix_result) :: vo(4), vf
        type(heston_vix_option_result) :: ho(4)
        type(heston_vix_future_result) :: hf
        real(dp) :: kk(5), vk(4), tol
        integer :: side(5), l

        m = dmr_parameters(0.04_dp, 0.04_dp, 3.0_dp, 1.0_dp, 0.04_dp, 0.4_dp, 0.0_dp, 0.5_dp, 0.5_dp, -0.7_dp, &
            0.0_dp, 0.0_dp)
        h = heston_parameters(0.04_dp, 3.0_dp, 0.04_dp, 0.4_dp, -0.7_dp)
        kk = [85.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 115.0_dp]
        side = [qf_put, qf_put, qf_call, qf_call, qf_call]
        call dmr_price_strip(side, 100.0_dp, kk, 0.25_dp, 0.03_dp, 0.01_dp, m, o, 65536, 2000)
        hr = heston_price(side, 100.0_dp, kk, 0.25_dp, 0.03_dp, 0.01_dp, h)
        do l = 1, 5
            print '(a,f8.2,3f10.5)', 'Heston limit SPX K, DMR, Heston, se:', kk(l), o(l)%price, hr(l)%price, &
                o(l)%standard_error
            if (o(l)%status /= qf_ok) error stop 'DMR SPX status'
            if (abs(o(l)%price - hr(l)%price) > 4*o(l)%standard_error + 2.0e-3_dp) error stop 'Heston limit SPX'
        end do
        vf = dmr_vix_future(m, 0.1_dp, paths=65536, steps_per_year=2000)
        hf = heston_vix_future(h, 0.1_dp)
        print '(a,3f10.5)', 'Heston limit VIX future, DMR, Heston, se:', vf%future, hf%price, vf%standard_error
        if (abs(vf%future - hf%price) > 4*vf%standard_error + 2.0e-3_dp) error stop 'Heston limit VIX future'
        vk = [16.0_dp, 19.0_dp, 22.0_dp, 26.0_dp]
        call dmr_vix_option_strip([qf_put, qf_call, qf_call, qf_call], m, vk, 0.1_dp, 0.03_dp, vo, paths=65536, &
            steps_per_year=2000)
        call heston_vix_option_strip([qf_put, qf_call, qf_call, qf_call], h, vk, 0.1_dp, 0.03_dp, ho)
        do l = 1, 4
            tol = 4*vo(l)%standard_error + 2.0e-3_dp
            print '(a,f8.2,3f10.5)', 'Heston limit VIX K, DMR, Heston, se:', vk(l), vo(l)%price, ho(l)%price, &
                vo(l)%standard_error
            if (abs(vo(l)%price - ho(l)%price) > tol) error stop 'Heston limit VIX option'
        end do
    end subroutine heston_limit

    ! Put-call parity (SPX and VIX), reproducibility, and the VIX smile: up
    ! for the lognormal model, flatter for the square-root one.
    subroutine parity_and_smile()
        type(dmr_result) :: o(6), o2(6)
        type(dmr_vix_result) :: v(2), s(4)
        type(dmr_parameters) :: m
        type(iv_result) :: ivr
        real(dp) :: k(3), mk(4), iv(4, 2)
        integer :: i, j

        k = [4500.0_dp, 5000.0_dp, 5400.0_dp]
        call dmr_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, lognormal, o, 16384, 500)
        do i = 1, 3
            call check(o(i)%price - o(i+3)%price, 5000*exp(-0.012_dp*0.25_dp) - k(i)*exp(-0.04_dp*0.25_dp), &
                1.0e-11_dp, 'SPX parity')
        end do
        call dmr_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, lognormal, o2, 16384, 500)
        if (any(o2%price /= o%price)) error stop 'DMR SPX not reproducible'
        call dmr_vix_option_strip([qf_call, qf_put], lognormal, [22.0_dp, 22.0_dp], 0.1_dp, 0.02_dp, v, &
            paths=16384, steps_per_year=500)
        call check(v(1)%price - v(2)%price, exp(-0.02_dp*0.1_dp)*(v(1)%future - 22), 1.0e-10_dp, 'VIX parity')
        do j = 1, 2
            m = lognormal
            if (j == 2) then
                m%alpha = 0.5_dp
                m%beta = 0.5_dp
                m%eta1 = lognormal%eta1*sqrt(lognormal%v0)       ! same local vol-of-vol at v0
                m%eta2 = lognormal%eta2*sqrt(lognormal%vp0)
            end if
            v = dmr_vix_option_strip_future(m)
            mk = [0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]*v(1)%future
            call dmr_vix_option_strip([qf_call, qf_call, qf_call, qf_call], m, mk, 0.1_dp, 0.0_dp, s, &
                paths=32768, steps_per_year=1000)
            do i = 1, 4
                ivr = vix_option_implied_vol(qf_call, s(i)%future, mk(i), 0.1_dp, 0.0_dp, s(i)%price)
                iv(i, j) = ivr%vol
            end do
        end do
        print '(a,4f8.4)', 'VIX implied vols at 0.9, 1, 1.2, 1.5 F, alpha = beta = 1:  ', iv(:, 1)
        print '(a,4f8.4)', 'VIX implied vols at 0.9, 1, 1.2, 1.5 F, alpha = beta = 1/2:', iv(:, 2)
        if (.not. (iv(4, 1) > iv(2, 1))) error stop 'lognormal DMR: the VIX smile should slope up'
        if (.not. (iv(4, 1) - iv(2, 1) > iv(4, 2) - iv(2, 2))) error stop 'alpha = 1 should be steeper than 1/2'
    end subroutine parity_and_smile

    ! alpha = 3/2 (vol of log v rising with v), one factor (eta2 = 0, v'0 =
    ! theta): the VIX future and two calls against an independent log-Euler
    ! simulation of v with 10,000 steps a year. And the VIX smile at alpha =
    ! 3/2 is steeper than at alpha = 1 with the same local vol-of-vol at v0.
    subroutine elastic_variance()
        integer, parameter :: npath = 100000, nstep = 1000
        real(dp), parameter :: t = 0.1_dp
        type(dmr_parameters) :: m, m1
        type(dmr_vix_result) :: o(2), f, s(2)
        type(iv_result) :: ivr
        real(dp) :: c0, c1, c2, dt, x, v, z1, z2, vix, y(3), s1(3), s2(3), mean, se, ref(3), kk(2), iv(2, 2), mk(2)
        integer :: p, i, l, j

        m = dmr_parameters(0.04_dp, 0.04_dp, 3.0_dp, 1.0_dp, 0.04_dp, 6.0_dp, 0.0_dp, 1.5_dp, 1.0_dp, -0.7_dp, &
            0.0_dp, 0.0_dp)
        f = dmr_vix_future(m, t, paths=65536, steps_per_year=2000)
        kk = [20.0_dp, 26.0_dp]
        call dmr_vix_option_strip([qf_call, qf_call], m, kk, t, 0.0_dp, o, paths=65536, steps_per_year=2000)
        call dmr_vix_coefficients(m, vix_term_30d, c0, c1, c2)
        dt = t/nstep
        s1 = 0
        s2 = 0
        do p = 1, npath
            x = log(m%v0)
            do i = 0, nstep - 1, 2
                call counter_pair(int(p - 1, int64)*nstep + i, 88_int64, 4242_int64, z1, z2)
                v = exp(x)
                x = x + (m%kappa1*(m%theta - v)/v - 0.5_dp*m%eta1**2*v**(2*m%alpha - 2))*dt + &
                    m%eta1*v**(m%alpha - 1)*sqrt(dt)*z1
                v = exp(x)
                x = x + (m%kappa1*(m%theta - v)/v - 0.5_dp*m%eta1**2*v**(2*m%alpha - 2))*dt + &
                    m%eta1*v**(m%alpha - 1)*sqrt(dt)*z2
            end do
            vix = 100*sqrt(c0 + c1*exp(x) + c2*m%theta)
            y = [vix, max(vix - kk(1), 0.0_dp), max(vix - kk(2), 0.0_dp)]
            s1 = s1 + y
            s2 = s2 + y*y
        end do
        ref = [f%future, o(1)%price, o(2)%price]
        do l = 1, 3
            mean = s1(l)/npath
            se = sqrt(max(s2(l)/npath - mean**2, 0.0_dp)/npath)
            print '(a,i2,3f10.5)', 'alpha = 3/2, item (future, calls 20, 26): DMR, log-Euler, se:', l, ref(l), mean, se
            if (abs(ref(l) - mean) > 4*se + 3.0e-3_dp*abs(mean)) error stop 'alpha = 3/2 VIX'
        end do
        do j = 1, 2
            m1 = m
            if (j == 2) then
                m1%alpha = 1
                m1%eta1 = m%eta1*sqrt(m%v0)        ! same local vol-of-vol at v0
            end if
            mk = [1.0_dp, 1.5_dp]*f%future
            call dmr_vix_option_strip([qf_call, qf_call], m1, mk, t, 0.0_dp, s, paths=32768, steps_per_year=1000)
            do i = 1, 2
                ivr = vix_option_implied_vol(qf_call, s(i)%future, mk(i), t, 0.0_dp, s(i)%price)
                iv(i, j) = ivr%vol
            end do
        end do
        print '(a,2f8.4,a,2f8.4)', 'VIX vols at F and 1.5 F: alpha = 3/2', iv(:, 1), ', alpha = 1', iv(:, 2)
        if (.not. (iv(2, 1) - iv(1, 1) > iv(2, 2) - iv(1, 2))) error stop 'alpha = 3/2 should be steeper than 1'
    end subroutine elastic_variance

    function dmr_vix_option_strip_future(m) result(v)
        type(dmr_parameters), intent(in) :: m
        type(dmr_vix_result) :: v(2)

        call dmr_vix_option_strip([qf_call, qf_put], m, [20.0_dp, 20.0_dp], 0.1_dp, 0.0_dp, v, paths=32768, &
            steps_per_year=1000)
    end function dmr_vix_option_strip_future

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
    ! a few percent off, with alpha, beta and rho12 held, returns to rmse ~ 0.
    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        integer, parameter :: paths = 4096, steps = 250
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(dmr_result) :: p(5)
        type(dmr_vix_result) :: f, o(4)
        type(dmr_joint_fit_result) :: fit
        type(dmr_parameters) :: start, lower, upper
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
            call dmr_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, lognormal, p, paths, steps)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = dmr_vix_future(lognormal, ft(k), paths=paths, steps_per_year=steps)
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call dmr_vix_option_strip(vl(k)%side, lognormal, vl(k)%strike, ft(k), r, o, paths=paths, &
                steps_per_year=steps)
            vl(k)%price = o%price
        end do
        call dmr_spx_vix_residuals(lognormal, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok, paths, steps)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) error stop 'DMR residuals at the truth'
        start = dmr_parameters(0.041_dp, 0.044_dp, 8.2_dp, 0.49_dp, 0.051_dp, 1.95_dp, 0.72_dp, 1.0_dp, 1.0_dp, &
            -0.69_dp, -0.41_dp, 0.3_dp)
        lower = dmr_parameters(0.001_dp, 0.001_dp, 0.5_dp, 0.05_dp, 0.001_dp, 0.05_dp, 0.01_dp, 1.0_dp, 1.0_dp, &
            -0.99_dp, -0.99_dp, 0.3_dp)
        upper = dmr_parameters(1.0_dp, 1.0_dp, 50.0_dp, 10.0_dp, 1.0_dp, 10.0_dp, 5.0_dp, 1.0_dp, 1.0_dp, 0.5_dp, &
            0.5_dp, 0.3_dp)
        fit = fit_dmr_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp], 40, paths, steps)
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'DMR joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,12f8.4)', '  fitted', fit%model%v0, fit%model%vp0, fit%model%kappa1, fit%model%kappa2, &
            fit%model%theta, fit%model%eta1, fit%model%eta2, fit%model%alpha, fit%model%beta, fit%model%rho1, &
            fit%model%rho2, fit%model%rho12
        if (fit%model%alpha /= 1 .or. fit%model%rho12 /= 0.3_dp) error stop 'DMR fit: held parameters moved'
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'DMR joint fit'
    end subroutine joint_recovery
end program test_dmr

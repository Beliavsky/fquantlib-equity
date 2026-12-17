program test_cont_kokholm
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, iv_result
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_implied_vol
    use qf_mc_random, only: counter_pair
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, ck_joint_fit_result, fit_ck_spx_vix, ck_spx_vix_residuals
    use qf_cont_kokholm, only: ck_parameters, ck_result, ck_vix_result, ck_price_strip, ck_vix_future, &
        ck_vix_option_strip, ck_forward_variance, ck_index_sigma2
    implicit none
    ! xi0 xi_inf xi_kappa sigma_z k lambda_j eta_j rho lambda_s mu_s delta_s
    type(ck_parameters), parameter :: base = ck_parameters(0.04_dp, 0.05_dp, 2.0_dp, 1.2_dp, 3.0_dp, 4.0_dp, &
        0.3_dp, -0.6_dp, 20.0_dp, -0.05_dp, 0.06_dp)
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: worst = 0

    call vix_brute_force()
    call deterministic_limit()
    call spx_brute_force()
    call log_contract()
    call parity_and_smile()
    call joint_recovery()
    print '(a,es9.2)', 'test_cont_kokholm: all passed, worst relative error ', worst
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

    real(dp) function uniform(z)
        real(dp), intent(in) :: z

        uniform = 0.5_dp*erfc(-z/sqrt(2.0_dp))
    end function uniform

    integer function poisson(lam, u) result(n)
        real(dp), intent(in) :: lam, u
        real(dp) :: pw, cum

        pw = exp(-lam)
        cum = pw
        n = 0
        do while (cum < u .and. n < 100)
            n = n + 1
            pw = pw*lam/n
            cum = cum + pw
        end do
    end function poisson

    ! ln E[exp(A_T)], written out independently of the module.
    real(dp) function phi_one(m, t)
        type(ck_parameters), intent(in) :: m
        real(dp), intent(in) :: t

        phi_one = 0.5_dp*m%sigma_z**2*(1 - exp(-2*m%k*t))/(2*m%k) + &
            m%lambda_j/m%k*log((1 - m%eta_j*exp(-m%k*t))/(1 - m%eta_j))
    end function phi_one

    ! VIX_T = 100 sqrt(V^T_0) exp((A - Phi(1))/2) with A sampled exactly
    ! (a Gaussian and exponential jumps at uniform times): the future, three
    ! calls and E[VIX^2] against the closed form and COS.
    subroutine vix_brute_force()
        integer, parameter :: n = 400000
        real(dp), parameter :: t = 0.13_dp
        type(ck_vix_result) :: o(3), f
        real(dp) :: kk(3), s1(4), s2(4), k0, a, z1, z2, vix, y(4), mean, se
        integer :: i, j, nj, l
        integer(int64) :: idx

        kk = [16.0_dp, 22.0_dp, 32.0_dp]
        f = ck_vix_future(base, t)
        call ck_vix_option_strip([qf_call, qf_call, qf_call], base, kk, t, 0.0_dp, o)
        k0 = 100*sqrt(ck_forward_variance(base, t))*exp(-0.5_dp*phi_one(base, t))
        s1 = 0
        s2 = 0
        do i = 1, n
            idx = int(i - 1, int64)*50
            call counter_pair(idx, 31_int64, 777_int64, z1, z2)
            a = base%sigma_z*sqrt((1 - exp(-2*base%k*t))/(2*base%k))*z1
            nj = poisson(base%lambda_j*t, uniform(z2))
            do j = 1, nj
                call counter_pair(idx + j, 31_int64, 777_int64, z1, z2)
                a = a + base%eta_j*(-log(uniform(z2)))*exp(-base%k*t*uniform(z1))
            end do
            vix = k0*exp(0.5_dp*a)
            y = [vix, (max(vix - kk(l), 0.0_dp), l = 1, 3)]
            s1 = s1 + y
            s2 = s2 + y*y
        end do
        do l = 1, 4
            mean = s1(l)/n
            se = sqrt(max(s2(l)/n - mean**2, 0.0_dp)/n)
            if (l == 1) then
                print '(a,3f10.5)', 'VIX future: COS, brute force, se:', f%future, mean, se
                if (abs(f%future - mean) > 4*se) error stop 'CK VIX future'
            else
                print '(a,f6.1,3f10.5)', 'VIX call K: COS, brute force, se:', kk(l-1), o(l-1)%price, mean, se
                if (abs(o(l-1)%price - mean) > 4*se) error stop 'CK VIX call'
            end if
        end do
        call check(f%expected_square, 1.0e4_dp*ck_forward_variance(base, t), 1.0e-14_dp, 'E[VIX^2]')
        call check(f%future, k0*exp(0.125_dp*base%sigma_z**2*(1 - exp(-2*base%k*t))/(2*base%k) + base%lambda_j/ &
            base%k*log((1 - 0.5_dp*base%eta_j*exp(-base%k*t))/(1 - 0.5_dp*base%eta_j))), 1.0e-13_dp, &
            'VIX future closed form')
    end subroutine vix_brute_force

    ! sigma_z = lambda_j = rho = 0: the variance is deterministic, VIX is
    ! 100 sqrt(V^T_0), and SPX is Merton on the clock sum V^{j tau}_0 dt_j.
    subroutine deterministic_limit()
        type(ck_parameters) :: m
        type(ck_vix_result) :: f
        type(ck_result) :: o(3)
        real(dp) :: kk(3), c, tau, t, s2l, kj, total, pw, fw
        integer :: i, j, n

        m = base
        m%sigma_z = 0
        m%lambda_j = 0
        m%rho = 0
        f = ck_vix_future(m, 0.2_dp)
        call check(f%future, 100*sqrt(ck_forward_variance(m, 0.2_dp)), 1.0e-13_dp, 'deterministic VIX')
        tau = vix_term_30d
        t = 0.3_dp
        c = 0
        do j = 0, 3
            c = c + ck_forward_variance(m, j*tau)*min(tau, t - j*tau)
        end do
        s2l = ck_index_sigma2(m)
        kj = exp(m%mu_s + 0.5_dp*m%delta_s**2) - 1
        kk = [80.0_dp, 100.0_dp, 120.0_dp]
        call ck_price_strip([qf_put, qf_call, qf_call], 100.0_dp, kk, t, 0.03_dp, 0.01_dp, m, o, 16)
        do i = 1, 3
            total = 0
            pw = exp(-m%lambda_s*c)
            do n = 0, 60
                if (n > 0) pw = pw*m%lambda_s*c/n
                fw = 100*exp(0.02_dp*t)*exp(n*(m%mu_s + 0.5_dp*m%delta_s**2) - m%lambda_s*c*kj)
                total = total + pw*bs(merge(qf_put, qf_call, i == 1), fw, kk(i), s2l*c + n*m%delta_s**2)
            end do
            call check(o(i)%price, exp(-0.03_dp*t)*total, 1.0e-10_dp, 'deterministic Merton')
        end do
    end subroutine deterministic_limit

    ! An independent simulation of the index itself: per period, the Brownian
    ! increment of the variance driver and its weighted integral jointly, the
    ! variance jumps, then the index increment with its own Brownian part and
    ! Merton jumps at rate lambda_s V. The model prices draw variance jumps at
    ! twice lambda_j and reweight.
    subroutine spx_brute_force()
        integer, parameter :: npath = 200000
        real(dp), parameter :: t = 0.25_dp, s0 = 100, r = 0.03_dp, q = 0.01_dp
        type(ck_result) :: o(5)
        real(dp) :: kk(5), sum1(5), sum2(5), tau, a, v, dwz, g, z(2), zz(2), ls, s2l, kj, dt, cg, sg, mean, se, &
            jumps, pay
        integer :: p, j, l, n, nj, side(5), nper
        integer(int64) :: idx

        kk = [85.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 115.0_dp]
        side = [qf_put, qf_put, qf_call, qf_call, qf_call]
        call ck_price_strip(side, s0, kk, t, r, q, base, o, 65536, reference_intensity=2*base%lambda_j)
        tau = vix_term_30d
        nper = ceiling(t/tau)
        s2l = ck_index_sigma2(base)
        kj = exp(base%mu_s + 0.5_dp*base%delta_s**2) - 1
        cg = (1 - exp(-base%k*tau))/base%k/sqrt(tau)
        sg = sqrt((1 - exp(-2*base%k*tau))/(2*base%k) - cg*cg)
        sum1 = 0
        sum2 = 0
        do p = 1, npath
            a = 0
            ls = log(s0) + (r - q)*t
            do j = 0, nper - 1
                idx = (int(p - 1, int64)*nper + j)*200
                dt = min(tau, t - j*tau)
                v = ck_forward_variance(base, j*tau)*exp(a - phi_one(base, j*tau))
                call counter_pair(idx, 57_int64, 99_int64, z(1), z(2))
                dwz = sqrt(dt)*z(1)
                g = base%sigma_z*(cg*z(1) + sg*z(2))
                ! index: Brownian part correlated with the driver, Merton jumps
                call counter_pair(idx + 1, 57_int64, 99_int64, zz(1), zz(2))
                ls = ls + sqrt(s2l*v)*(base%rho*dwz + sqrt(1 - base%rho**2)*sqrt(dt)*zz(1)) - &
                    0.5_dp*s2l*v*dt - base%lambda_s*v*dt*kj
                n = poisson(base%lambda_s*v*dt, uniform(zz(2)))
                do l = 1, n
                    call counter_pair(idx + 1 + l, 57_int64, 99_int64, zz(1), zz(2))
                    ls = ls + base%mu_s + base%delta_s*zz(1)
                end do
                ! variance driver to the next period start
                jumps = 0
                call counter_pair(idx + 100, 57_int64, 99_int64, zz(1), zz(2))
                nj = poisson(base%lambda_j*tau, uniform(zz(1)))
                do l = 1, nj
                    call counter_pair(idx + 100 + l, 57_int64, 99_int64, zz(1), zz(2))
                    jumps = jumps + base%eta_j*(-log(uniform(zz(2))))*exp(-base%k*tau*uniform(zz(1)))
                end do
                a = exp(-base%k*tau)*a + g + jumps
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
            print '(a,f8.2,3f10.5)', 'CK SPX K, model, brute force, combined se:', kk(l), o(l)%price, mean, &
                sqrt(se**2 + o(l)%standard_error**2)
            if (o(l)%status /= qf_ok) error stop 'CK SPX status'
            if (abs(o(l)%price - mean) > 4*sqrt(se**2 + o(l)%standard_error**2)) error stop 'CK SPX brute force'
        end do
    end subroutine spx_brute_force

    ! SPX and VIX agree at a period start: the forward log contract between
    ! tau and 2 tau, replicated from the model's SPX strips, is E[VIX_tau^2].
    subroutine log_contract()
        integer, parameter :: nk = 601
        type(ck_result), allocatable :: o(:)
        type(ck_vix_result) :: f
        real(dp) :: lc(2), tau, t, x, kk(nk), w, fwd, h
        integer :: i, j, sd(nk)

        tau = vix_term_30d
        allocate(o(nk))
        do j = 1, 2
            t = j*tau
            fwd = 100.0_dp
            h = 16*0.3_dp*sqrt(t)/(nk - 1)
            do i = 1, nk
                x = -8*0.3_dp*sqrt(t) + (i - 1)*h
                kk(i) = fwd*exp(x)
                sd(i) = merge(qf_put, qf_call, x < 0)
            end do
            call ck_price_strip(sd, 100.0_dp, kk, t, 0.0_dp, 0.0_dp, base, o, 65536)
            ! -2 E[ln S_T/F] = 2 int OTM(K)/K^2 dK, by Simpson in x = ln K/F on
            ! each side of the money (the OTM price has a kink at x = 0, the
            ! middle node, where put and call agree).
            lc(j) = 0
            do i = 1, nk
                if (i == 1 .or. i == nk) then
                    w = 1
                else if (i == (nk + 1)/2) then
                    w = 2
                else
                    w = merge(4.0_dp, 2.0_dp, mod(i, 2) == 0)
                end if
                lc(j) = lc(j) + 2*w*h/3*o(i)%price/kk(i)
            end do
        end do
        f = ck_vix_future(base, tau)
        print '(a,2f10.5)', 'forward log contract tau..2 tau from SPX, E[VIX_tau^2]:', 1.0e4_dp*(lc(2) - lc(1))/tau, &
            f%expected_square
        call check(1.0e4_dp*lc(1)/tau, 1.0e4_dp*ck_forward_variance(base, 0.0_dp), 1.0e-4_dp, 'first log contract')
        call check(1.0e4_dp*(lc(2) - lc(1))/tau, f%expected_square, 3.0e-3_dp, 'forward log contract')
    end subroutine log_contract

    subroutine parity_and_smile()
        type(ck_result) :: o(6), o2(6)
        type(ck_vix_result) :: v(2), s(5)
        type(iv_result) :: ivr
        real(dp) :: k(3), mk(5), iv(5)
        integer :: i

        k = [4500.0_dp, 5000.0_dp, 5400.0_dp]
        call ck_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, base, o, 16384, reference_intensity=6.0_dp)
        do i = 1, 3
            call check(o(i)%price - o(i+3)%price, 5000*exp(-0.012_dp*0.25_dp) - k(i)*exp(-0.04_dp*0.25_dp), &
                1.0e-11_dp, 'SPX parity')
        end do
        call ck_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, base, o2, 16384, reference_intensity=6.0_dp)
        if (any(o2%price /= o%price)) error stop 'CK SPX not reproducible'
        call ck_vix_option_strip([qf_call, qf_put], base, [22.0_dp, 22.0_dp], 0.1_dp, 0.02_dp, v)
        call check(v(1)%price - v(2)%price, exp(-0.02_dp*0.1_dp)*(v(1)%future - 22), 1.0e-12_dp, 'VIX parity')
        mk = [0.85_dp, 1.0_dp, 1.15_dp, 1.3_dp, 1.5_dp]*v(1)%future
        call ck_vix_option_strip([qf_call, qf_call, qf_call, qf_call, qf_call], base, mk, 0.1_dp, 0.0_dp, s)
        do i = 1, 5
            ivr = vix_option_implied_vol(qf_call, s(i)%future, mk(i), 0.1_dp, 0.0_dp, s(i)%price)
            iv(i) = ivr%vol
        end do
        print '(a,5f8.4)', 'VIX implied vols at 0.85, 1, 1.15, 1.3, 1.5 F:', iv
        if (.not. (iv(5) > iv(2) .and. iv(2) > iv(1))) error stop 'CK: the VIX smile should slope up'
    end subroutine parity_and_smile

    real(dp) function bs(side, f, k, v)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, v
        real(dp) :: d1

        d1 = (log(f/k) + 0.5_dp*v)/sqrt(v)
        bs = side*(f*0.5_dp*erfc(-side*d1/sqrt(2.0_dp)) - k*0.5_dp*erfc(-side*(d1 - sqrt(v))/sqrt(2.0_dp)))
    end function bs

    ! A small market priced by the model with the fit's own settings: the
    ! residuals vanish at the truth, and the fit from a start a few percent
    ! off, with xi_kappa and mu_s held, returns to rmse ~ 0.
    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        integer, parameter :: paths = 4096
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(ck_result) :: p(5)
        type(ck_vix_result) :: f, o(4)
        type(ck_joint_fit_result) :: fit
        type(ck_parameters) :: start, lower, upper
        real(dp) :: ft(2), fp(2), res(5*2 + 2 + 4*2), b(3), mny(5), vm(4), lref
        integer :: k
        logical :: ok

        start = ck_parameters(0.041_dp, 0.049_dp, 2.0_dp, 1.17_dp, 3.08_dp, 3.9_dp, 0.31_dp, -0.58_dp, 20.6_dp, &
            -0.05_dp, 0.059_dp)
        lref = start%lambda_j
        mny = [0.85_dp, 0.95_dp, 1.0_dp, 1.05_dp, 1.12_dp]
        vm = [0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        do k = 1, 2
            sl(k)%spot = s0
            sl(k)%maturity = merge(0.1_dp, 0.4_dp, k == 1)
            sl(k)%rate = r
            sl(k)%dividend_yield = q
            sl(k)%strike = s0*exp((r - q)*sl(k)%maturity)*mny
            sl(k)%side = merge(qf_call, qf_put, mny >= 1)
            call ck_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, base, p, paths, &
                reference_intensity=lref)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = ck_vix_future(base, ft(k))
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call ck_vix_option_strip(vl(k)%side, base, vl(k)%strike, ft(k), r, o)
            vl(k)%price = o%price
        end do
        call ck_spx_vix_residuals(base, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok, paths, lref)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) error stop 'CK residuals at the truth'
        lower = ck_parameters(0.001_dp, 0.001_dp, 2.0_dp, 0.05_dp, 0.1_dp, 0.1_dp, 0.01_dp, -0.99_dp, 0.1_dp, &
            -0.05_dp, 0.005_dp)
        upper = ck_parameters(1.0_dp, 1.0_dp, 2.0_dp, 10.0_dp, 50.0_dp, 50.0_dp, 0.9_dp, 0.99_dp, 200.0_dp, &
            -0.05_dp, 0.5_dp)
        fit = fit_ck_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp], 40, paths)
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'CK joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,11f8.4)', '  fitted', fit%model%xi0, fit%model%xi_inf, fit%model%xi_kappa, fit%model%sigma_z, &
            fit%model%k, fit%model%lambda_j, fit%model%eta_j, fit%model%rho, fit%model%lambda_s, fit%model%mu_s, &
            fit%model%delta_s
        if (fit%model%xi_kappa /= 2 .or. fit%model%mu_s /= -0.05_dp) error stop 'CK fit: held parameters moved'
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'CK joint fit'
    end subroutine joint_recovery
end program test_cont_kokholm

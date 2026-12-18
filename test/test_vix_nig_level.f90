! The level-dependent-skew NIG VIX model:
! - with r1 = 0 the grid future matches the closed form of the discrete
!   AR(1) with NIG shocks, E[e^{x_n}] = exp(m_n + sum_k K_e(b^k));
! - with r1 < 0 the grid future and calls match a Monte Carlo simulation of
!   the same Markov chain, and put-call parity holds;
! - skewness falls with the level when r1 < 0;
! - estimation on a simulated daily series recovers r1 (and rejects a
!   constant skew), and on a constant-skew series does not reject it.
program test_vix_nig_level
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok
    use qf_mc_random, only: counter_normal, counter_uniform
    use qf_vix_nig_level
    implicit none

    call constant_skew_future()
    call monte_carlo()
    call skew_slope()
    call recovery(-0.8_dp, 11_int64, .true.)
    call recovery(0.0_dp, 12_int64, .false.)
    print '(a)', 'test_vix_nig_level: all passed'
contains
    subroutine constant_skew_future()
        type(nig_level_vix) :: p
        real(dp) :: f, cl(1), pt(1), b, h, d, be, ga, loc, k, m
        integer :: st, j, ns

        p = nig_level_vix(6.0_dp, 4.0_dp, log(12.0_dp), 8.0_dp, 40.0_dp, 0.25_dp, 0.0_dp, 1.0_dp/252)
        call nig_level_strip(p, 14.0_dp, 63.0_dp/252, [18.0_dp], f, cl, pt, st)
        if (st /= qf_ok) error stop 'status'
        ns = 63
        b = exp(-p%kappa*p%dt)
        h = (1 - b*b)/(2*p%kappa)
        d = p%delta*h
        be = nig_level_beta(p, 20.0_dp)
        ga = sqrt(p%alpha**2 - be**2)
        loc = -d*be/ga
        k = 0
        do j = 0, ns - 1
            k = k + loc*b**j + d*(ga - sqrt(p%alpha**2 - (be + b**j)**2))
        end do
        m = p%mu + (log(14.0_dp - p%c) - p%mu)*b**ns
        print '(a,2f12.7)', 'r1 = 0: grid and closed-form future', f, p%c + exp(m + k)
        if (abs(f - (p%c + exp(m + k))) > 1.0e-4_dp*f) error stop 'constant-skew future'
        if (abs(cl(1) - pt(1) - (f - 18)) > 1.0e-10_dp) error stop 'parity'
    end subroutine constant_skew_future

    subroutine monte_carlo()
        integer, parameter :: npath = 200000, ns = 21
        type(nig_level_vix) :: p
        real(dp) :: f, cl(2), pt(2), b, h, d, be, ga, x, v, y, z, u, xi, mig, lig, s1(3), s2(3), pay(3), se, model(3)
        integer :: st, i, k, j
        integer(int64) :: idx

        p = nig_level_vix(6.0_dp, 4.0_dp, log(12.0_dp), 8.0_dp, 40.0_dp, 0.2_dp, -0.8_dp, 1.0_dp/252)
        call nig_level_strip(p, 13.0_dp, ns*p%dt, [16.0_dp, 22.0_dp], f, cl, pt, st)
        if (st /= qf_ok) error stop 'status'
        if (abs(cl(1) - pt(1) - (f - 16)) > 1.0e-10_dp) error stop 'parity'
        b = exp(-p%kappa*p%dt)
        h = (1 - b*b)/(2*p%kappa)
        d = p%delta*h
        s1 = 0
        s2 = 0
        do i = 1, npath
            x = log(13.0_dp - p%c)
            do k = 1, ns
                be = nig_level_beta(p, p%c + exp(x))
                ga = sqrt(p%alpha**2 - be**2)
                mig = d/ga
                lig = d*d
                idx = 3_int64*((i - 1)*ns + k - 1)
                z = counter_normal(idx, 41_int64, 3_int64)
                y = z*z
                xi = mig + mig*mig*y/(2*lig) - mig/(2*lig)*sqrt(4*mig*lig*y + (mig*y)**2)
                u = counter_uniform(idx + 1, 41_int64, 3_int64)
                v = merge(xi, mig*mig/xi, u <= mig/(mig + xi))
                z = counter_normal(idx + 2, 41_int64, 3_int64)
                x = p%mu + b*(x - p%mu) - d*be/ga + be*v + sqrt(v)*z
            end do
            pay = [p%c + exp(x), max(p%c + exp(x) - 16, 0.0_dp), max(p%c + exp(x) - 22, 0.0_dp)]
            s1 = s1 + pay
            s2 = s2 + pay**2
        end do
        model = [f, cl(1), cl(2)]
        do j = 1, 3
            se = sqrt((s2(j)/npath - (s1(j)/npath)**2)/npath)
            print '(a,i0,3f11.5)', 'r1 = -0.8, item (future, call 16, call 22): grid, MC, se: ', j, model(j), &
                s1(j)/npath, se
            if (abs(model(j) - s1(j)/npath) > 4*se + 1.0e-3_dp*abs(model(j))) error stop 'Monte Carlo'
        end do
    end subroutine monte_carlo

    subroutine skew_slope()
        type(nig_level_vix) :: p
        real(dp) :: s(4)

        p = nig_level_vix(6.0_dp, 4.0_dp, log(12.0_dp), 8.0_dp, 40.0_dp, 0.2_dp, -0.8_dp, 1.0_dp/252)
        s = nig_level_skewness(p, [12.0_dp, 20.0_dp, 30.0_dp, 50.0_dp])
        print '(a,4f8.3)', 'skewness at VIX 12, 20, 30, 50:', s
        if (.not. all(s(2:) < s(:3))) error stop 'skew should fall with the level'
    end subroutine skew_slope

    subroutine recovery(r1, seed, varies)
        real(dp), intent(in) :: r1
        integer(int64), intent(in) :: seed
        logical, intent(in) :: varies
        integer, parameter :: n = 30000
        type(nig_level_vix) :: p
        type(nig_level_fit_result) :: f
        real(dp) :: b, h, d, be, ga, x, v, y, z, u, xi, mig, lig, vix(n), lr
        integer :: i
        integer(int64) :: idx

        p = nig_level_vix(6.0_dp, 4.0_dp, log(12.0_dp), 8.0_dp, 40.0_dp, 0.2_dp, r1, 1.0_dp/252)
        b = exp(-p%kappa*p%dt)
        h = (1 - b*b)/(2*p%kappa)
        d = p%delta*h
        x = p%mu
        do i = 1, n
            vix(i) = p%c + exp(x)
            be = nig_level_beta(p, vix(i))
            ga = sqrt(p%alpha**2 - be**2)
            mig = d/ga
            lig = d*d
            idx = 3_int64*i
            z = counter_normal(idx, 43_int64, seed)
            y = z*z
            xi = mig + mig*mig*y/(2*lig) - mig/(2*lig)*sqrt(4*mig*lig*y + (mig*y)**2)
            u = counter_uniform(idx + 1, 43_int64, seed)
            v = merge(xi, mig*mig/xi, u <= mig/(mig + xi))
            z = counter_normal(idx + 2, 43_int64, seed)
            x = p%mu + b*(x - p%mu) - d*be/ga + be*v + sqrt(v)*z
        end do
        f = nig_level_fit(vix, p%dt, p%c)
        lr = 2*(f%loglik - f%loglik_constant)
        print '(a,f5.2,a,4f9.3,a,f8.1)', 'recovery r1 = ', r1, ': alpha, delta, r0, r1', f%model%alpha, &
            f%model%delta, f%model%r0, f%model%r1, '; LR against constant skew', lr
        if (f%status /= qf_ok) error stop 'fit status'
        if (abs(f%model%alpha/p%alpha - 1) > 0.2_dp) error stop 'alpha'
        if (abs(f%model%delta/p%delta - 1) > 0.2_dp) error stop 'delta'
        if (abs(f%model%r1 - r1) > 0.25_dp) error stop 'r1'
        if (varies .and. lr < 3.84_dp) error stop 'constant skew not rejected'
        if (.not. varies .and. lr > 6.63_dp) error stop 'constant skew rejected at 1%'
    end subroutine recovery
end program test_vix_nig_level

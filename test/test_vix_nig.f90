! The NIG-driven displaced OU VIX model:
! - alpha -> infinity (beta = 0) reproduces the Gaussian displaced model;
! - the cumulant's second derivative at 0 is the OU variance;
! - the future and calls match an independent Monte Carlo simulation of x
!   with NIG increments (inverse Gaussian mixture);
! - the future is NaN when alpha - beta <= 1 (E[VIX] infinite);
! - the NIG density integrates to 1;
! - estimation on a simulated weekly series recovers c inside its interval,
!   and kappa, sigma, alpha, beta near the truth, beating the Gaussian fit.
program test_vix_nig
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_ok
    use qf_mc_random, only: counter_normal, counter_uniform
    use qf_vix_displaced, only: displaced_vix, displaced_future, displaced_call, displaced_put
    use qf_vix_nig
    implicit none

    call gaussian_limit()
    call cumulant_variance()
    call density_mass()
    call monte_carlo()
    call moment_guard()
    call recovery()
    print '(a)', 'test_vix_nig: all passed'
contains
    subroutine gaussian_limit()
        type(nig_vix) :: p
        type(displaced_vix) :: g
        real(dp) :: ks(5) = [4.0_dp, 10.0_dp, 15.0_dp, 20.0_dp, 30.0_dp], e
        integer :: j

        p = nig_vix(6.0_dp, 3.0_dp, log(14.0_dp), 1.3_dp, 3.0e3_dp, 0.0_dp)
        g = displaced_vix(6.0_dp, 3.0_dp, log(14.0_dp), 1.3_dp)
        e = abs(nig_future(p, 13.0_dp, 0.25_dp) - displaced_future(g, 13.0_dp, 0.25_dp))
        do j = 1, 5
            e = max(e, abs(nig_call(p, 13.0_dp, 0.25_dp, ks(j)) - displaced_call(g, 13.0_dp, 0.25_dp, ks(j))))
            e = max(e, abs(nig_put(p, 13.0_dp, 0.25_dp, ks(j)) - displaced_put(g, 13.0_dp, 0.25_dp, ks(j))))
        end do
        print '(a,es10.2)', 'Gaussian limit (alpha = 3000): largest difference, VIX points', e
        if (e > 1.0e-5_dp) error stop 'Gaussian limit'
    end subroutine gaussian_limit

    subroutine cumulant_variance()
        type(nig_vix) :: p
        real(dp) :: h, d2, v

        p = nig_vix(6.0_dp, 3.0_dp, log(14.0_dp), 1.2_dp, 5.0_dp, 2.0_dp)
        h = 1.0e-3_dp
        d2 = real(nig_cumulant(p, 0.5_dp, cmplx(h, 0.0_dp, dp)) - 2*nig_cumulant(p, 0.5_dp, (0.0_dp, 0.0_dp)) + &
            nig_cumulant(p, 0.5_dp, cmplx(-h, 0.0_dp, dp)))/h**2
        v = 1.2_dp**2*(1 - exp(-3.0_dp))/6
        print '(a,2es16.8)', 'K''''(0) and the OU variance', d2, v
        if (abs(d2/v - 1) > 1.0e-5_dp) error stop 'cumulant variance'
    end subroutine cumulant_variance

    subroutine density_mass()
        real(dp) :: s, x, h
        integer :: i

        s = 0
        h = 1.0e-3_dp
        do i = -40000, 40000
            x = i*h
            s = s + h*exp(nig_log_density(x, 3.0_dp, 1.0_dp, 0.4_dp, 0.1_dp))
        end do
        print '(a,f14.10)', 'NIG density mass', s
        if (abs(s - 1) > 1.0e-6_dp) error stop 'density mass'
    end subroutine density_mass

    subroutine monte_carlo()
        integer, parameter :: npath = 100000, nstep = 250
        real(dp), parameter :: tau = 0.25_dp, vix0 = 13
        type(nig_vix) :: p
        real(dp) :: gam, delta, m, dt, x, e, mig, lig, v, y, z, u, xi, s1(3), s2(3), pay(3), ks(3), model(3), se
        integer :: i, k, j

        p = nig_vix(6.0_dp, 3.0_dp, log(14.0_dp), 1.2_dp, 5.0_dp, 2.0_dp)
        gam = sqrt(p%alpha**2 - p%beta**2)
        delta = p%sigma**2*gam**3/p%alpha**2
        m = -delta*p%beta/gam
        dt = tau/nstep
        e = exp(-p%kappa*dt)
        mig = delta*dt/gam                 ! inverse Gaussian mean and shape of the mixing variable
        lig = (delta*dt)**2
        ks = [12.0_dp, 16.0_dp, 22.0_dp]
        s1 = 0
        s2 = 0
        do i = 1, npath
            x = log(vix0 - p%c)
            do k = 1, nstep
                ! Michael-Schucany-Haas inverse Gaussian draw
                z = counter_normal(int(3*(i - 1)*nstep + 3*(k - 1), int64), 21_int64, 7_int64)
                y = z*z
                xi = mig + mig*mig*y/(2*lig) - mig/(2*lig)*sqrt(4*mig*lig*y + (mig*y)**2)
                u = counter_uniform(int(3*(i - 1)*nstep + 3*(k - 1) + 1, int64), 21_int64, 7_int64)
                v = merge(xi, mig*mig/xi, u <= mig/(mig + xi))
                z = counter_normal(int(3*(i - 1)*nstep + 3*(k - 1) + 2, int64), 21_int64, 7_int64)
                ! exact OU mean over the step, increment weighted at mid-step
                x = p%mu + (x - p%mu)*e + exp(-0.5_dp*p%kappa*dt)*(m*dt + p%beta*v + sqrt(v)*z)
            end do
            pay = [p%c + exp(x), max(p%c + exp(x) - ks(2), 0.0_dp), max(p%c + exp(x) - ks(3), 0.0_dp)]
            pay(1) = p%c + exp(x)
            s1 = s1 + pay
            s2 = s2 + pay**2
        end do
        model = [nig_future(p, vix0, tau), nig_call(p, vix0, tau, ks(2)), nig_call(p, vix0, tau, ks(3))]
        do j = 1, 3
            se = sqrt((s2(j)/npath - (s1(j)/npath)**2)/npath)
            print '(a,i0,3f11.5)', 'item (future, call 16, call 22) model, MC, se: ', j, model(j), s1(j)/npath, se
            if (abs(model(j) - s1(j)/npath) > 4*se + 2.0e-3_dp*abs(model(j))) error stop 'Monte Carlo'
        end do
    end subroutine monte_carlo

    subroutine moment_guard()
        type(nig_vix) :: p

        p = nig_vix(6.0_dp, 3.0_dp, log(14.0_dp), 1.2_dp, 2.0_dp, 1.2_dp)
        if (.not. ieee_is_nan(nig_future(p, 13.0_dp, 0.25_dp))) error stop 'future should be NaN for alpha - beta <= 1'
    end subroutine moment_guard

    subroutine recovery()
        integer, parameter :: n = 20000
        real(dp), parameter :: dt = 1.0_dp/52
        type(nig_vix) :: p
        type(nig_fit_result) :: f
        real(dp) :: gam, delta, m, b, h, mig, lig, x, y, z, u, xi, v, vix(n)
        integer :: i

        p = nig_vix(6.0_dp, 3.0_dp, log(14.0_dp), 1.2_dp, 4.0_dp, 1.5_dp)
        gam = sqrt(p%alpha**2 - p%beta**2)
        delta = p%sigma**2*gam**3/p%alpha**2
        b = exp(-p%kappa*dt)
        h = (1 - b*b)/(2*p%kappa)
        ! innovations NIG(alpha, beta, delta h, -delta h beta/gam), as the estimator assumes
        m = -delta*h*p%beta/gam
        mig = delta*h/gam
        lig = (delta*h)**2
        x = p%mu
        do i = 1, n
            vix(i) = p%c + exp(x)
            z = counter_normal(int(3*i, int64), 33_int64, 5_int64)
            y = z*z
            xi = mig + mig*mig*y/(2*lig) - mig/(2*lig)*sqrt(4*mig*lig*y + (mig*y)**2)
            u = counter_uniform(int(3*i + 1, int64), 33_int64, 5_int64)
            v = merge(xi, mig*mig/xi, u <= mig/(mig + xi))
            z = counter_normal(int(3*i + 2, int64), 33_int64, 5_int64)
            x = p%mu + (x - p%mu)*b + m + p%beta*v + sqrt(v)*z
        end do
        f = nig_fit(vix, dt)
        print '(a,3f7.2,a,5f8.3,a,f8.1)', 'recovery: c and interval', f%c, f%c_lo, f%c_hi, &
            '; kappa, mu, sigma, alpha, beta', f%kappa, f%mu, f%sigma, f%alpha, f%beta, &
            '; loglik gain over Gaussian', f%loglik - f%loglik_gauss
        if (f%status /= qf_ok) error stop 'fit status'
        if (p%c < f%c_lo - 1.0e-9_dp .or. p%c > f%c_hi + 1.0e-9_dp) error stop 'c outside its interval'
        if (abs(f%kappa/p%kappa - 1) > 0.3_dp) error stop 'kappa'
        if (abs(f%sigma/p%sigma - 1) > 0.05_dp) error stop 'sigma'
        if (abs(f%alpha/p%alpha - 1) > 0.25_dp) error stop 'alpha'
        if (abs(f%beta - p%beta) > 0.6_dp) error stop 'beta'
        if (.not. (f%loglik > f%loglik_gauss)) error stop 'NIG should beat the Gaussian'
    end subroutine recovery
end program test_vix_nig

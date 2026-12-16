program test_pdv_history
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok
    use qf_mc_random, only: counter_normal
    use qf_pdv, only: pdv_parameters, pdv_with_history
    use qf_pdv_history, only: pdv_history_fit_result, pdv_filter, pdv_returns_nll, pdv_vix_series, &
        pdv_fit_returns, pdv_fit_vix, pdv_tenor_steps, pdv_vix_direct, pdv_vix_model
    use qf_garch_fit, only: gjr_garch_fit_result, gjr_garch_fit, gjr_garch_nll, nagarch_fit_result, nagarch_fit, &
        nagarch_nll
    implicit none
    real(dp), parameter :: dt = 1.0_dp/252
    type(pdv_parameters), parameter :: truth = pdv_parameters(0.04_dp, -0.06_dp, 0.7_dp, 40.0_dp, 6.0_dp, 0.3_dp, &
        25.0_dp, 2.5_dp, 0.5_dp, 0.0_dp, 0.0_dp, 0.02_dp, 0.02_dp)
    type(pdv_parameters), parameter :: off = pdv_parameters(0.044_dp, -0.054_dp, 0.65_dp, 44.0_dp, 5.4_dp, &
        0.33_dp, 22.0_dp, 2.75_dp, 0.45_dp, 0.0_dp, 0.0_dp, 0.02_dp, 0.02_dp)
    integer, parameter :: warmup = 250
    real(dp), allocatable :: returns(:)
    real(dp) :: worst = 0

    returns = simulate(truth, 6000)
    call filter_matches_history()
    call returns_fit()
    call vix_direct_fit()
    call vix_model_fit()
    call gjr_fit()
    call nagarch_fit_check()
    print '(a,es9.2)', 'test_pdv_history: all passed, worst relative error ', worst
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

    ! The daily recursion, coded independently, own random numbers.
    function simulate(m, n) result(r)
        type(pdv_parameters), intent(in) :: m
        integer, intent(in) :: n
        real(dp) :: r(n), s(4), d(4), v
        integer :: t

        d = exp(-[m%lambda10, m%lambda11, m%lambda20, m%lambda21]*dt)
        s = [m%r10, m%r11, m%r20, m%r21]
        do t = 1, n
            v = m%beta0 + m%beta1*((1 - m%theta1)*s(1) + m%theta1*s(2)) + &
                m%beta2*sqrt((1 - m%theta2)*s(3) + m%theta2*s(4))
            v = min(m%sigma_max, max(m%sigma_min, v))
            r(t) = v*sqrt(dt)*counter_normal(int(t, int64), 41_int64, 2024_int64)
            s(1:2) = d(1:2)*s(1:2) + (1 - d(1:2))/dt*r(t)
            s(3:4) = d(3:4)*s(3:4) + (1 - d(3:4))*r(t)**2/dt
        end do
    end function simulate

    subroutine filter_matches_history()
        real(dp) :: sigma(size(returns)), state(4, size(returns) + 1)
        type(pdv_parameters) :: h

        call pdv_filter(truth, returns, dt, sigma, state)
        h = pdv_with_history(truth, returns, dt)
        call check(state(1, size(returns) + 1), h%r10, 1.0e-12_dp, 'filter R1,0')
        call check(state(4, size(returns) + 1), h%r21, 1.0e-12_dp, 'filter R2,1')
        print '(a,2f9.4)', 'PDV simulated: annualized vol of returns, mean sigma', &
            sqrt(sum(returns**2)/size(returns)/dt), sum(sigma)/size(sigma)
    end subroutine filter_matches_history

    ! Quasi-likelihood from 10% off: the fit must reach at least the
    ! likelihood of the truth, and land near it (6000 days: sampling error).
    subroutine returns_fit()
        type(pdv_history_fit_result) :: fit
        real(dp) :: nll_true, sf(size(returns)), sg(size(returns)), st(4, size(returns) + 1), e

        fit = pdv_fit_returns(returns, dt, off, warmup)
        nll_true = pdv_returns_nll(truth, returns, dt, warmup + 1)
        print '(a,i0,a,i0,a,i0,a,2f12.7)', 'PDV returns fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations; NLL fit, truth', fit%objective, nll_true
        call print_model('  fitted', fit%model)
        call print_model('  truth ', truth)
        if (.not. (fit%objective <= nll_true + 1.0e-10_dp)) error stop 'PDV returns fit above the truth'
        ! The return kernel is weakly identified by 6000 days (beta1 trades off
        ! against a slower lambda1,1), but the volatility path is pinned down.
        call pdv_filter(with_start(fit%model), returns, dt, sf, st)
        call pdv_filter(truth, returns, dt, sg, st)
        e = sqrt(sum((sf(warmup+1:) - sg(warmup+1:))**2)/(size(returns) - warmup))/(sum(sg)/size(sg))
        print '(a,f8.4)', '  RMS of fitted - true sigma, relative to mean sigma:', e
        if (.not. (e < 0.05_dp)) error stop 'PDV returns fit: sigma path far from the truth'
    end subroutine returns_fit

    ! VIX = 100 sigma_{t+1} at the truth: the direct fit recovers it.
    subroutine vix_direct_fit()
        type(pdv_history_fit_result) :: fit
        real(dp) :: vix(size(returns), 1)

        call pdv_vix_series(truth, returns, dt, [21], pdv_vix_direct, vix)
        fit = pdv_fit_vix(returns, dt, [30.0_dp], vix, [1.0_dp], off, warmup, pdv_vix_direct)
        print '(a,i0,a,i0,a,es9.2)', 'PDV direct VIX fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, rmse ', fit%rmse(1)
        call print_model('  fitted', fit%model)
        call compare(fit%model, 1.0e-4_dp, 'direct')
    end subroutine vix_direct_fit

    ! Three tenors from the model's own Monte Carlo at the truth; the 93-day
    ! series starts late. 3000 days to keep the test short.
    subroutine vix_model_fit()
        integer, parameter :: n = 3000, np = 4
        type(pdv_history_fit_result) :: fit
        real(dp) :: days(3), vix(n, 3)

        days = [9.0_dp, 30.0_dp, 93.0_dp]
        call pdv_vix_series(truth, returns(:n), dt, pdv_tenor_steps(days), pdv_vix_model, vix, pairs=np)
        vix(:1000, 3) = ieee_value(0.0_dp, ieee_quiet_nan)
        print '(a,3f9.3)', 'PDV model VIX at the last day, 9/30/93 days:', vix(n, :)
        fit = pdv_fit_vix(returns(:n), dt, days, vix, [1.0_dp, 1.0_dp, 1.0_dp], off, warmup, pdv_vix_model, &
            pairs=np)
        print '(a,i0,a,i0,a,i0,a,3es9.2,a,3i5)', 'PDV model VIX fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rmse', fit%rmse, ', counts', fit%count
        call print_model('  fitted', fit%model)
        call compare(fit%model, 1.0e-3_dp, 'model')
        if (fit%count(3) /= n - 1000) error stop 'PDV late series count'
    end subroutine vix_model_fit

    ! GJR-GARCH on its own simulated returns: the fit reaches the truth's
    ! likelihood and lands near it.
    subroutine gjr_fit()
        real(dp), parameter :: omega = 2.0e-6_dp, alpha = 0.03_dp, gamma = 0.12_dp, beta = 0.88_dp
        real(dp) :: y(6000), h
        type(gjr_garch_fit_result) :: fit
        integer :: t

        h = omega/(1 - alpha - 0.5_dp*gamma - beta)
        do t = 1, size(y)
            y(t) = sqrt(h)*counter_normal(int(t, int64), 43_int64, 2024_int64)
            h = omega + (alpha + merge(gamma, 0.0_dp, y(t) < 0))*y(t)**2 + beta*h
        end do
        fit = gjr_garch_fit(y)
        print '(a,i0,a,4f10.6,a,f12.7)', 'GJR fit: status ', fit%status, ', omega*1e4 alpha gamma beta', &
            fit%omega*1.0e4_dp, fit%alpha, fit%gamma, fit%beta, ', NLL truth', gjr_garch_nll(y, omega, alpha, gamma, beta)
        if (fit%status /= qf_ok) error stop 'GJR status'
        if (.not. (-fit%loglik/size(y) <= gjr_garch_nll(y, omega, alpha, gamma, beta) + 1.0e-10_dp)) &
            error stop 'GJR fit above the truth'
        call check(-fit%loglik/size(y), gjr_garch_nll(y, fit%omega, fit%alpha, fit%gamma, fit%beta), 1.0e-12_dp, &
            'GJR loglik')
        if (abs(fit%beta - beta) > 0.03_dp .or. abs(fit%gamma - gamma) > 0.05_dp) error stop 'GJR far from the truth'
    end subroutine gjr_fit

    ! A fitted model carries the state after the last return; restart it.
    pure type(pdv_parameters) function with_start(m)
        type(pdv_parameters), intent(in) :: m

        with_start = m
        with_start%r10 = truth%r10
        with_start%r11 = truth%r11
        with_start%r20 = truth%r20
        with_start%r21 = truth%r21
    end function with_start

    ! NAGARCH on its own simulated returns, the same checks, plus the analytic
    ! gradient against a central difference of nagarch_nll at the fit (the
    ! fit's gradient must vanish).
    subroutine nagarch_fit_check()
        real(dp), parameter :: omega = 3.0e-6_dp, alpha = 0.06_dp, beta = 0.85_dp, theta = 0.8_dp
        real(dp) :: y(6000), h, e, x(4), fp, fm, grad
        type(nagarch_fit_result) :: fit
        integer :: t, k

        h = omega/(1 - alpha*(1 + theta**2) - beta)
        do t = 1, size(y)
            y(t) = sqrt(h)*counter_normal(int(t, int64), 47_int64, 2024_int64)
            h = omega + alpha*(y(t) - theta*sqrt(h))**2 + beta*h
        end do
        fit = nagarch_fit(y)
        print '(a,i0,a,4f10.6,a,2f12.7)', 'NAGARCH fit: status ', fit%status, ', omega*1e4 alpha beta theta', &
            fit%omega*1.0e4_dp, fit%alpha, fit%beta, fit%theta, ', NLL fit, truth', -fit%loglik/size(y), &
            nagarch_nll(y, omega, alpha, beta, theta)
        if (fit%status /= qf_ok) error stop 'NAGARCH status'
        if (.not. (-fit%loglik/size(y) <= nagarch_nll(y, omega, alpha, beta, theta) + 1.0e-10_dp)) &
            error stop 'NAGARCH fit above the truth'
        call check(-fit%loglik/size(y), nagarch_nll(y, fit%omega, fit%alpha, fit%beta, fit%theta), 1.0e-12_dp, &
            'NAGARCH loglik')
        if (abs(fit%beta - beta) > 0.04_dp .or. abs(fit%theta - theta) > 0.3_dp) error stop 'NAGARCH far from the truth'
        ! Stationary point: relative central-difference gradient in each parameter.
        x = [fit%omega, fit%alpha, fit%beta, fit%theta]
        do k = 1, 4
            e = 1.0e-5_dp*abs(x(k))
            x(k) = x(k) + e
            fp = nagarch_nll(y, x(1), x(2), x(3), x(4))
            x(k) = x(k) - 2*e
            fm = nagarch_nll(y, x(1), x(2), x(3), x(4))
            x(k) = x(k) + e
            grad = (fp - fm)/(2*e)*abs(x(k))          ! d NLL / d log|x|
            if (abs(grad) > 1.0e-5_dp) then         ! BFGS stops at |gradient| 1e-7 in its own coordinates
                print *, 'NAGARCH gradient', k, grad
                error stop 'NAGARCH fit not at a stationary point'
            end if
        end do
    end subroutine nagarch_fit_check

    subroutine compare(m, tol, label)
        type(pdv_parameters), intent(in) :: m
        real(dp), intent(in) :: tol
        character(*), intent(in) :: label

        call check(m%beta0, truth%beta0, tol, label//' beta0')
        call check(m%beta1, truth%beta1, tol, label//' beta1')
        call check(m%beta2, truth%beta2, tol, label//' beta2')
        call check(m%lambda10, truth%lambda10, tol, label//' lambda10')
        call check(m%lambda11, truth%lambda11, tol, label//' lambda11')
        call check(m%theta1, truth%theta1, tol, label//' theta1')
        call check(m%lambda20, truth%lambda20, tol, label//' lambda20')
        call check(m%lambda21, truth%lambda21, tol, label//' lambda21')
        call check(m%theta2, truth%theta2, tol, label//' theta2')
    end subroutine compare

    subroutine print_model(label, m)
        character(*), intent(in) :: label
        type(pdv_parameters), intent(in) :: m

        print '(a,9f9.4)', label, m%beta0, m%beta1, m%beta2, m%lambda10, m%lambda11, m%theta1, m%lambda20, &
            m%lambda21, m%theta2
    end subroutine print_model
end program test_pdv_history

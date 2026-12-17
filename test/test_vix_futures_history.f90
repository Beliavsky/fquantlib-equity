program test_vix_futures_history
    use qf_equity, only: dp, qf_ok
    use qf_heston, only: heston_parameters
    use qf_vix, only: vix_term_30d
    use qf_vix_futures, only: heston_vix_future, heston_vix_future_result
    use qf_vix_futures_history
    implicit none

    call bucket_checks()
    call maturity_recovery()
    call heston_recovery()
    print '(a)', 'test_vix_futures_history: all passed'
contains
    ! Buckets: exact variances for constant returns, range variance from a
    ! known H/L, days on bucket edges.
    subroutine bucket_checks()
        type(vx_bucket) :: b(2)
        real(dp) :: d(4), r(4), g(4)

        d = [1, 3, 5, 9]
        r = [0.01_dp, -0.01_dp, 0.02_dp, -0.02_dp]
        g = [log(1.02_dp)**2, -1.0_dp, log(1.04_dp)**2, log(1.04_dp)**2]
        call vx_maturity_buckets(d, r, g, [1.0_dp, 5.0_dp, 10.0_dp], b)
        if (b(1)%n /= 2 .or. b(2)%n /= 2) error stop 'bucket counts'
        if (abs(b(1)%variance - 252*1.0e-4_dp) > 1.0e-15_dp) error stop 'bucket variance'
        if (abs(b(2)%variance - 252*4.0e-4_dp) > 1.0e-15_dp) error stop 'bucket variance 2'
        if (b(1)%variance_se > 1.0e-15_dp) error stop 'constant r^2 has zero standard error'
        if (b(1)%n_range /= 1 .or. b(2)%n_range /= 2) error stop 'range counts'
        if (abs(b(1)%range_variance - 252*log(1.02_dp)**2/(4*log(2.0_dp))) > 1.0e-15_dp) error stop 'Parkinson'
        if (abs(b(1)%mean_days - 2) > 1.0e-15_dp) error stop 'mean days'
    end subroutine bucket_checks

    ! Exact two-factor variances on a maturity grid are recovered (k on the
    ! fit's grid); one-factor data gives B = 0 or a one-factor fit as good.
    subroutine maturity_recovery()
        type(vx_maturity_fit) :: f1, f2, truth
        real(dp) :: tau(14), var(14), w(14), kg(241)
        integer :: i

        kg = [(0.05_dp*(4000.0_dp)**((i - 1)/240.0_dp), i = 1, 241)]
        truth = vx_maturity_fit(2, qf_ok, kg(60), kg(150), 0.25_dp, 0.6_dp, 2*(-0.4_dp)*sqrt(0.25_dp*0.6_dp), &
            -0.4_dp, 0.0_dp)
        tau = [(0.004_dp*1.35_dp**i, i = 1, 14)]
        var = [(vx_maturity_variance(truth, tau(i)), i = 1, 14)]
        w = 1/var**2
        call vx_fit_maturity_vol(tau, var, w, 2, f2)
        print '(a,2f9.4,a,2f9.4,a,f8.4)', 'two factors: k ', f2%k1, f2%k2, ' (true ', truth%k1, truth%k2, '), rho', f2%rho
        if (f2%status /= qf_ok) error stop 'two-factor fit failed'
        if (abs(f2%k1/truth%k1 - 1) > 1.0e-12_dp .or. abs(f2%k2/truth%k2 - 1) > 1.0e-12_dp) error stop 'speeds'
        if (abs(f2%a - truth%a) > 1.0e-9_dp .or. abs(f2%b - truth%b) > 1.0e-9_dp) error stop 'loadings'
        if (abs(f2%rho - truth%rho) > 1.0e-8_dp) error stop 'correlation'
        call vx_fit_maturity_vol(tau, var, w, 1, f1)
        if (f1%status /= qf_ok .or. .not. f1%chi2 > f2%chi2) error stop 'one factor should fit worse'

        var = 0.5_dp*exp(-2*kg(100)*tau)
        w = 1/var**2
        call vx_fit_maturity_vol(tau, var, w, 1, f1)
        if (abs(f1%k1/kg(100) - 1) > 1.0e-12_dp .or. abs(f1%a - 0.5_dp) > 1.0e-10_dp) error stop 'one-factor speed'
        if (f1%chi2 > 1.0e-20_dp) error stop 'one-factor data fitted exactly'
    end subroutine maturity_recovery

    ! Heston futures and spot VIX generated with the fixed sigma: the daily fit
    ! returns the generating (v0, kappa, theta), from the default start and
    ! from a distant one.
    subroutine heston_recovery()
        type(heston_parameters) :: hm
        type(heston_vix_future_result) :: f
        type(vx_heston_fit) :: fit
        real(dp) :: tau(8), fut(8), spot, ka, aa
        integer :: i

        hm = heston_parameters(0.02_dp, 4.0_dp, 0.05_dp, 0.6_dp, 0.0_dp)
        tau = [(i*30.0_dp/365, i = 1, 8)]
        do i = 1, 8
            f = heston_vix_future(hm, tau(i))
            fut(i) = f%price
        end do
        ka = hm%kappa*vix_term_30d
        aa = (1 - exp(-ka))/ka
        spot = 100*sqrt(aa*hm%v0 + hm%theta*(1 - aa))
        call vx_fit_heston_curve(spot, tau, fut, 0.6_dp, fit)
        print '(a,3f10.6,a,es10.2,a,i0)', 'heston fit: v0, kappa, theta', fit%v0, fit%kappa, fit%theta, &
            ', rmse', fit%rmse, ', iterations ', fit%iterations
        if (fit%status /= qf_ok) error stop 'heston curve fit failed'
        if (fit%rmse > 1.0e-6_dp) error stop 'heston curve not fitted'
        if (abs(fit%v0/hm%v0 - 1) > 1.0e-4_dp .or. abs(fit%kappa/hm%kappa - 1) > 1.0e-3_dp .or. &
            abs(fit%theta/hm%theta - 1) > 1.0e-4_dp) error stop 'heston parameters not recovered'
        call vx_fit_heston_curve(spot, tau, fut, 0.6_dp, fit, start=[0.2_dp, 0.5_dp, 0.01_dp])
        if (fit%status /= qf_ok .or. fit%rmse > 1.0e-6_dp) error stop 'heston fit from a distant start'
        if (abs(fit%kappa/hm%kappa - 1) > 1.0e-3_dp) error stop 'kappa from a distant start'
    end subroutine heston_recovery
end program test_vix_futures_history

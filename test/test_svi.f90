program test_svi
    use qf_equity, only: dp,black_price,qf_call,qf_ok
    use qf_svi, only: svi_parameters,svi_fit_result,svi_point,fit_svi_prices,evaluate_svi,check_svi_shape, &
        svi_outside_grid,svi_insufficient
    implicit none
    type(svi_parameters) :: true_params,bad
    type(svi_fit_result) :: fit
    type(svi_point) :: points(3)
    real(dp), parameter :: k(*) = [-.32_dp,-.23_dp,-.16_dp,-.10_dp,-.06_dp,-.015_dp, &
        .031_dp,.073_dp,.121_dp,.181_dp,.24_dp,.31_dp]
    real(dp) :: w(size(k)),z(size(k)),quotes(size(k)),floor
    logical :: ok

    true_params = svi_parameters(.032_dp,.13_dp,-.43_dp,.02_dp,.15_dp)
    z = k-true_params%m
    w = true_params%theta+true_params%b*(hypot(z,true_params%sigma)+true_params%rho*z- &
        true_params%sigma*sqrt(1-true_params%rho**2))
    quotes = black_price(qf_call,1._dp,exp(k),1._dp,sqrt(w))
    fit = fit_svi_prices(k,quotes)
    if (fit%status /= qf_ok .or. .not. fit%converged) error stop 'SVI synthetic fit failed'
    if (fit%rms > 1.e-10_dp .or. fit%density_floor <= 0) error stop 'SVI synthetic residual/shape'
    points = evaluate_svi(fit,[k(1),k(5),k(size(k))+.01_dp])
    if (any(points(:2)%status /= qf_ok) .or. points(3)%status /= svi_outside_grid) error stop 'SVI elemental evaluator'
    if (abs(points(2)%variance-w(5)) > 1.e-10_dp) error stop 'SVI recovered variance'
    fit = fit_svi_prices(k(:4),quotes(:4))
    if (fit%status /= svi_insufficient) error stop 'SVI fit with too few knots'

    ! g(-.65) > .16 and g(.65) > .15; endpoint slopes pass and the
    ! interior g(.013) < -.26. Endpoint-only checks miss this violation.
    bad = svi_parameters(.0012535222164423963_dp,.21730273291924881_dp,-.7053507764151322_dp, &
        .07105861011642067_dp,.013178781033003387_dp)
    call check_svi_shape(bad,-.65_dp,.65_dp,floor,ok)
    if (ok) error stop 'SVI accepted an interior negative density'
    print '(a)','SVI: synthetic recovery, elemental evaluation, and interior butterfly rejection passed.'
end program test_svi

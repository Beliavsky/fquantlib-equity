program test_hybrid_hw_equity_shocks
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_exercise, only: make_exercise_schedule
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_market_shock,hybrid_hw_carry_scenario,hybrid_hw_scenario_result, &
        hybrid_hw_calendar_leg,hybrid_hw_calendar_scenarios,hybrid_hw_bermudan_scenarios,hybrid_hw_bermudan_dated_scenarios
    implicit none
    integer, parameter :: draws=120000,asof=740000
    real(dp), parameter :: t1=.5_dp,t2=1.5_dp,r=.05_dp,q=.018_dp,vol=.25_dp,kappa=1.8_dp,bump=.06_dp
    type(hybrid_hw_model) :: model
    type(hybrid_hw_calendar_leg) :: legs(4),one(1)
    type(hybrid_hw_carry_scenario) :: scenarios(6),tiny(3)
    type(hybrid_hw_scenario_result) :: values(6),small(3),dated(3)
    type(discount_curve) :: rates(3),yields(3)
    type(hybrid_hw_market_shock) :: equity(3)
    real(dp) :: t,s,v0,w,ref,ref0,covar,var1,var2,exact_pnl,exact_se
    integer :: i,j,st

    model=hybrid_hw_model(heston_parameters(vol**2,kappa,vol**2,0._dp,-.3_dp), &
        heston_hw_rate_parameters(.2_dp,0._dp),r,q,0._dp,t2)
    do i=1,4
        legs(i)%strike=100
        legs(i)%expiry=merge(t1,t2,i<=2)
        legs(i)%side=merge(qf_call,qf_put,mod(i,2)==1)
        legs(i)%quantity=merge(1._dp,-1._dp,i==1 .or. i==4)
        call make_exercise_schedule([real(dp)::],legs(i)%schedule,st)
        if (st/=qf_ok) error stop 'schedule'
    end do
    scenarios(2)%equity_shock=hybrid_hw_market_shock(100*bump,0._dp)
    scenarios(3)%equity_shock=hybrid_hw_market_shock(0._dp,5._dp)
    scenarios(4)%equity_shock=hybrid_hw_market_shock(-4._dp,5._dp)
    scenarios(5)%equity_shock%initial_vol_points=-26
    scenarios(6)%equity_shock%spot_pct=-100
    values=hybrid_hw_calendar_scenarios(legs,100._dp,model,scenarios,0,draws,64,437)
    if (any(values(:4)%status/=qf_ok) .or. any(values(5:)%status/=qf_invalid)) error stop 'scenario status isolation'
    if (values(1)%pnl/=0 .or. values(1)%paired_error/=0) error stop 'unchanged baseline'
    if (any(values(:4)%simulation_steps/=values(1)%simulation_steps)) error stop 'common grid'

    ! Each signed pair replicates stock minus strike. The spot-only difference is
    ! a scaled signed lognormal difference with covariance from the common path.
    var1=10000*exp(-2*q*t1)*(exp(vol**2*t1)-1)
    var2=10000*exp(-2*q*t2)*(exp(vol**2*t2)-1)
    covar=10000*exp(-q*(t1+t2))*(exp(vol**2*t1)-1)
    exact_pnl=100*bump*(exp(-q*t1)-exp(-q*t2))
    exact_se=bump*sqrt((var1+var2-2*covar)/draws)
    if (abs(values(2)%pnl-exact_pnl)>4*exact_se) error stop 'analytic spot shock P&L'
    if (abs(values(2)%paired_error/exact_se-1)>.025_dp) error stop 'analytic spot paired error'
    print '(a,4f13.7)', 'Spot-only P&L and paired SE (MC / exact): ',values(2)%pnl,exact_pnl,values(2)%paired_error,exact_se

    ! With vol-of-vol zero, variance mean-reverts deterministically. Compare
    ! paired leg changes to Black with the integrated continuous variance.
    ! This distinguishes bumping v0 only from also bumping the long-run theta.
    do j=2,4
        s=100*(1+scenarios(j)%equity_shock%spot_pct/100)
        v0=(vol+scenarios(j)%equity_shock%initial_vol_points/100)**2
        do i=1,4
            t=legs(i)%expiry
            w=vol**2*t+(v0-vol**2)*(1-exp(-kappa*t))/kappa
            ref=black_price(legs(i)%side,s*exp((r-q)*t),100._dp,exp(-r*t),sqrt(w))
            ref0=black_price(legs(i)%side,100*exp((r-q)*t),100._dp,exp(-r*t),vol*sqrt(t))
            if (abs(values(j)%leg_pnl(i)/legs(i)%quantity-(ref-ref0))>.075_dp) error stop 'initial-vol-only analytic price'
            if (j==3 .and. i==3) print '(a,2f13.7)', 'Vol-only long call changes (MC / exact): ', &
                -values(j)%leg_pnl(3),ref-ref0
        end do
    end do

    ! Time-zero exercise must use the shocked spot and the newly fitted
    ! policy. Zero initial volatility is valid; NaN shocks fail locally.
    one=legs(2:2)
    one(1)%quantity=1
    one(1)%expiry=t2
    one(1)%strike=105
    call make_exercise_schedule([0._dp],one(1)%schedule,st)
    tiny(2)%equity_shock=hybrid_hw_market_shock(-40._dp,-25._dp)
    tiny(3)%equity_shock%spot_pct=ieee_value(0._dp,ieee_quiet_nan)
    small=hybrid_hw_calendar_scenarios(one,100._dp,model,tiny,4000,10000,32,971)
    if (any(small(:2)%status/=qf_ok) .or. small(3)%status/=qf_invalid) error stop 'zero-vol and NaN validity'
    if (small(1)%legs(1)%early_fraction/=0 .or. small(2)%legs(1)%early_fraction/=1) error stop 'refit time-zero exercise'
    if (small(2)%price/=45) error stop 'shocked intrinsic at time zero'

    ! Both same-expiry APIs agree with the calendar path and preserve the
    ! invalid-scenario result. Exercise-day inputs are actual ordinals.
    do i=1,3
        equity(i)=tiny(i)%equity_shock
        call make_discount_curve(asof,[asof+365], [exp(-r)],rates(i),st)
        call make_discount_curve(asof,[asof+365], [exp(-q)],yields(i),st)
    end do
    model%forward_time=1
    small=hybrid_hw_bermudan_scenarios([qf_put],100._dp,[105._dp],[1._dp],model,one(1)%schedule,tiny,4000,10000,32,971)
    dated=hybrid_hw_bermudan_dated_scenarios([qf_put],100._dp,[105._dp],[1._dp],model,asof,asof+365, &
        rates,yields,[asof],4000,10000,32,971,equity_shocks=equity)
    if (any(dated%status/=small%status) .or. any(small(:2)%status/=qf_ok)) error stop 'dated equity status'
    if (maxval(abs(dated(:2)%pnl-small(:2)%pnl))>1.e-12_dp) error stop 'dated equity pass-through'
end program test_hybrid_hw_equity_shocks

program hybrid_hw_scenarios_demo
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_scenario_result,hybrid_hw_bermudan_dated_scenarios
    implicit none
    integer, parameter :: ns=4,asof=740000,expiry=asof+730
    integer, parameter :: pillars(3)=[asof,asof+365,expiry]
    integer, parameter :: side(2)=[qf_call,qf_put]
    real(dp), parameter :: strikes(2)=[100._dp,105._dp],position(2)=[1._dp,-2._dp]
    character(len=14), parameter :: labels(ns)=[character(len=14)::'base','rate +100 bp','yield +100 bp','larger cash']
    type(discount_curve) :: rates(ns),yields(ns)
    type(hybrid_hw_model) :: model
    type(hybrid_hw_scenario_result) :: out(ns)
    real(dp) :: r(3),q(3),cash(1,ns)
    integer :: i,status

    model=hybrid_hw_model(heston_parameters(.0625_dp,1.4_dp,.04_dp,.35_dp,-.4_dp), &
        heston_hw_rate_parameters(.25_dp,.045_dp),.05_dp,.02_dp,-.3_dp,2._dp)
    cash(1,:)=[2._dp,2._dp,2._dp,14._dp]
    do i=1,ns
        r=[0._dp,.04_dp,.095_dp]+merge(.01_dp,0._dp,i==2)*[0._dp,1._dp,2._dp]
        q=[0._dp,.02_dp,.045_dp]+merge(.01_dp,0._dp,i==3)*[0._dp,1._dp,2._dp]
        call make_discount_curve(asof,pillars,exp(-r),rates(i),status)
        if (status/=qf_ok) error stop 'rate curve failed'
        call make_discount_curve(asof,pillars,exp(-q),yields(i),status)
        if (status/=qf_ok) error stop 'yield curve failed'
    end do
    out=hybrid_hw_bermudan_dated_scenarios(side,100._dp,strikes,position,model,asof,expiry,rates,yields, &
        [asof+365,asof+550],16000,40000,48,521,[asof+365],cash,exercise_before_cash=.true.)
    if (any(out%status/=qf_ok)) error stop 'scenario evaluation failed'
    print '(a)', 'One long call and two short puts (unit contract multiplier)'
    print '(a)', 'Scenario              Value      P&L       Paired SE   Call P&L    Put P&L'
    do i=1,ns
        print '(a14,2x,5f12.5)', labels(i),out(i)%price,out(i)%pnl,out(i)%paired_error,out(i)%leg_pnl
    end do
end program hybrid_hw_scenarios_demo

program hybrid_hw_calendar_demo
    use qf_equity, only: dp,qf_ok,qf_call
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_dated_calendar_leg,hybrid_hw_scenario_result,hybrid_hw_dated_calendar_scenarios
    implicit none
    integer, parameter :: asof=740000,short=asof+365,long=asof+730,ns=4
    real(dp), parameter :: r(3)=[0._dp,.04_dp,.095_dp],q(3)=[0._dp,.02_dp,.045_dp],yr(3)=[0._dp,1._dp,2._dp]
    character(len=13), parameter :: label(ns)=[character(len=13)::'base','rate +100 bp','yield +100 bp','larger cash']
    type(hybrid_hw_dated_calendar_leg) :: legs(2)
    type(discount_curve) :: rates(ns),yields(ns)
    type(hybrid_hw_model) :: model
    type(hybrid_hw_scenario_result) :: out(ns)
    integer :: i,status

    model=hybrid_hw_model(heston_parameters(.0625_dp,1.4_dp,.04_dp,.35_dp,-.4_dp), &
        heston_hw_rate_parameters(.25_dp,.045_dp),0._dp,0._dp,-.3_dp,0._dp)
    legs%side=qf_call
    legs%strike=100
    legs%quantity=[-1._dp,1._dp]
    legs%expiry=[short,long]
    legs(1)%exercise_days=[asof+200]
    legs(1)%expiry_before_cash=.true.
    legs(2)%exercise_days=[short,asof+550]
    legs(2)%exercise_before_cash=.true.
    do i=1,ns
        call make_discount_curve(asof,[asof,short,long],exp(-(r+merge(.01_dp,0._dp,i==2)*yr)),rates(i),status)
        if (status/=qf_ok) error stop 'rate curve'
        call make_discount_curve(asof,[asof,short,long],exp(-(q+merge(.01_dp,0._dp,i==3)*yr)),yields(i),status)
        if (status/=qf_ok) error stop 'yield curve'
    end do
    out=hybrid_hw_dated_calendar_scenarios(legs,100._dp,model,asof,rates,yields,16000,40000,48,971, &
        [short],reshape([2._dp,2._dp,2._dp,14._dp],[1,ns]))
    if (any(out%status/=qf_ok)) error stop 'calendar pricing'
    print '(a)', 'Short 1-year call (expiry before drop), long 2-year call'
    print '(a)', 'Scenario           Value       P&L     Paired SE   Short P&L    Long P&L'
    do i=1,ns
        print '(a13,2x,5f12.5)', label(i),out(i)%price,out(i)%pnl,out(i)%paired_error,out(i)%leg_pnl
    end do
end program hybrid_hw_calendar_demo

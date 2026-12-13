program test_hybrid_hw_calendar
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_exercise, only: make_exercise_schedule
    use qf_discount, only: forward_path,discount_curve,make_discount_curve,curve_valuation_mismatch
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_price
    use qf_hybrid_hw_path, only: hybrid_hw_model,hybrid_hw_bond_ratio
    use qf_hybrid_hw_bermudan, only: hybrid_hw_calendar_leg,hybrid_hw_dated_calendar_leg,hybrid_hw_carry_scenario, &
        hybrid_hw_scenario_result,hybrid_hw_calendar_scenarios,hybrid_hw_bermudan_scenarios,hybrid_hw_dated_calendar_scenarios
    implicit none
    type(hybrid_hw_model) :: model
    type(hybrid_hw_calendar_leg) :: legs(4),berm(2),same(2)
    type(hybrid_hw_dated_calendar_leg) :: dates(2)
    type(hybrid_hw_carry_scenario) :: shock(3)
    type(hybrid_hw_scenario_result) :: v(3),s(3)
    type(discount_curve) :: rc(3),qc(3)
    type(bsm_hw_result) :: ref
    real(dp), parameter :: t1=.5_dp,t2=1.5_dp,r=.05_dp,q=.01_dp,sigma=.25_dp,bump=.04_dp
    real(dp) :: var1,var2,cov,a1,a2,se,mu,err,delta(2),slope,const,x,a,b,logref
    integer, parameter :: draws=180000,asof=740000
    real(dp) :: ksame(2),qsame(2)
    integer :: status,i,ssame(2)
    model=hybrid_hw_model(heston_parameters(sigma**2,1._dp,sigma**2,0._dp,0._dp), &
        heston_hw_rate_parameters(.25_dp,0._dp),r,q,0._dp,7._dp)
    do i=1,4
        legs(i)%strike=100
        legs(i)%expiry=merge(t1,t2,i<=2)
        legs(i)%side=merge(qf_call,qf_put,mod(i,2)==1)
        legs(i)%quantity=merge(1._dp,-1._dp,i==1 .or. i==4)
        call make_exercise_schedule([real(dp)::],legs(i)%schedule,status)
    end do
    shock(2)%rate_path=forward_path([t2],[r+bump])
    shock(2)%yield_path=forward_path([t2],[q+bump])
    v=hybrid_hw_calendar_scenarios(legs,100._dp,model,shock,0,draws,3,121)
    if (any(v%status/=qf_ok)) error stop 'calendar status'
    if (v(3)%pnl/=0 .or. v(3)%paired_error/=0) error stop 'identical calendar scenario'
    ! Call minus put is linear in stock. Shared stock log returns have covariance
    ! sigma^2 min(t1,t2). The rate/yield shift cancels in spot paths; it changes
    ! the discount at each expiry separately.
    a1=1-exp(-bump*t1)
    a2=1-exp(-bump*t2)
    var1=10000*exp(-2*q*t1)*(exp(sigma**2*t1)-1)
    var2=10000*exp(-2*q*t2)*(exp(sigma**2*t2)-1)
    cov=10000*exp(-q*(t1+t2))*(exp(sigma**2*t1)-1)
    se=sqrt((a1*a1*var1+a2*a2*var2-2*a1*a2*cov)/draws)
    mu=-a1*100*(exp(-q*t1)-exp(-r*t1))+a2*100*(exp(-q*t2)-exp(-r*t2))
    err=abs(v(2)%pnl-mu)
    print '(a,4f13.7)', 'Calendar P&L and paired SE (MC / exact): ',v(2)%pnl,mu,v(2)%paired_error,se
    if (err>4*se .or. abs(v(2)%paired_error/se-1)>.025_dp) error stop 'calendar paired covariance'
    if (abs(sum(v(2)%leg_pnl)-v(2)%pnl)>3.e-11_dp) error stop 'signed aggregation'

    ! Validate the stochastic discount factors at earlier horizons against
    ! independent analytic vanilla prices. Also verify the short bond ratio
    ! against the closed integral of B(u)^2, not the simulation weight formula.
    model%rates%rate_vol=.085_dp
    model%stock_rate_correlation=-.4_dp
    model%forward_time=t2
    a=model%rates%mean_reversion
    x=.02_dp
    b=(1-exp(-a*.37_dp))/a
    call hybrid_hw_bond_ratio(.37_dp,.5_dp,model,slope,const)
    logref=.5_dp*model%rates%rate_vol**2*(g(t2,a)-g(t2-.37_dp,a)-g(.5_dp,a)+g(.5_dp-.37_dp,a)) + &
        ((exp(-a*(.5_dp-.37_dp))-exp(-a*(t2-.37_dp)))/a)*x
    if (abs(logref-(const+slope*(r+.5_dp*model%rates%rate_vol**2*b*b+x)))>2.e-14_dp) error stop 'short bond weight'
    v=hybrid_hw_calendar_scenarios(legs,100._dp,model,shock,0,draws,12,934)
    if (any(v%status/=qf_ok)) error stop 'stochastic calendar'
    do i=1,4
        ref=bsm_hw_price(legs(i)%side,100._dp,100._dp,legs(i)%expiry,r,q, &
            bsm_hw_parameters(sigma,a,model%rates%rate_vol,model%stock_rate_correlation))
        if (abs(v(1)%legs(i)%price-ref%price)>4*v(1)%legs(i)%standard_error) error stop 'stochastic analytic price'
        if (abs(v(2)%legs(i)%price-exp(-bump*legs(i)%expiry)*v(1)%legs(i)%price)>1.e-11_dp) &
            error stop 'stochastic per-expiry discount factor'
    end do

    ! Independent normal quadrature: short put decides at .25, before
    ! expiring just before the .5 cash event. The long call can exercise
    ! just before that same event. The short put cannot see the cash shock.
    model%risk_free=.05_dp
    model%dividend_yield=0
    model%rates%rate_vol=0
    model%stock_rate_correlation=0
    shock(2)=shock(3)
    berm(1)%strike=105
    berm(1)%side=qf_put
    berm(1)%quantity=-2
    berm(1)%expiry=.5_dp
    berm(1)%expiry_before_cash=.true.
    call make_exercise_schedule([.25_dp],berm(1)%schedule,status)
    berm(2)%strike=100
    berm(2)%side=qf_call
    berm(2)%quantity=1
    berm(2)%expiry=1.5_dp
    berm(2)%exercise_before_cash=.true.
    call make_exercise_schedule([.5_dp],berm(2)%schedule,status)
    v=hybrid_hw_calendar_scenarios(berm,100._dp,model,shock,60000,200000,3,791,[.5_dp], &
        reshape([2._dp,14._dp,0._dp],[1,3]))
    if (any(v%status/=qf_ok)) error stop 'Bermudan calendar'
    if (any([v(2)%leg_pnl(1),v(3)%leg_pnl(1)]/=0)) error stop 'pre-div short expiry saw cash'
    delta=[v(2)%pnl,v(3)%pnl]
    print '(a,2f13.7)', 'Cash stress vs quadrature (large drop and removal): ',delta
    if (maxval(abs(delta-[-4.742073063872_dp,1.176998812808_dp]))>.13_dp) error stop 'Bermudan quadrature P&L'
    if (abs(v(1)%legs(1)%price-8.600772521858_dp)>.13_dp) error stop 'short early exercise pricing'
    if (v(1)%legs(2)%early_fraction>.04_dp .or. v(2)%legs(2)%early_fraction<.24_dp) error stop 'exercise refit'
    berm(1)%expiry_before_cash=.false.
    s=hybrid_hw_calendar_scenarios(berm,100._dp,model,shock,60000,200000,3,791,[.5_dp], &
        reshape([2._dp,14._dp,0._dp],[1,3]))
    if (any(s%status/=qf_ok) .or. s(2)%leg_pnl(1)>-7) error stop 'post-div short expiry missed cash'
    if (any([s(1)%legs(2)%price,s(2)%legs(2)%price]/=[v(1)%legs(2)%price,v(2)%legs(2)%price])) &
        error stop 'short expiry convention leaked into long leg'

    ! If every leg has the same schedule and expiry, match the existing
    ! same-expiry API, including its joint error and exercise statistics.
    same=berm
    same%expiry=1.5_dp
    same%exercise_before_cash=.true.
    same(1)%schedule=berm(2)%schedule
    v=hybrid_hw_calendar_scenarios(same,100._dp,model,shock,1024,5000,12,969,[.5_dp], &
        reshape([2._dp,14._dp,0._dp],[1,3]))
    ssame=same%side
    ksame=same%strike
    qsame=same%quantity
    s=hybrid_hw_bermudan_scenarios(ssame,100._dp,ksame,qsame,model,same(2)%schedule,shock, &
        1024,5000,12,969,[.5_dp],reshape([2._dp,14._dp,0._dp],[1,3]),exercise_before_cash=.true.)
    if (any(v%status/=qf_ok) .or. any(s%status/=qf_ok)) error stop 'same expiry status'
    if (maxval(abs(v%pnl-s%pnl))+maxval(abs(v%paired_error-s%paired_error))>1.e-12_dp) error stop 'same expiry identity'

    ! Removing a cash drop that occurs after a call's expiry payoff
    ! must not change its policy, even if its last exercise is earlier.
    same(2)%expiry_before_cash=.true.
    v=hybrid_hw_calendar_scenarios(same(2:2),100._dp,model,shock,1024,5000,12,969,[1.5_dp], &
        reshape([14._dp,0._dp,14._dp],[1,3]))
    s=hybrid_hw_bermudan_scenarios([qf_call],100._dp,[100._dp],[1._dp],model,same(2)%schedule,shock, &
        1024,5000,12,969,[1.5_dp],reshape([14._dp,0._dp,14._dp],[1,3]),expiry_before_cash=.true.)
    if (any(s%status/=qf_ok) .or. any(v%status/=qf_ok)) error stop 'expiry before cash status'
    if (any(s%pnl/=0) .or. any(v%pnl/=0) .or. any(s%paired_error/=0) .or. any(v%paired_error/=0)) &
        error stop 'cash removed after expiry payoff changed policy'
 
    do i=1,2
        dates(i)%side=berm(i)%side
        dates(i)%strike=berm(i)%strike
        dates(i)%quantity=berm(i)%quantity
        dates(i)%expiry=asof+365*i
        call make_discount_curve(asof,[asof,asof+730],exp(-[0._dp,2*(r+(i-1)*bump)]),rc(i),status)
        call make_discount_curve(asof,[asof,asof+730],exp(-[0._dp,2*(q+(i-1)*bump)]),qc(i),status)
    end do
    rc(3)=rc(2)
    call make_discount_curve(asof+1,[asof+1,asof+730],[1._dp,1._dp],qc(3),status)
    v=hybrid_hw_dated_calendar_scenarios(dates,100._dp,model,asof,rc,qc,0,5000,12,969)
    if (any(v(:2)%status/=qf_ok) .or. v(3)%status/=curve_valuation_mismatch) error stop 'dated curves'
    do i=1,2
        if (abs(v(2)%legs(i)%price-exp(-bump*i)*v(1)%legs(i)%price)>1.e-11_dp) error stop 'dated maturity weights'
    end do
contains
    pure real(dp) function g(t,a)
        real(dp), intent(in) :: t,a
        g=(t-2*(1-exp(-a*t))/a+(1-exp(-2*a*t))/(2*a))/a**2
    end function g
end program test_hybrid_hw_calendar

program test_hybrid_hw_bsm_benchmark
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_discount, only: discount_curve,make_discount_curve,curve_beyond_last_pillar
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_bsm_hull_white, only: bsm_hw_result,bsm_hw_price,bsm_hw_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_dated_calendar_leg,hybrid_hw_market_shock,hybrid_hw_bsm_scenario, &
        hybrid_hw_dated_calendar_bsm,bsm_hw_early_exercise,bsm_hw_cash_dividend,bsm_hw_incomplete_portfolio
    implicit none
    integer, parameter :: asof=740000,t1=asof+365,t2=asof+730
    type(hybrid_hw_model) :: hybrid
    type(hybrid_hw_dated_calendar_leg) :: legs(3)
    type(hybrid_hw_market_shock) :: shocks(3)
    type(hybrid_hw_bsm_scenario) :: out(3)
    type(discount_curve) :: rates(3),yields(3)
    type(bsm_hw_result) :: ref
    integer :: st
    real(dp), parameter :: r=.05_dp,q=.01_dp,v=.25_dp,a=.3_dp,eta=.06_dp,rho=-.5_dp
    real(dp) :: pay
    hybrid=hybrid_hw_model(heston_parameters(v*v,1._dp,v*v,0._dp,-.2_dp), &
        heston_hw_rate_parameters(a,eta),0._dp,0._dp,rho,0._dp)
    call make_discount_curve(asof,[t2],[exp(-2*r)],rates(1),st)
    call make_discount_curve(asof,[t2],[exp(-2*q)],yields(1),st)
    rates(2:)=rates(1)
    yields(2:)=yields(1)
    legs%side=[qf_call,qf_put,qf_call]
    legs%strike=[100._dp,105._dp,102._dp]
    legs%quantity=[-2._dp,1._dp,0._dp]
    legs%expiry=[t1,t2,t2]
    legs(1)%expiry_before_cash=.true.
    legs(3)%exercise_days=[asof+200]
    shocks(2)%spot_pct=5
    shocks(3)%initial_vol_points=5
    out=hybrid_hw_dated_calendar_bsm(legs,100._dp,hybrid,asof,rates,yields,[t1], &
        reshape([7._dp,4._dp,0._dp],[1,3]),shocks)
    if (any([out(1)%legs(1)%status,out(2)%legs(1)%status,out(3)%legs(1)%status]/=qf_ok)) error stop 'pre drop eligibility'
    if (out(1)%legs(3)%status/=bsm_hw_early_exercise .or. out(1)%legs(2)%status/=bsm_hw_cash_dividend) &
        error stop 'ineligible analytics'
    if (out(3)%total%status/=qf_ok) error stop 'zero quantity should not block TOTAL'
    if (out(1)%total%status/=bsm_hw_incomplete_portfolio .or. .not. ieee_is_nan(out(3)%total%pnl)) &
        error stop 'missing baseline total'
    if (.not. out(1)%exact_model .or. .not. out(2)%exact_model .or. out(3)%exact_model) error stop 'model labels'
    ref=bsm_hw_price(qf_call,105._dp,100._dp,1._dp,r,q,bsm_hw_parameters(v,a,eta,rho))
    if (abs(out(2)%legs(1)%unit_price-ref%price)>1.e-12_dp) error stop 'dated spot shock'
    pay=out(2)%legs(1)%position_value-out(1)%legs(1)%position_value
    if (abs(out(2)%legs(1)%pnl-pay)>1.e-12_dp) error stop 'partial leg pnl'
    if (.not. ieee_is_nan(out(3)%legs(2)%pnl)) error stop 'missing leg base pnl'
    call make_discount_curve(asof,[t1],[exp(-r)],rates(2),st)
    legs(1)%expiry_before_cash=.false.
    out=hybrid_hw_dated_calendar_bsm(legs,100._dp,hybrid,asof,rates,yields,equity_shocks=shocks)
    if (out(2)%legs(1)%status/=qf_ok .or. out(2)%legs(2)%status/=curve_beyond_last_pillar) &
        error stop 'one bad maturity should not block covered leg'
    if (out(1)%total%status/=qf_ok .or. out(3)%total%status/=qf_ok) error stop 'other scenarios should price'
    hybrid%equity%kappa=0
    out=hybrid_hw_dated_calendar_bsm(legs,100._dp,hybrid,asof,rates,yields,equity_shocks=shocks)
    if (.not. out(3)%exact_model) error stop 'zero mean reversion freezes bumped variance'
end program test_hybrid_hw_bsm_benchmark

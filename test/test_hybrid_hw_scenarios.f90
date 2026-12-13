program test_hybrid_hw_scenarios
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_discount, only: forward_path,discount_curve,make_discount_curve,curve_valuation_mismatch
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_carry_scenario,hybrid_hw_scenario_result, &
        hybrid_hw_bermudan_scenarios,hybrid_hw_bermudan_dated_scenarios,hybrid_hw_bermudan_strip,hybrid_hw_bermudan_result
    implicit none
    integer, parameter :: side(2)=[qf_call,qf_put],asof=740000,expiry=asof+730
    real(dp), parameter :: k(2)=[100._dp,105._dp],qty(2)=[1._dp,-2._dp]
    type(hybrid_hw_model) :: model
    type(exercise_schedule) :: exercise,empty
    type(hybrid_hw_carry_scenario) :: scenario(5),shift(2)
    type(hybrid_hw_scenario_result) :: d(5),s(2),f(2)
    type(discount_curve) :: rates(2),yields(2)
    type(hybrid_hw_carry_scenario) :: two_curves(3)
    type(hybrid_hw_scenario_result) :: curves(3)
    type(hybrid_hw_bermudan_result) :: single(2)
    type(cash_dividends) :: cash
    integer :: i,status
    real(dp) :: w

    model=hybrid_hw_model(heston_parameters(.0625_dp,1._dp,.0625_dp,0._dp,0._dp), &
        heston_hw_rate_parameters(.25_dp,0._dp),.05_dp,0._dp,0._dp,1.5_dp)
    call make_exercise_schedule([.5_dp],exercise,status)
    if (status/=qf_ok) error stop 'exercise'
    d=hybrid_hw_bermudan_scenarios(side,100._dp,k,qty,model,exercise,scenario,90000,240000,3,173, &
        [.5_dp],reshape([2._dp,14._dp,2._dp,0._dp,-1._dp],[1,5]),exercise_before_cash=.true.)
    if (any(d(:4)%status/=qf_ok) .or. d(5)%status/=qf_invalid) error stop 'scenario statuses'
    if (any(d(:4)%simulation_steps/=3)) error stop 'grid differs across amounts'
    if (d(3)%pnl/=0 .or. d(3)%paired_error/=0 .or. any(d(3)%leg_pnl/=0)) error stop 'identical scenario'
    if (abs(sum(d(2)%leg_pnl)-d(2)%pnl)>1.e-10_dp) error stop 'signed P&L'
    if (d(2)%legs(1)%early_fraction<.24_dp .or. d(1)%legs(1)%early_fraction>.04_dp) error stop 'refit call policy'
    if (d(2)%legs(2)%early_fraction>.04_dp .or. d(1)%legs(2)%early_fraction<.08_dp) error stop 'refit put policy'
    if (abs(d(2)%pnl+17.19755_dp)>.25_dp) error stop 'quadrature stress P&L'
    if (abs(d(4)%pnl-d(2)%pnl-19.51398_dp)>.25_dp) error stop 'removed dividend quadrature'
    if (d(2)%paired_error<.025_dp .or. d(2)%paired_error>.06_dp) error stop 'paired sampling error'
    print '(a,4f13.6)', 'Dividend stress P&L, paired SE, call and put exercise: ', &
        d(2)%pnl,d(2)%paired_error,d(2)%legs%early_fraction

    ! Equal nonflat carry shocks preserve spot path by path, but change
    ! the expiry discount. An earlier cash date (not an exercise date)
    ! is kept even for zero amounts in both scenarios.
    call make_exercise_schedule([real(dp)::],empty,status)
    model%equity=heston_parameters(.0625_dp,1.4_dp,.04_dp,.35_dp,-.4_dp)
    model%rates%rate_vol=.045_dp
    model%stock_rate_correlation=-.3_dp
    shift(2)%rate_path=forward_path([.6_dp,1.5_dp],[.08_dp,.06_dp])
    shift(2)%yield_path=forward_path([.6_dp,1.5_dp],[.03_dp,.01_dp])
    w=exp(-.027_dp)
    s=hybrid_hw_bermudan_scenarios(side,100._dp,k,qty,model,empty,shift,0,9000,8,763,[.43_dp], &
        reshape([7._dp,7._dp],[1,2]))
    call equal_shift(s,w)
    f=hybrid_hw_bermudan_scenarios(side,100._dp,k,qty,model,empty,shift,0,9000,8,763,[.43_dp], &
        reshape([0._dp,0._dp],[1,2]))
    call equal_shift(f,w)
    if (any(f%simulation_steps/=s%simulation_steps)) error stop 'zero amount changed earlier cash node'
    ! Use duplicated contracts with offsetting positions.
    s=hybrid_hw_bermudan_scenarios([qf_put,qf_put],100._dp,k([2,2]),qty*[1._dp,.5_dp],model,empty,shift,0,50,8,763)
    if (any(s%price/=0) .or. any(s%pnl/=0) .or. any(s%paired_error/=0)) error stop 'offsetting contracts'

    ! Independent rate/yield shocks should reproduce the existing strip
    ! prices with the same paths, then aggregate their signed differences.
    two_curves(2)%rate_path=shift(2)%rate_path
    two_curves(3)%yield_path=shift(2)%yield_path
    curves=hybrid_hw_bermudan_scenarios(side,100._dp,k,qty,model,exercise,two_curves,1024,4096,8,763,[.43_dp], &
        reshape([7._dp,7._dp,7._dp],[1,3]))
    call make_cash_dividends([.43_dp],[7._dp],cash,status)
    if (status/=qf_ok .or. any(curves%status/=qf_ok)) error stop 'rate/yield scenarios'
    do i=1,3
        single=hybrid_hw_bermudan_strip(side,100._dp,k,model,exercise,1024,4096,8,763,cash, &
            rate_path=two_curves(i)%rate_path,yield_path=two_curves(i)%yield_path)
        if (any(single%status/=qf_ok)) error stop 'standalone rate/yield strip'
        if (any(single%price/=curves(i)%legs%price)) error stop 'standalone leg reproducibility'
        if (abs(sum(qty*single%price)-curves(i)%price)>1.e-11_dp) error stop 'portfolio aggregate'
    end do
    if (curves(2)%pnl<=0 .or. curves(3)%pnl>=0) error stop 'rate/yield shock direction'

    ! Calendar wrapper and invalid baseline behavior.
    call make_discount_curve(asof,[asof,expiry],exp(-[0._dp,.1_dp]),rates(1),status)
    call make_discount_curve(asof,[asof,expiry],exp(-[0._dp,.14_dp]),rates(2),status)
    call make_discount_curve(asof,[asof,expiry],[1._dp,1._dp],yields(1),status)
    call make_discount_curve(asof,[asof,expiry],exp(-[0._dp,.04_dp]),yields(2),status)
    s=hybrid_hw_bermudan_dated_scenarios(side,100._dp,k,qty,model,asof,expiry,rates,yields,[integer::], &
        0,9000,8,763,[asof+91],reshape([7._dp,7._dp],[1,2]))
    call equal_shift(s,exp(-.04_dp))
    call make_discount_curve(asof+1,[asof+1,expiry],[1._dp,1._dp],yields(1),status)
    s=hybrid_hw_bermudan_dated_scenarios(side,100._dp,k,qty,model,asof,expiry,rates,yields,[integer::],0,500,8,763)
    if (s(1)%status/=curve_valuation_mismatch .or. s(2)%status/=qf_ok .or. .not. ieee_is_nan(s(2)%pnl)) &
        error stop 'invalid baseline'
contains
    subroutine equal_shift(x,weight)
        type(hybrid_hw_scenario_result), intent(in) :: x(2)
        real(dp), intent(in) :: weight
        if (any(x%status/=qf_ok)) error stop 'equal carry shift status'
        if (x(1)%standard_error<=0) error stop 'zero unpaired uncertainty'
        if (abs(x(2)%pnl-(weight-1)*x(1)%price)>2.e-11_dp) error stop 'equal carry shift P&L'
        if (abs(x(2)%paired_error-(1-weight)*x(1)%standard_error)>2.e-12_dp) error stop 'equal shift paired error'
        if (abs(x(2)%standard_error-weight*x(1)%standard_error)>2.e-12_dp) error stop 'equal shift standard error'
    end subroutine equal_shift
end program test_hybrid_hw_scenarios

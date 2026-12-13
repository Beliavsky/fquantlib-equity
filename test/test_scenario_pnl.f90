program test_scenario_pnl
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_dates, only: iso_day
    use qf_dated_cash, only: dated_cash_on_expiry
    use qf_scenario_pnl, only: scenario_pnl,scenario_leg,market_shock,scenario_report
    implicit none
    type(scenario_leg) :: legs(3)
    type(market_shock) :: shocks(3)
    type(scenario_report) :: r
    integer :: valuation,expiry,later,ex_date
    real(dp), parameter :: tol = 1.e-10_dp

    valuation = iso_day('2027-01-01')
    ex_date = iso_day('2027-03-01')
    expiry = iso_day('2027-06-01')
    later = iso_day('2027-10-01')
    legs = [scenario_leg(qf_call,expiry,.true.,100._dp,0._dp,-1._dp,100._dp), &
            scenario_leg(qf_call,later,.false.,100._dp,0._dp,2._dp,50._dp), &
            scenario_leg(qf_put,valuation,.false.,111._dp,0._dp,1._dp,100._dp)]
    shocks = [market_shock(0._dp,0._dp),market_shock(10._dp,0._dp),market_shock(-5._dp,0._dp)]
    r = scenario_pnl(valuation,110._dp,0._dp,0._dp,legs,shocks,100,100,[ex_date],[4._dp])
    if (r%status /= qf_ok) error stop 'deterministic cash book failed'
    if (any(abs(r%base_price-[10._dp,6._dp,1._dp]) > tol)) error stop 'deterministic baseline'
    if (any(r%leg_pnl(:,1) /= 0) .or. r%total_pnl(1) /= 0) error stop 'zero shock'
    if (abs(r%total_pnl(2)+100) > tol) error stop 'up shock position P&L'
    if (abs(r%total_pnl(3)-550) > tol) error stop 'down shock position P&L'
    if (any(abs(r%total_value-r%base_value-r%total_pnl) > tol)) error stop 'total value reconciliation'

    ! An ex-date between expiries affects only the longer option.
    r = scenario_pnl(valuation,110._dp,0._dp,0._dp,legs,shocks,100,100,[expiry+1],[4._dp])
    if (r%status /= qf_ok) error stop 'cash between expiries failed'
    if (any(abs(r%base_price-[10._dp,6._dp,1._dp]) > tol)) error stop 'cash between expiries'
    r = scenario_pnl(valuation,110._dp,0._dp,0._dp,legs,shocks,100,100,[expiry],[4._dp])
    if (r%status /= dated_cash_on_expiry .or. r%bad_leg /= 1) error stop 'ambiguous expiry dividend'
    shocks(3)%vol_points = -1
    r = scenario_pnl(valuation,110._dp,0._dp,0._dp,legs,shocks,100,100)
    if (r%status /= qf_invalid .or. r%bad_scenario /= 3 .or. r%bad_leg /= 1) error stop 'negative shocked vol'

    ! Identical offsetting contracts cancel exactly, including shocked prices.
    legs(2) = legs(1)
    legs(2)%quantity = 1
    legs(:2)%volatility = 0.2_dp
    r = scenario_pnl(valuation,110._dp,0.03_dp,0._dp,legs(:2),shocks,100,100,[ex_date],[4._dp])
    if (r%status /= qf_ok) error stop 'offsetting cash book failed'
    if (r%base_value /= 0 .or. any(r%total_value /= 0) .or. any(r%total_pnl /= 0)) error stop 'netting'
end program test_scenario_pnl

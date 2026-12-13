program test_call_fit
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_call_fit, only: call_fit_result,fit_call_prices,call_fit_infeasible
    implicit none
    type(call_fit_result) :: fit
    real(dp), parameter :: k(3) = [.9_dp,1._dp,1.1_dp]
    real(dp), parameter :: good(3) = [.14_dp,.09_dp,.06_dp],bad(3) = [.14_dp,.12_dp,.06_dp]
    fit = fit_call_prices(k,good,good,good)
    if (fit%status /= qf_ok) error stop 'locked feasible'
    if (fit%iterations /= 0 .or. any(fit%price /= good)) error stop 'unchanged feasible'
    fit = fit_call_prices(k,bad,bad,bad)
    if (fit%status /= call_fit_infeasible) error stop 'locked inconsistent'
    if (abs(fit%relaxation-.01_dp) > 5.e-13_dp .or. allocated(fit%price)) error stop 'minimum relaxation'
    fit = fit_call_prices(k,[.11_dp,.08_dp,.02_dp],[.18_dp,.16_dp,.10_dp],bad)
    if (fit%status /= qf_ok) error stop 'repair feasible'
    if (maxval(abs(fit%price-[.14666666666666667_dp,.10666666666666667_dp,.06666666666666667_dp])) > 5.e-12_dp) &
        error stop 'orthogonal butterfly projection'
    fit = fit_call_prices([.5_dp,.6_dp],[.51_dp,.40_dp],[.51_dp,.40_dp],[.51_dp,.40_dp])
    if (fit%status /= call_fit_infeasible .or. abs(fit%relaxation-.01_dp*6/11) > 5.e-13_dp) error stop 'lower slope'
    fit = fit_call_prices([.5_dp,1._dp],[.50_dp,.15_dp],[.50_dp,.15_dp],[.50_dp,.15_dp])
    if (fit%status /= qf_ok) error stop 'anchor no false positive'
    fit = fit_call_prices([.5_dp,1._dp],[.69_dp,.30_dp],[.69_dp,.30_dp],[.69_dp,.30_dp])
    if (fit%status /= call_fit_infeasible) error stop 'anchor convexity'
    fit = fit_call_prices([1._dp],[.20_dp],[.10_dp],[.15_dp])
    if (fit%status /= call_fit_infeasible .or. abs(fit%relaxation-.05_dp) > 5.e-13_dp) error stop 'inconsistent band'
    fit = fit_call_prices([1._dp],[.10_dp],[.20_dp],[.30_dp])
    if (fit%status /= qf_ok .or. abs(fit%price(1)-.20_dp) > 5.e-13_dp) error stop 'projection onto spread'
    fit = fit_call_prices([1._dp,1._dp],[.10_dp,.10_dp],[.20_dp,.20_dp],[.15_dp,.15_dp])
    if (fit%status /= qf_invalid) error stop 'duplicate strikes'
    print '(a)', 'Convex strike fit: exact projection, slope limits, origin anchor, and relaxation passed.'
end program test_call_fit

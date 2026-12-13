program test_calendar_fit
    use qf_equity, only: dp,qf_ok
    use qf_calendar_fit, only: calendar_fit_result,fit_calendar_prices,calendar_fit_infeasible
    implicit none
    type(calendar_fit_result) :: fit
    real(dp), parameter :: k(6) = [.9_dp,1._dp,1.1_dp,.9_dp,1._dp,1.1_dp]
    real(dp), parameter :: mid(6) = [.14_dp,.10_dp,.07_dp,.12_dp,.08_dp,.05_dp]
    real(dp), parameter :: pv(6) = [98._dp,98._dp,98._dp,100.8_dp,100.8_dp,100.8_dp]
    real(dp), parameter :: rk(6) = [.8_dp,1._dp,1.2_dp,.9_dp,1.1_dp,1.3_dp]
    real(dp), parameter :: ragged(6) = [.25_dp,.14_dp,.07_dp,.19_dp,.11_dp,.06_dp]
    real(dp), parameter :: nk(8) = [.9_dp,1._dp,1.1_dp,2._dp,3._dp,.9_dp,1._dp,1.1_dp]
    real(dp), parameter :: nm(8) = [.14_dp,.10_dp,.07_dp,.02_dp,.01_dp,.12_dp,.08_dp,.05_dp]

    fit = fit_calendar_prices([3,3],k,mid,mid,mid,pv)
    if (fit%status /= calendar_fit_infeasible .or. allocated(fit%price)) error stop 'locked pair requires relaxation'
    if (abs(fit%relaxation-.02_dp/(1/98._dp+1/100.8_dp)) > 2.e-9_dp) error stop 'currency relaxation'
    fit = fit_calendar_prices([3,3],k,mid-.02_dp,mid+.02_dp,mid,pv)
    if (fit%status /= qf_ok) error stop 'joint projection status'
    if (maxval(abs(fit%price-[.13_dp,.09_dp,.06_dp,.13_dp,.09_dp,.06_dp])) > 2.e-11_dp) error stop 'orthogonal fit'
    if (fit%calendar_constraints /= 3 .or. fit%overlap_pairs /= 1) error stop 'equal grids'
    fit = fit_calendar_prices([3,3],rk,ragged,ragged,ragged,0*pv+100)
    if (fit%status /= calendar_fit_infeasible .or. fit%calendar_constraints /= 4) error stop 'union of ragged grids'
    if (abs(fit%relaxation-.25_dp) > 2.e-9_dp) error stop 'ragged relaxation'
    fit = fit_calendar_prices([3,2,3],nk,nm,nm,nm,0*nk+100)
    if (fit%status /= calendar_fit_infeasible) error stop 'nonadjacent overlapping expiries'
    if (fit%uncovered_pairs /= 2 .or. fit%overlap_pairs /= 1) error stop 'disjoint accounting'
    if (abs(fit%relaxation-1._dp) > 2.e-9_dp) error stop 'nonadjacent relaxation'
    print '(a)', 'Calendar fit: joint projection, price-unit relaxation, ragged and nonadjacent overlaps passed.'
end program test_calendar_fit

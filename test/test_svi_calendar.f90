program test_svi_calendar
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_svi, only: svi_parameters,svi_fit_result,svi_point,svi_calendar_report,evaluate_svi,check_svi_calendar, &
        svi_calendar_crossed,svi_calendar_disjoint,svi_calendar_unverified,svi_calendar_unavailable,check_svi_shape
    implicit none
    type(svi_fit_result) :: earlier,later
    type(svi_calendar_report) :: report
    type(svi_point) :: a(6),b(6)
    real(dp) :: knots(6),floor
    logical :: ok

    earlier%params = svi_parameters(.050_dp,.05_dp,0._dp,0._dp,.20_dp)
    later%params = svi_parameters(.035_dp,.10_dp,0._dp,0._dp,.10_dp)
    earlier%status = qf_ok
    later%status = qf_ok
    earlier%k_lower = -.5_dp
    earlier%k_upper = .5_dp
    later%k_lower = earlier%k_lower
    later%k_upper = earlier%k_upper
    knots = [-.5_dp,-.4_dp,-.35_dp,.35_dp,.4_dp,.5_dp]
    a = evaluate_svi(earlier,knots)
    b = evaluate_svi(later,knots)
    if (any(b%variance <= a%variance)) error stop 'calendar witness must pass all quoted knots'
    report = check_svi_calendar(earlier,later)
    if (report%status /= svi_calendar_crossed) error stop 'missed a hidden SVI calendar crossing'
    if (abs(report%witness_k) > .1_dp .or. report%worst_sampled_gap >= -.01_dp) error stop 'wrong calendar witness'

    ! These two controls exercise positive order and tangency.
    earlier%params%theta = .035_dp
    later%params%theta = .050_dp
    report = check_svi_calendar(earlier,later)
    if (report%status /= qf_ok) error stop 'rejected a strictly ordered pair'
    report = check_svi_calendar(earlier,later,max_intervals=0)
    if (report%status /= svi_calendar_unverified) error stop 'budget exhaustion is not a certificate'
    earlier%params%theta = .050_dp
    report = check_svi_calendar(earlier,later)
    if (report%status /= qf_ok) error stop 'rejected tangency without a crossing'
    report = check_svi_calendar(earlier,earlier,max_intervals=0)
    if (report%status /= qf_ok) error stop 'rejected identical slices'
    later%k_lower = .5_dp
    later%k_upper = .8_dp
    report = check_svi_calendar(earlier,later)
    if (report%status /= qf_ok .or. report%samples /= 1) error stop 'one-point common range'
    later%k_lower = .6_dp
    report = check_svi_calendar(earlier,later)
    if (report%status /= svi_calendar_disjoint) error stop 'no overlap must not be certified'
    later%status = qf_invalid
    report = check_svi_calendar(earlier,later)
    if (report%status /= svi_calendar_unavailable) error stop 'unfitted slice must not be certified'

    ! Positive density alone does not prevent an increasing call price.
    call check_svi_shape(svi_parameters(.0055_dp,.5_dp,0._dp,0._dp,.001_dp),.0009_dp,.0011_dp,floor,ok)
    if (ok) error stop 'finite-interval SVI accepted a vertical spread violation'
    print '(a)','SVI calendar: hidden crossing, valid tangency, disjoint ranges, and budget exhaustion passed.'
end program test_svi_calendar

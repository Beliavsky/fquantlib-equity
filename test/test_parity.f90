program test_parity
    use ieee_arithmetic, only: ieee_is_nan,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_expired
    use qf_discount, only: discount_curve,make_discount_curve,curve_beyond_last_pillar
    use qf_dates, only: iso_day
    use qf_parity, only: parity_pair,parity_result,fit_parity,fit_dated_parity, &
        parity_no_overlap,parity_no_positive_forward
    implicit none
    type(parity_pair) :: p(2)
    type(parity_result) :: fit
    type(discount_curve) :: curve
    real(dp) :: nan
    integer :: date,status

    p = [parity_pair(100._dp,12._dp,14._dp,9._dp,11._dp),parity_pair(105._dp,7._dp,9._dp,11._dp,13._dp)]
    fit = fit_parity(100._dp,1._dp,1._dp,p)
    if (fit%status /= qf_ok) error stop 'overlap status'
    if (fit%forward /= 102 .or. fit%forward_lower /= 101 .or. fit%forward_upper /= 103) error stop 'overlap bounds'
    if (fit%lower_pair /= 1 .or. fit%upper_pair /= 2 .or. fit%pv_slack /= 0) error stop 'binding pairs'
    if (abs(fit%dividend_factor-1.02_dp) > 1.e-15_dp .or. abs(fit%zero_yield+log(1.02_dp)) > 1.e-15_dp) &
        error stop 'factor or yield'
    date = iso_day('2024-02-29')
    call make_discount_curve(date,[date+365],[1._dp],curve,status)
    if (status /= qf_ok) error stop 'rate curve'
    fit = fit_dated_parity(100._dp,date+365,curve,p)
    if (fit%status /= qf_ok .or. fit%forward /= 102) error stop 'dated parity'
    fit = fit_dated_parity(100._dp,date+366,curve,p)
    if (fit%status /= curve_beyond_last_pillar) error stop 'missing rate'
    fit = fit_dated_parity(100._dp,date,curve,p)
    if (fit%status /= qf_expired) error stop 'expired'
    fit = fit_parity(100._dp,1._dp,0._dp,p)
    if (fit%status /= qf_invalid) error stop 'zero discount'
    fit = fit_parity(100._dp,1._dp,1._dp,p(:0))
    if (fit%status /= qf_invalid) error stop 'empty pairs'
    fit = fit_parity(100._dp,1._dp,1._dp,p(2:1:-1))
    if (fit%status /= qf_invalid) error stop 'sorted strikes'
    p(2)%put_bid = 16
    p(2)%put_ask = 18
    fit = fit_parity(100._dp,1._dp,1._dp,p)
    if (fit%status /= parity_no_overlap .or. fit%pv_slack /= 1.5_dp) error stop 'gap'
    if (.not. ieee_is_nan(fit%forward) .or. .not. ieee_is_nan(fit%dividend_factor)) error stop 'conflicted fit'
    p(1) = parity_pair(10._dp,0._dp,0._dp,20._dp,21._dp)
    fit = fit_parity(100._dp,1._dp,1._dp,p(:1))
    if (fit%status /= parity_no_positive_forward) error stop 'negative forward'
    p(1)%put_bid = 8
    fit = fit_parity(100._dp,1._dp,1._dp,p(:1))
    if (fit%status /= qf_ok .or. fit%forward_lower /= 0 .or. fit%forward /= 1) error stop 'positive interval subset'
    nan = ieee_value(0._dp,ieee_quiet_nan)
    p(1)%strike = nan
    fit = fit_parity(100._dp,1._dp,1._dp,p)
    if (fit%status /= qf_invalid) error stop 'nonfinite inputs'
    print '(a)', 'Parity: overlaps, binding strikes, quote conflict, positive forwards, and dates passed.'
end program test_parity

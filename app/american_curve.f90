program american_curve
    use qf_equity, only: dp,qf_ok,qf_put
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,discount_point,make_discount_curve,discount_at
    use qf_dated_cash, only: make_dated_cash_dividends
    use qf_fd, only: fd_result,finite_difference_price,cash_dividends
    use qf_fd_iv, only: fd_iv_result
    use qf_curve_fd, only: curve_fd_price,curve_fd_iv
    implicit none
    type(discount_curve) :: curve
    type(discount_point) :: maturity
    type(cash_dividends) :: schedule
    type(fd_result) :: american,flat_equivalent
    type(fd_iv_result) :: fit
    integer :: asof,expiry,knot,status
    real(dp) :: mid_discount

    asof = iso_day('2024-02-28')
    knot = iso_day('2024-08-26')
    expiry = iso_day('2025-02-27')
    mid_discount = exp(.2_dp*actual_365_fixed(asof,knot))
    call make_discount_curve(asof,[knot,expiry],[mid_discount,1._dp],curve,status)
    if (status /= qf_ok) error stop 'invalid demonstration curve'
    call make_dated_cash_dividends(asof,expiry,[knot],[3._dp],schedule,status)
    if (status /= qf_ok) error stop 'invalid demonstration dividends'
    maturity = discount_at(curve,expiry)
    american = curve_fd_price(qf_put,85._dp,100._dp,expiry,0._dp,.28_dp,curve,480,640, &
        dividends=schedule,concentrated=.true.)
    flat_equivalent = finite_difference_price(qf_put,85._dp,100._dp,maturity%years,maturity%zero_rate,0._dp, &
        .28_dp,480,640,dividends=schedule,concentrated=.true.)
    if (american%status /= qf_ok .or. flat_equivalent%status /= qf_ok) error stop 'pricing failed'
    fit = curve_fd_iv(qf_put,85._dp,100._dp,expiry,0._dp,american%price,curve,480,640, &
        dividends=schedule,concentrated=.true.)
    if (fit%status /= qf_ok .or. abs(fit%vol-.28_dp) > 1.e-8_dp) error stop 'IV round trip failed'
    print '(a,f11.6)', 'American price, piecewise forward rates: ',american%price
    print '(a,f11.6)', 'American price, constant expiry zero rate: ',flat_equivalent%price
    print '(a,f11.6)', 'Recovered volatility: ',fit%vol
end program american_curve

program test_dates
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_put
    use qf_dates, only: invalid_date,iso_day,actual_365_fixed
    use qf_cash, only: cash_dividends,cash_event_grid
    use qf_dated_cash, only: make_dated_cash_dividends,dated_cash_on_valuation,dated_cash_on_expiry
    use qf_fd, only: finite_difference_price,fd_result
    implicit none
    integer :: asof,expiry,status
    integer :: days(4)
    real(dp), allocatable :: tau(:),cash(:)
    real(dp) :: maturity
    type(cash_dividends) :: schedule
    type(fd_result) :: val

    if (iso_day('0001-01-01') /= 1 .or. iso_day('9999-12-31') /= 3652059) error stop 'ordinal endpoints'
    if (iso_day('2024-03-01')-iso_day('2024-02-28') /= 2) error stop 'leap day'
    if (iso_day('2000-03-01')-iso_day('2000-02-28') /= 2) error stop '400-year rule'
    if (iso_day('1900-03-01')-iso_day('1900-02-28') /= 1) error stop '100-year rule'
    if (iso_day('2100-02-29') /= invalid_date) error stop 'nonleap century'
    if (iso_day('2025-01-01')-iso_day('2024-12-31') /= 1) error stop 'year change'
    if (any(iso_day([character(12):: '2024-04-31','0000-01-01','2024-01-00','2024-13-01', &
        '24-01-01','2024/01/01','2024-02-9','202+-02-01','2024-01-01x']) /= invalid_date)) error stop 'syntax'
    if (.not. ieee_is_nan(actual_365_fixed(0,365))) error stop 'invalid day should yield NaN'
    asof = iso_day('2024-02-28')
    expiry = iso_day('2025-02-28')
    if (actual_365_fixed(asof,expiry) /= 366._dp/365) error stop 'fixed denominator'
    if (actual_365_fixed(expiry,asof) /= -366._dp/365) error stop 'signed year fraction'

    days = iso_day(['2024-02-20','2024-02-29','2024-05-11','2025-06-01'])
    call make_dated_cash_dividends(asof,expiry,days,[8._dp,1._dp,3._dp,4._dp],schedule,status)
    if (status /= qf_ok) error stop 'dated cash'
    maturity = actual_365_fixed(asof,expiry)
    call cash_event_grid(schedule,maturity,1._dp,tau,cash,status)
    if (status /= qf_ok .or. size(cash) /= 2) error stop 'trimmed cash schedule'
    if (any(cash /= [1._dp,3._dp])) error stop 'selected cash amounts'
    if (maxval(abs((maturity-tau)-[1._dp/365,73._dp/365])) > 2.e-16_dp) error stop 'dated cash times'
    val = finite_difference_price(qf_put,100._dp,100._dp,maturity,.04_dp,0._dp,.2_dp,160,240,dividends=schedule)
    if (val%status /= qf_ok) error stop 'dated pricing'

    call make_dated_cash_dividends(asof,expiry,[asof],[0._dp],schedule,status)
    if (status /= dated_cash_on_valuation) error stop 'valuation boundary'
    call make_dated_cash_dividends(asof,expiry,[expiry],[1._dp],schedule,status)
    if (status /= dated_cash_on_expiry) error stop 'expiry boundary'
    call make_dated_cash_dividends(asof,expiry,[expiry,asof],[1._dp,1._dp],schedule,status)
    if (status /= qf_invalid) error stop 'unsorted dates'
    call make_dated_cash_dividends(asof,expiry,[days(2),days(2)],[1._dp,1._dp],schedule,status)
    if (status /= qf_invalid) error stop 'duplicate dates'
    call make_dated_cash_dividends(asof,expiry,[days(1)],[-1._dp],schedule,status)
    if (status /= qf_invalid) error stop 'invalid cash even outside the window'
    call make_dated_cash_dividends(asof,expiry,days,[1._dp],schedule,status)
    if (status /= qf_invalid) error stop 'size validation'
    call make_dated_cash_dividends(expiry,asof,days,[1._dp,1._dp,1._dp,1._dp],schedule,status)
    if (status /= qf_invalid) error stop 'expiry before valuation'
    call make_dated_cash_dividends(asof,asof,days,[1._dp,1._dp,1._dp,1._dp],schedule,status)
    if (status /= qf_ok) error stop 'same day, no event at boundary'
    call cash_event_grid(schedule,0._dp,1._dp,tau,cash,status)
    if (status /= qf_ok .or. size(cash) /= 0) error stop 'empty dated cash schedule'
    print '(a)', 'Dates: Gregorian calendar, ACT/365F, and dated cash windows passed.'
end program test_dates

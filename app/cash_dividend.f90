program cash_dividend
    use qf_equity, only: dp,qf_call,qf_ok
    use qf_fd, only: cash_dividends,make_cash_dividends,finite_difference_price,fd_result
    implicit none
    type(cash_dividends) :: schedule
    type(fd_result) :: prices(2),no_div
    integer :: status

    call make_cash_dividends([4._dp/365],[12._dp],schedule,status)
    if (status /= qf_ok) error stop 'invalid demo schedule'
    prices = finite_difference_price(qf_call,120._dp,100._dp,60._dp/365,.04_dp,0._dp,.20_dp,600,800, &
        american=[.true.,.false.],dividends=schedule)
    no_div = finite_difference_price(qf_call,120._dp,100._dp,60._dp/365,.04_dp,0._dp,.20_dp,600,800,american=.false.)
    if (any(prices%status /= qf_ok) .or. no_div%status /= qf_ok) error stop 'cash dividend pricing failed'
    print '(a,f10.6)', 'American call with cash dividend: ',prices(1)%price
    print '(a,f10.6)', 'European call with cash dividend: ',prices(2)%price
    print '(a,f10.6)', 'European call without dividend:   ',no_div%price
    print '(a,f10.6)', 'Early-exercise premium:          ',prices(1)%price-prices(2)%price
end program cash_dividend

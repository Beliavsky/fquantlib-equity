program american_iv
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_fd, only: cash_dividends,make_cash_dividends,finite_difference_price,fd_result
    use qf_fd_iv, only: fd_implied_vol,fd_iv_status_name,fd_iv_result,fd_iv_flat
    implicit none
    type(cash_dividends) :: schedule
    type(fd_result) :: marks(2)
    type(fd_iv_result) :: result(2), put
    integer :: status,j
    call make_cash_dividends([.2_dp,.7_dp],[1.25_dp,1.5_dp],schedule,status)
    if (status /= qf_ok) error stop 'invalid demo schedule'
    marks = finite_difference_price([qf_call,qf_put],100._dp,[100._dp,105._dp],1._dp,.04_dp,0._dp, &
        [.23_dp,.28_dp],240,320,dividends=schedule)
    if (any(marks%status /= qf_ok)) error stop 'could not make demo quotes'
    result = fd_implied_vol([qf_call,qf_put],100._dp,[100._dp,105._dp],1._dp,.04_dp,0._dp, &
        marks%price,240,320,dividends=schedule,quote_tol=.01_dp)
    if (any(result%status /= qf_ok)) error stop 'could not invert demo quotes'
    do j = 1,2
        print '(a,i0,a,f10.6,a,f10.6,a,f11.7)', 'Quote ',j,': price ',marks(j)%price, &
            ', IV ',result(j)%vol,', vol sensitivity ',result(j)%vol_uncertainty
    end do
    put = fd_implied_vol(qf_put,50._dp,100._dp,1._dp,.04_dp,0._dp,50._dp,240,320)
    if (put%status /= fd_iv_flat) error stop 'exercise plateau not detected'
    print '(2a)', 'Deep put quoted at intrinsic: ',fd_iv_status_name(put%status)
end program american_iv

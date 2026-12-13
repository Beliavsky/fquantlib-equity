program heston_hw_fd_dated_demo
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_dates, only: iso_day
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    implicit none
    type(discount_curve) :: base,front,yld
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: a,b,c,d
    integer :: day,expiry,side,status
    real(dp), parameter :: k=100._dp
    day=iso_day('2026-12-08')
    expiry=day+1095
    m=heston_parameters(.23_dp**2,1._dp,.23_dp**2,0._dp,-.3_dp)
    hw=heston_hw_rate_parameters(.25_dp,.06_dp)
    call make_discount_curve(day,[expiry],exp(-[.12_dp]),base,status)
    if (status/=qf_ok) error stop 'flat rate'
    call make_discount_curve(day,day+[183,365,1095],exp(-[.035_dp,.04_dp,.12_dp]),front,status)
    if (status/=qf_ok) error stop 'dated rates'
    call make_discount_curve(day,[expiry],exp(-[.09_dp]),yld,status)
    if (status/=qf_ok) error stop 'dividend curve'
    print '(a)', 'Same expiry discounts; only the funding curve before the cash event is different.'
    print '(a)', '             Flat curve    Front-loaded     Difference'
    do side=qf_put,qf_call,2
        a=heston_hw_fd_dated_price(side,100._dp,k,expiry,base,yld,m,hw,-.35_dp)
        b=heston_hw_fd_dated_price(side,100._dp,k,expiry,front,yld,m,hw,-.35_dp)
        c=heston_hw_fd_dated_price(side,100._dp,k,expiry,base,yld,m,hw,-.35_dp, &
            exercise_days=[day+365],cash_days=[day+183],cash_amounts=[30._dp])
        d=heston_hw_fd_dated_price(side,100._dp,k,expiry,front,yld,m,hw,-.35_dp, &
            exercise_days=[day+365],cash_days=[day+183],cash_amounts=[30._dp])
        if (any([a%status,b%status,c%status,d%status]/=qf_ok)) error stop 'dated grid failed'
        print '(a,3f15.6)', merge('Call, EU',' Put, EU',side==qf_call),a%price,b%price,b%price-a%price
        print '(a,3f15.6)', merge('Call, BM',' Put, BM',side==qf_call),c%price,d%price,d%price-c%price
    end do
end program

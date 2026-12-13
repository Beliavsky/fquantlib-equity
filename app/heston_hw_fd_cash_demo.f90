program heston_hw_fd_cash_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    use qf_cash
    use qf_exercise
    implicit none
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: eu,pre,post
    type(cash_dividends) :: cash
    type(exercise_schedule) :: date
    integer :: side,st
    real(dp) :: strike
    m=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.3_dp)
    hw=heston_hw_rate_parameters(.15_dp,.025_dp)
    call make_cash_dividends([.5_dp],[12._dp],cash,st)
    if (st/=qf_ok) error stop 'dividend'
    call make_exercise_schedule([.5_dp],date,st)
    if (st/=qf_ok) error stop 'exercise'
    print '(a)', '$12 cash drop at six months, maturity 1.25 years'
    print '(a)', '  Side Strike      European   Exercise before   Exercise after'
    do side=qf_put,qf_call,2
        strike=merge(95._dp,105._dp,side==qf_call)
        eu=heston_hw_fd_price(side,100._dp,strike,1.25_dp,.04_dp,.01_dp,m,hw,.35_dp,dividends=cash)
        pre=heston_hw_fd_price(side,100._dp,strike,1.25_dp,.04_dp,.01_dp,m,hw,.35_dp, &
                              exercise=date,dividends=cash,exercise_before_cash=.true.)
        post=heston_hw_fd_price(side,100._dp,strike,1.25_dp,.04_dp,.01_dp,m,hw,.35_dp,exercise=date,dividends=cash)
        if (any([eu%status,pre%status,post%status]/=qf_ok)) error stop 'grid did not converge'
        print '(a,f8.2,3f17.7)', merge('Call',' Put',side==qf_call),strike,eu%price,pre%price,post%price
    end do
end program

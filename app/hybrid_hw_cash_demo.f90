program hybrid_hw_cash_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan_strip,hybrid_hw_bermudan_result
    implicit none
    integer, parameter :: side(2)=[qf_call,qf_put]
    real(dp), parameter :: k(2)=[95._dp,105._dp]
    type(exercise_schedule) :: dates
    type(cash_dividends) :: cash
    type(hybrid_hw_model) :: m
    type(hybrid_hw_bermudan_result) :: price(2)
    integer :: st,i,j
    call make_exercise_schedule([.5_dp],dates,st)
    if (st/=qf_ok) error stop 'exercise schedule'
    call make_cash_dividends([.5_dp],[12._dp],cash,st)
    if (st/=qf_ok) error stop 'cash schedule'
    m=hybrid_hw_model(heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.3_dp), &
        heston_hw_rate_parameters(.15_dp,.025_dp),.04_dp,.01_dp,.35_dp,1.25_dp)
    print '(a)', 'Spot 100, $12 ex-dividend at 0.5 years, expiry at 1.25 years'
    print '(a)', '  timing   right  strike       price      European      premium   paired SE'
    do j=1,2
        price=hybrid_hw_bermudan_strip(side,100._dp,k,m,dates,36000,115000,32,809,cash,exercise_before_cash=j==1)
        if (any(price%status/=qf_ok)) error stop 'price failed'
        do i=1,2
            print '(2x,a,2x,a,f8.0,4f13.6)',merge('before','after ',j==1),merge('call','put ',i==1),k(i), &
                price(i)%price,price(i)%european,price(i)%premium,price(i)%premium_error
        end do
    end do
end program hybrid_hw_cash_demo

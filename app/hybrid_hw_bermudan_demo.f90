program hybrid_hw_bermudan_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan_strip,hybrid_hw_bermudan_result
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    integer, parameter :: side(2)=[qf_put,qf_call]
    real(dp), parameter :: k(2)=[105._dp,90._dp],rho(2)=[-.5_dp,.5_dp]
    type(exercise_schedule) :: dates
    type(hybrid_hw_model) :: m
    type(hybrid_hw_bermudan_result) :: price(2)
    integer :: stat,i,j
    call make_exercise_schedule([183._dp/365,1._dp],dates,stat)
    if (stat/=qf_ok) error stop 'bad exercise schedule'
    m=hybrid_hw_model(heston_parameters(.04_dp,1.3_dp,.045_dp,.34_dp,-.45_dp), &
        heston_hw_rate_parameters(.15_dp,.035_dp),.06_dp,.05_dp,0._dp,2._dp)
    print '(a)', 'Spot 100, rate 6%, yield 5%, exercise at 183 days or one year, expiry at two years'
    print '(a)', '    rho  side  strike    Bermudan    European     premium   paired SE  exercised'
    do j=1,2
        m%stock_rate_correlation=rho(j)
        price=hybrid_hw_bermudan_strip(side,100._dp,k,m,dates,50000,140000,120,555)
        if (any(price%status/=qf_ok)) error stop 'Bermudan simulation failed'
        do i=1,2
            print '(f7.2,2x,a,f8.0,5f12.6)', rho(j),merge('put ','call',side(i)==qf_put),k(i), &
                price(i)%price,price(i)%european,price(i)%premium,price(i)%premium_error,price(i)%early_fraction
        end do
    end do
end program hybrid_hw_bermudan_demo

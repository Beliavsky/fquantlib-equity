program test_heston_bates_exercise
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters
    use qf_heston_fd, only: heston_fd_price,heston_fd_result,cash_dividends,make_cash_dividends, &
                            exercise_schedule,make_exercise_schedule,make_business_day_exercise
    use qf_bates_fd, only: bates_fd_price,bates_jumps
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_fd, only: finite_difference_price,fd_result
    implicit none
    type(heston_parameters), parameter :: zero=heston_parameters(0._dp,0._dp,0._dp,0._dp,0._dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1.6_dp,.04_dp,0._dp,0._dp)
    type(heston_parameters), parameter :: model=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(bates_jumps), parameter :: jump=bates_jumps(.9_dp,log(.75_dp),0._dp)
    type(exercise_schedule) :: one,business,closed,dense,sparse,empty,bad_ex
    type(cash_dividends) :: cash
    type(heston_fd_result) :: euro,after,before,american,limited,without,out1,out2,refined
    type(fd_result) :: old
    integer :: status,d1,d2,friday,i
    real(dp) :: t,ex

    call make_cash_dividends([.25_dp],[15._dp],cash,status)
    if (status /= qf_ok) error stop 'cash setup'
    call make_exercise_schedule([.25_dp],one,status)
    if (status /= qf_ok) error stop 'exercise setup'
    euro=heston_fd_price(qf_call,100._dp,90._dp,.5_dp,.04_dp,0._dp,zero,dividends=cash)
    after=heston_fd_price(qf_call,100._dp,90._dp,.5_dp,.04_dp,0._dp,zero,dividends=cash,exercise=one)
    before=heston_fd_price(qf_call,100._dp,90._dp,.5_dp,.04_dp,0._dp,zero,dividends=cash, &
                           exercise=one,exercise_before_cash=.true.)
    if (any([euro%status,after%status,before%status] /= qf_ok)) error stop 'deterministic scheduled call'
    if (abs(euro%price-after%price) > 1.e-12_dp .or. abs(before%price-(100-90*exp(-.04_dp*.25_dp))) > 1.e-12_dp) &
        error stop 'deterministic pre/post exercise'
    before=heston_fd_price(qf_put,100._dp,105._dp,.5_dp,.04_dp,0._dp,zero,dividends=cash, &
                           exercise=one,exercise_before_cash=.true.)
    after=heston_fd_price(qf_put,100._dp,105._dp,.5_dp,.04_dp,0._dp,zero,dividends=cash,exercise=one)
    if (after%status /= qf_ok .or. before%status /= qf_ok .or. after%price-before%price < 1._dp) &
        error stop 'post-drop put exercise missing'
    if (abs(after%price-(120*exp(-.04_dp*.25_dp)-100)) > 1.e-11_dp) error stop 'deterministic post-drop put price'

    d1=iso_day('2025-01-02')
    d2=iso_day('2025-01-31')
    friday=iso_day('2025-01-03')
    t=actual_365_fixed(d1,d2)
    ex=3.75_dp/365
    call make_cash_dividends([ex],[15._dp],cash,status)
    call make_business_day_exercise(d1,d2,[integer::],business,status)
    if (status /= qf_ok) error stop 'business-day schedule'
    call make_business_day_exercise(d1,d2,[friday],closed,status)
    if (status /= qf_ok) error stop 'holiday schedule'
    limited=heston_fd_price(qf_call,100._dp,90._dp,t,.04_dp,0._dp,zero,dividends=cash,exercise=business)
    without=heston_fd_price(qf_call,100._dp,90._dp,t,.04_dp,0._dp,zero,dividends=cash,exercise=closed)
    american=heston_fd_price(qf_call,100._dp,90._dp,t,.04_dp,0._dp,zero,american=.true.,dividends=cash)
    if (any([limited%status,without%status,american%status] /= qf_ok)) error stop 'business-day deterministic prices'
    if (abs(limited%price-(100-90*exp(-.04_dp/365))) > 1.e-11_dp) error stop 'last exercise before weekend'
    if (without%price > 1.e-11_dp) error stop 'closed Friday exercise was incorrectly allowed'
    if (abs(american%price-(100-90*exp(-.04_dp*ex))) > 1.e-11_dp) error stop 'continuous dividend anchor'

    limited=heston_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,model,dividends=cash,exercise=business, &
                            spot_steps=320,variance_steps=80,time_steps=220)
    without=heston_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,model,dividends=cash,exercise=closed, &
                            spot_steps=320,variance_steps=80,time_steps=220)
    american=heston_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,model,.true.,320,80,220,dividends=cash)
    if (any([limited%status,without%status,american%status] /= qf_ok)) error stop 'business-day stochastic prices'
    if (limited%price < without%price+.05_dp .or. american%price < limited%price+.02_dp) &
        error stop 'stochastic business-day ordering'
    print '(a,3(f10.6,1x))', 'Heston example: American / weekday / Friday closed ',american%price,limited%price,without%price

    call make_cash_dividends([.25_dp],[8._dp],cash,status)
    euro=bates_fd_price(qf_call,100._dp,100._dp,.5_dp,.04_dp,0._dp,zero,jump,dividends=cash,spot_steps=480, &
                        variance_steps=12,time_steps=400)
    before=bates_fd_price(qf_call,100._dp,100._dp,.5_dp,.04_dp,0._dp,zero,jump,dividends=cash,spot_steps=480, &
                          variance_steps=12,time_steps=400,exercise=one,exercise_before_cash=.true.)
    after=bates_fd_price(qf_call,100._dp,100._dp,.5_dp,.04_dp,0._dp,zero,jump,dividends=cash,spot_steps=480, &
                         variance_steps=12,time_steps=400,exercise=one)
    if (any([euro%status,after%status,before%status] /= qf_ok)) error stop 'Bates exercise availability'
    if (abs(before%price-5.414920737624788_dp) > .012_dp .or. abs(after%price-3.512482217061263_dp) > .012_dp) &
        error stop 'Bates conditional Poisson pre/post benchmarks'
    if (abs(euro%price-after%price) > 1.e-10_dp) error stop 'post-only Bates call option premium'
    print '(a,2(f10.6,1x))', 'Bates cash event: scheduled before / after ',before%price,after%price

    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],sparse,status)
    call make_exercise_schedule([(i/16._dp,i=1,15)],dense,status)
    call make_cash_dividends([.25_dp,.62_dp],[3._dp,4._dp],cash,status)
    out1=heston_fd_price(qf_put,94._dp,100._dp,1._dp,.04_dp,.01_dp,constant,dividends=cash,exercise=sparse)
    out2=heston_fd_price(qf_put,94._dp,100._dp,1._dp,.04_dp,.01_dp,constant,dividends=cash,exercise=dense)
    refined=heston_fd_price(qf_put,94._dp,100._dp,1._dp,.04_dp,.01_dp,constant,dividends=cash,exercise=dense, &
                           spot_steps=288,variance_steps=84,time_steps=320)
    old=finite_difference_price(qf_put,94._dp,100._dp,1._dp,.04_dp,.01_dp,.2_dp,672,960, &
                                dividends=cash,exercise=sparse,concentrated=.true.)
    if (any([out1%status,out2%status,refined%status,old%status] /= qf_ok)) error stop 'nested exercise availability'
    if (out2%price <= out1%price .or. abs(out2%price-refined%price) > .015_dp) error stop 'exercise nesting or grid sensitivity'
    if (abs(out1%price-old%price) > .015_dp) error stop 'scheduled constant-volatility cross-check'

    call make_exercise_schedule([real(dp)::],empty,status)
    euro=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,dividends=cash)
    out1=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,dividends=cash,exercise=empty)
    if (out1%status /= qf_ok .or. euro%price /= out1%price) error stop 'Empty schedule changes European price'
    out1=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,exercise=bad_ex)
    if (out1%status /= qf_invalid .or. .not. ieee_is_nan(out1%price)) error stop 'Invalid schedule accepted'
    out1=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,american=.false.,exercise=one)
    if (out1%status /= qf_invalid) error stop 'Conflicting exercise flags accepted'
    call make_business_day_exercise(d1,friday,[integer::],one,status,include_valuation=.true.)
    if (status /= qf_ok) error stop 'Immediate business-day schedule'
    out1=heston_fd_price(qf_put,100._dp,110._dp,1._dp/365,.04_dp,0._dp,zero,exercise=one)
    euro=heston_fd_price(qf_put,100._dp,110._dp,1._dp/365,.04_dp,0._dp,zero)
    if (out1%status /= qf_ok .or. abs(out1%price-10._dp) > 1.e-12_dp .or. out1%price <= euro%price) &
        error stop 'Valuation-date exercise not honored'
    print '(a)', 'Heston and Bates scheduled exercise: same-time rules, calendar, refinement, and no-schedule regressions passed.'
end program test_heston_bates_exercise

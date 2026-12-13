program test_heston_lsm_cash
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_heston, only: heston_parameters,heston_result,heston_price
    use qf_heston_lsm, only: heston_lsm_result,heston_bermudan_mc,heston_continuation_fit, &
        fit_heston_continuation,heston_continuation,exercise_heston
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_cash, only: cash_dividends,make_cash_dividends,cash_decision_spots
    use qf_heston_fd, only: heston_fd_result,heston_fd_price
    use qf_longstaff_schwartz, only: lsm_result,lsm_bermudan_price
    implicit none
    type(heston_parameters) :: model
    type(heston_result) :: analytic,wrong
    type(heston_lsm_result) :: mc,post_mc
    type(heston_fd_result) :: grid
    type(heston_continuation_fit) :: fit
    type(exercise_schedule) :: dates
    type(cash_dividends) :: dist,bad
    type(lsm_result) :: gbm
    real(dp) :: spots(8),vv(8),cont(8),px,post,post_pay,expected,rate,t,q,s,gap,biggest,before_price
    integer :: i,status,j,side
    logical :: before

    ! Independent Riccati/Fourier continuation, evaluated through the
    ! shared event mapper. The state variance is unchanged across the drop.
    model=heston_parameters(.005_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
    call cash_decision_spots(108._dp,7._dp,.true.,px,post)
    call cash_decision_spots(108._dp,7._dp,.false.,post_pay,expected)
    if (px/=108 .or. post/=101 .or. post_pay/=101 .or. expected/=101) error stop 'cash event state'
    spots=post
    do i=1,8
        model%v0=merge(.005_dp,.14_dp,mod(i,2)==1)
        analytic=heston_price(qf_call,post,100._dp,.4_dp,.04_dp,0._dp,model)
        if (analytic%status/=qf_ok) error stop 'analytic conditional reference'
        expected=merge(4.372658_dp,9.740247_dp,mod(i,2)==1)
        if (abs(analytic%price-expected)>1.e-6_dp) error stop 'independent continuation comparison'
        cont(i)=analytic%price
        vv(i)=model%v0
    end do
    wrong=heston_price(qf_call,px,100._dp,.4_dp,.04_dp,0._dp,model)
    if (wrong%status/=qf_ok .or. abs(wrong%price-14.699121_dp)>1.e-6_dp) error stop 'wrong-spot witness'
    fit=fit_heston_continuation(spots,vv,cont)
    if (maxval(abs(heston_continuation(spots,vv,fit)-cont))>2.e-12_dp) error stop 'conditional fit'
    if (.not. exercise_heston(post,.005_dp,px-100,fit)) error stop 'pre low variance wait'
    if (exercise_heston(post,.14_dp,px-100,fit)) error stop 'pre high variance exercise'
    if (any(exercise_heston(post,vv,post_pay-100,fit))) error stop 'post wrong exercise'

    ! Stochastic paths, all absorbed by the ex-date in this seeded sample.
    call make_exercise_schedule([.2_dp,.3_dp],dates,status)
    call make_cash_dividends([.2_dp],[10000._dp],dist,status)
    model%v0=.032_dp
    do i=-1,1,2
        rate=i*.04_dp
        mc=heston_bermudan_mc(qf_put,6._dp,100._dp,.6_dp,rate,0._dp,model,dates,1024,4096,24, &
            dividends=dist,exercise_before_cash=.true.)
        post_mc=heston_bermudan_mc(qf_put,6._dp,100._dp,.6_dp,rate,0._dp,model,dates,1024,4096,24,dividends=dist)
        if (mc%estimate%status/=qf_ok .or. post_mc%estimate%status/=qf_ok) error stop 'stock absorption failed'
        expected=100*exp(-rate*merge(.3_dp,.6_dp,rate>0))
        if (abs(mc%estimate%price-expected)>1.e-12_dp .or. mc%estimate%standard_error/=0) error stop 'pre zero continuation'
        expected=100*exp(-rate*merge(.2_dp,.6_dp,rate>0))
        if (abs(post_mc%estimate%price-expected)>1.e-12_dp .or. post_mc%estimate%standard_error/=0) &
            error stop 'post zero continuation'
    end do
    mc=heston_bermudan_mc(qf_put,6._dp,100._dp,.6_dp,.04_dp,0._dp,model,pricing_paths=1024,steps=16,dividends=dist)
    if (mc%estimate%status/=qf_ok .or. abs(mc%estimate%price-100*exp(-.024_dp))>1.e-12_dp) error stop 'expiry-only cash'
    if (mc%estimate%training_paths/=0 .or. mc%estimate%early_exercise_fraction/=0) error stop 'cash forced exercise'
    mc=heston_bermudan_mc(qf_put,6._dp,100._dp,.6_dp,.04_dp,0._dp,model,dividends=bad)
    if (mc%estimate%status/=qf_invalid) error stop 'invalid cash schedule'
    call make_cash_dividends([.6_dp],[7._dp],bad,status)
    mc=heston_bermudan_mc(qf_put,6._dp,100._dp,.6_dp,.04_dp,0._dp,model,dividends=bad)
    if (mc%estimate%status/=qf_invalid) error stop 'cash at expiry accepted'

    call make_exercise_schedule([.23_dp,.50_dp,.74_dp],dates,status)
    call make_cash_dividends([.23_dp,.60_dp],[7._dp,2._dp],dist,status)
    model=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.72_dp)
    mc=heston_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.04_dp,0._dp,model,dates,4096,8192,24,14,dist,.true.)
    gbm=lsm_bermudan_price(qf_put,100._dp,100._dp,1._dp,.04_dp,0._dp,.2_dp,dates,4096,8192,14,dist,.true.)
    if (mc%estimate%status/=qf_ok .or. gbm%status/=qf_ok .or. mc%estimate%price/=gbm%price .or. &
        mc%estimate%standard_error/=gbm%standard_error) error stop 'constant-volatility cash limit'

    ! The only changed convention is the .23 same-time exercise/drop.
    model=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
    t=1
    rate=.04_dp
    q=.015_dp
    biggest=0
    do side=qf_put,qf_call,2
        s=merge(107._dp,101._dp,side==qf_call)
        before_price=0
        do j=1,2
            before=j==1
            mc=heston_bermudan_mc(side,s,100._dp,t,rate,q,model,dates,32768,131072,64,32,dist,before)
            grid=heston_fd_price(side,s,100._dp,t,rate,q,model,spot_steps=312,variance_steps=92,time_steps=512, &
                dividends=dist,exercise=dates,exercise_before_cash=before)
            if (mc%estimate%status/=qf_ok .or. grid%status/=qf_ok) error stop 'cash stochastic comparison'
            gap=mc%estimate%price-grid%price
            biggest=max(biggest,abs(gap))
            if (gap>4*mc%estimate%standard_error .or. -gap>4*mc%estimate%standard_error+.10_dp) &
                error stop 'Heston cash grid agreement'
            print '(a,i2,a,l1,3(a,f11.7))', 'side=',side,' pre=',before,' MC=',mc%estimate%price,' FD=',grid%price, &
                ' SE=',mc%estimate%standard_error
            if (before) before_price=mc%estimate%price
        end do
        if (side==qf_call .and. before_price<mc%estimate%price+.20_dp) error stop 'pre-drop call premium not detected'
    end do
    print '(a,f11.7)', 'Heston cash MC max grid gap: ',biggest
end program test_heston_lsm_cash

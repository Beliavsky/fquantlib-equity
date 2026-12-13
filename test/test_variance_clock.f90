program test_variance_clock
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_put,qf_call,black_price
    use qf_fd, only: finite_difference_price,fd_result,exercise_schedule,make_exercise_schedule
    use qf_variance_clock, only: variance_path,variance_years,make_day_variance_clock
    use qf_discount, only: forward_path
    implicit none
    type(variance_path) :: clock,normalized,one,bad,early,late
    type(forward_path) :: rates,yields
    type(exercise_schedule) :: exercise
    type(fd_result) :: a,b,c,d
    integer :: asof,expiry,holiday,rc,side
    real(dp) :: t,df,fwd,reference,rint,qint,error_eu
    real(dp), parameter :: t2=.2_dp,s=99._dp,k=100._dp,r=.07_dp,q=.02_dp,v=.27_dp,h=.08_dp
    ! Independent Gaussian integral conditional on the stock at the sole
    ! exercise time. See tools/check_variance_clock_integrals.py.
    real(dp), parameter :: early_ref=4.853701508653122_dp,late_ref=4.750265955047627_dp

    asof=iso_day('2026-07-02'); expiry=iso_day('2026-07-07'); holiday=iso_day('2026-07-03')
    t=actual_365_fixed(asof,expiry)
    call make_day_variance_clock(asof,expiry,[holiday],.25_dp,clock,rc)
    if (rc/=qf_ok) error stop 'day clock construction'
    if (size(clock%ends)/=3) error stop 'clock transitions miscounted'
    if (maxval(abs(clock%ends-[1._dp/3,10._dp/3,5._dp]/365))>1.e-15_dp) error stop 'midnight knots incorrect'
    if (abs(variance_years(clock)-2.75_dp/365)>1.e-15_dp) error stop 'closed-day variance not weighted correctly'
    call make_day_variance_clock(asof,expiry,[holiday],.25_dp,normalized,rc,keep_total=.true.)
    if (rc/=qf_ok .or. abs(variance_years(normalized)-t)>1.e-15_dp) error stop 'variance normalization'
    if (abs(normalized%weights(2)/normalized%weights(1)-.25_dp)>1.e-15_dp) error stop 'relative weight changed'

    call make_day_variance_clock(asof,expiry,[holiday],1._dp,one,rc)
    if (rc/=qf_ok .or. size(one%ends)/=1) error stop 'unit clock should coalesce'
    call make_exercise_schedule([0._dp,4._dp/365],exercise,rc)
    a=finite_difference_price(qf_put,99._dp,100._dp,t,r,q,v,256,384,exercise=exercise,concentrated=.true.)
    b=finite_difference_price(qf_put,99._dp,100._dp,t,r,q,v,256,384,exercise=exercise,concentrated=.true., &
        variance_clock=one)
    if (a%status/=qf_ok .or. b%status/=qf_ok .or. a%price/=b%price) error stop 'unit clock changed default result'
    a=finite_difference_price(qf_put,85._dp,100._dp,t,r,q,0._dp,64,64,exercise=exercise,variance_clock=clock)
    if (a%status/=qf_ok .or. abs(a%price-15)>1.e-12_dp) error stop 'clock should not change zero-vol value'
    bad%ends=[t/2,t]
    bad%weights=[1._dp,-1._dp]
    a=finite_difference_price(qf_put,99._dp,100._dp,t,r,q,v,128,128,variance_clock=bad)
    if (a%status/=qf_invalid) error stop 'negative variance permitted'

    ! Check independent rate, yield, and variance knots against closed-form
    ! European values. Discounting and forward growth remain on calendar time.
    rates%ends=[.03_dp,t2]; rates%rates=[.08_dp,.06_dp]
    yields%ends=[h,t2]; yields%rates=[.01_dp,.04_dp]
    rint=.03_dp*.08_dp+(t2-.03_dp)*.06_dp
    qint=h*.01_dp+(t2-h)*.04_dp
    df=exp(-rint); fwd=s*exp(rint-qint)
    early%ends=[h,t2]; early%weights=[1.6_dp,.6_dp]
    late%ends=[h,t2]; late%weights=[.4_dp,1.4_dp]
    error_eu=0
    do side=qf_put,qf_call,2
        reference=black_price(side,fwd,k,df,v*sqrt(t2))
        a=finite_difference_price(side,s,k,t2,r,q,v,1536,8192,american=.false.,concentrated=.true., &
            variance_clock=early,rate_path=rates,yield_path=yields)
        b=finite_difference_price(side,s,k,t2,r,q,v,1536,8192,american=.false.,concentrated=.true., &
            variance_clock=late,rate_path=rates,yield_path=yields)
        if (a%status/=qf_ok .or. b%status/=qf_ok) error stop 'European variance clock solve failed'
        error_eu=max(error_eu,abs(a%price-reference),abs(b%price-reference))
    end do
    if (error_eu>1.5e-4_dp) error stop 'European integrated variance or calendar carry error'

    call make_exercise_schedule([h],exercise,rc)
    a=finite_difference_price(qf_put,s,k,t2,r,q,v,1536,8192,exercise=exercise,concentrated=.true.,variance_clock=early)
    b=finite_difference_price(qf_put,s,k,t2,r,q,v,1536,8192,exercise=exercise,concentrated=.true.,variance_clock=late)
    c=finite_difference_price(qf_put,s,k,t2,r,q,v,1536,8192,exercise=exercise,concentrated=.true., &
        variance_clock=early,american=.true.)
    d=finite_difference_price(qf_put,s,k,t2,r,q,v,1536,8192,exercise=exercise,concentrated=.true., &
        variance_clock=late,american=.true.)
    if (any([a%status,b%status,c%status,d%status]/=qf_ok)) error stop 'piecewise variance solve failed'
    if (a%price>c%price .or. b%price>d%price) error stop 'exercise ranking violated'
    if (max(abs(a%price-early_ref),abs(b%price-late_ref))>1.5e-4_dp) error stop 'Bermudan conditional integral mismatch'
    print '(a,2(1x,es13.5))','Variance clock: max price errors vs European formula and Bermudan integral:', &
        error_eu,max(abs(a%price-early_ref),abs(b%price-late_ref))
end program

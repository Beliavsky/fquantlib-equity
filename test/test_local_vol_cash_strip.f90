program test_local_vol_cash_strip
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_fd, only: fd_result,local_vol_fd_price
    use qf_local_vol_strip, only: local_vol_strip
    use qf_local_vol_cash_demo, only: local_vol_cash_report,run_local_vol_cash_demo,cash_demo_side,cash_demo_strikes
    implicit none
    real(dp), parameter :: euro(6)=[13.3964_dp,5.8817_dp,2.2511_dp,3.1509_dp,9.7626_dp,20.2585_dp], &
        pre(6)=[18.2843_dp,7.5951_dp,2.5736_dp,3.1509_dp,9.7626_dp,20.2585_dp], &
        post(6)=[13.3964_dp,5.8817_dp,2.2511_dp,3.3429_dp,10.7042_dp,22.4709_dp], &
        maturity(6)=[10.2401_dp,3.0926_dp,.8421_dp,2.4324_dp,9.8416_dp,22.1478_dp], &
        r=.08_dp,s=100._dp,t=.75_dp,ex=.375_dp,div=10._dp, dummy(1,1)=0._dp
    type(local_vol_cash_report) :: result
    type(fd_result) :: legacy,empty,explicit,at_expiry,rows(2),multiple(2)
    type(cash_dividends) :: cash,cash_empty,two_drops
    type(exercise_schedule) :: dates
    real(dp) :: identity,k
    integer :: i,j,stat

    result=run_local_vol_cash_demo(1000,1600)
    if (result%status/=qf_ok) error stop 'local-vol cash strip failed'
    if (maxval(abs(result%european%price-euro))>.0015_dp) error stop 'European cash oracle'
    if (maxval(abs(result%pre%price-pre))>.0015_dp) error stop 'pre-drop Bermudan oracle'
    if (maxval(abs(result%post%price-post))>.0015_dp) error stop 'post-drop Bermudan oracle'
    if (maxval(abs(result%expiry_post%price-maturity))>.0015_dp) error stop 'expiry cash oracle'
    if (maxval(abs(result%american(:3)%price-pre(:3)))>.0015_dp) error stop 'American call equals pre-drop Bermudan'
    if (any(result%american(4:)%price<=result%post(4:)%price)) error stop 'American put below post-drop Bermudan'
    do i=1,size(cash_demo_side)
        j=cash_demo_side(i)
        k=cash_demo_strikes(i)
        if (abs(result%expiry_pre(i)%price-mixture(j,k))>.0015_dp) error stop 'pre-drop terminal settlement'
        identity=mixture(j,k+div)
        if (j==qf_put) identity=identity-mixture(qf_put,div)
        if (abs(result%expiry_post(i)%price-identity)>.0015_dp) error stop 'shifted strike identity'
    end do

    call make_cash_dividends([real(dp)::],[real(dp)::],cash_empty,stat)
    if (stat/=qf_ok) error stop 'empty schedule'
    call make_cash_dividends([ex],[div],cash,stat)
    if (stat/=qf_ok) error stop 'single schedule'
    call make_exercise_schedule([ex],dates,stat)
    if (stat/=qf_ok) error stop 'exercise schedule'
    legacy=local_vol_fd_price(qf_put,s,s,t,r,0._dp,constant,.22_dp,320,400,exercise=dates)
    empty=local_vol_fd_price(qf_put,s,s,t,r,0._dp,constant,.22_dp,320,400,dividends=cash_empty,exercise=dates, &
        exercise_before_cash=.true.,expiry_before_cash=.false.)
    if (legacy%status/=qf_ok .or. empty%status/=qf_ok) error stop 'no-cash statuses'
    if (empty%price/=legacy%price .or. empty%delta/=legacy%delta .or. empty%gamma/=legacy%gamma) error stop 'empty cash changed'
    legacy=local_vol_fd_price(qf_put,s,s,t,r,0._dp,constant,.22_dp,320,400,dividends=cash,exercise=dates)
    explicit=local_vol_fd_price(qf_put,s,s,t,r,0._dp,constant,.22_dp,320,400,dividends=cash,exercise=dates, &
        exercise_before_cash=.false.)
    if (legacy%status/=qf_ok .or. explicit%status/=qf_ok) error stop 'post-drop default statuses'
    if (explicit%price/=legacy%price) error stop 'default convention changed'
    at_expiry=local_vol_fd_price(qf_put,s,s,ex,r,0._dp,constant,.22_dp,320,400,american=.false.,dividends=cash)
    if (at_expiry%status/=qf_invalid) error stop 'expiry collision requires explicit convention'
    at_expiry=local_vol_fd_price(qf_put,s,s,ex,r,0._dp,constant,.22_dp,600,800,american=.false.,dividends=cash, &
        expiry_before_cash=.false.)
    identity=black_price(qf_put,s*exp(r*ex),s+div,exp(-r*ex),.22_dp*sqrt(ex)) &
        -black_price(qf_put,s*exp(r*ex),div,exp(-r*ex),.22_dp*sqrt(ex))
    if (at_expiry%status/=qf_ok .or. abs(at_expiry%price-identity)>.002_dp) error stop 'flat curve expiry collision'
    rows=local_vol_strip([qf_call],s,[85._dp,100._dp],t,r,0._dp,constant_context,dummy,.22_dp,200,200)
    if (any(rows%status/=qf_invalid)) error stop 'shape mismatch must return per-row failures'

    ! Exercise at the earlier drop and expiry after a second drop. The
    ! T=ex-date event must not erase the first jump while updating the grid.
    call make_cash_dividends([ex,t],[5._dp,8._dp],two_drops,stat)
    if (stat/=qf_ok) error stop 'two drops'
    rows=local_vol_strip([qf_call,qf_put],s,[s,s],t,r,0._dp,constant_context,dummy,.22_dp,400,600, &
        dividends=cash_empty,exercise=dates)
    multiple=local_vol_strip([qf_call,qf_put],s,[s,s],t,r,0._dp,constant_context,dummy,.22_dp,400,600, &
        dividends=two_drops,exercise=dates,exercise_before_cash=.true.,expiry_before_cash=.false.)
    if (any([rows%status,multiple%status]/=qf_ok)) error stop 'two-event status'
    if (multiple(1)%price>=rows(1)%price .or. multiple(2)%price<=rows(2)%price) error stop 'two cash drops direction'
    print '(a)','Local-volatility cash strip: quadrature, expiry identities, event order, and legacy defaults passed.'
contains
    pure real(dp) function mixture(side,strike) result(p)
        integer, intent(in) :: side
        real(dp), intent(in) :: strike
        real(dp) :: d,f
        d=exp(-r*ex)
        f=s/d
        p=.9_dp*black_price(side,f,strike,d,sqrt(.015_dp))+.1_dp*black_price(side,f,strike,d,sqrt(.095_dp))
    end function mixture

    pure real(dp) function constant(time,spot) result(v)
        real(dp), intent(in) :: time,spot
        v=.22_dp
    end function constant

    pure real(dp) function constant_context(time,spot,data) result(v)
        real(dp), intent(in) :: time,spot,data(:,:)
        v=.22_dp
    end function constant_context
end program test_local_vol_cash_strip

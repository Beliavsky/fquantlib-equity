program test_heston_hw_fd_curves
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_dates, only: iso_day
    use qf_discount
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_discount_price
    use qf_cash
    use qf_exercise
    use qf_heston_hw_fd
    implicit none
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: a,b,p,z
    type(bsm_hw_result) :: analytic
    type(discount_curve) :: rf,dq,flat_r,flat_q,wrong,extrap
    type(forward_path) :: rp,qp,malformed
    type(cash_dividends) :: div
    type(exercise_schedule) :: sched
    integer :: asof,expiry,st,j,side
    real(dp) :: parity,bond_err,strike,shift,quad_err,dt
    real(dp), parameter :: rdf=exp(-.048_dp),qdf=exp(-.017_dp)
    real(dp), parameter :: rate_change(2)=[.10108_dp,-.35255_dp]
    asof=iso_day('2026-12-08')
    expiry=asof+365
    m=heston_parameters(.04_dp,1.1_dp,.04_dp,0._dp,-.4_dp)
    hw=heston_hw_rate_parameters(.15_dp,.03_dp)
    call make_discount_curve(asof,asof+[90,180,365],exp(-[.02_dp,-.005_dp,.048_dp]),rf,st)
    if (st/=qf_ok) error stop 'signed non-flat risk curve'
    call make_discount_curve(asof,asof+[75,214,365],exp(-[.007_dp,.009_dp,.017_dp]),dq,st)
    if (st/=qf_ok) error stop 'mismatched pillar grid'
    a=heston_hw_fd_dated_price(qf_call,100._dp,100._dp,expiry,rf,dq,m,hw,-.3_dp,121,25,19,90)
    b=heston_hw_fd_dated_price(qf_put,100._dp,100._dp,expiry,rf,dq,m,hw,-.3_dp,121,25,19,90)
    analytic=bsm_hw_discount_price(qf_call,100._dp,100._dp,1._dp,rdf,qdf,bsm_hw_parameters(.2_dp,.15_dp,.03_dp,-.3_dp))
    if (any([a%status,b%status,analytic%status]/=qf_ok)) error stop 'curved European'
    parity=abs(a%price-b%price-100*(qdf-rdf))
    if (parity>.0003_dp.or.abs(a%price-analytic%price)>.012_dp) error stop 'curve parity or Gaussian price'
    z=heston_hw_fd_dated_price(qf_put,100._dp,100._dp,expiry,rf,dq,m,hw,-.3_dp,85,21,17,90, &
                                cash_days=[asof+180],cash_amounts=[1.e6_dp])
    bond_err=abs(z%price-100*rdf)
    if (z%status/=qf_ok.or.bond_err>.0005_dp.or.z%cash_events/=1) error stop 'zero-stock dated bond'
    call make_discount_curve(asof,asof+[90,365],exp(-.048_dp*[90._dp/365,1._dp]),flat_r,st)
    call make_discount_curve(asof,[expiry],[qdf],flat_q,st)
    a=heston_hw_fd_dated_price(qf_call,100._dp,100._dp,expiry,flat_r,flat_q,m,hw,-.3_dp,89,21,17,64)
    b=heston_hw_fd_price(qf_call,100._dp,100._dp,1._dp,.048_dp,.017_dp,m,hw,-.3_dp,89,21,17,64)
    if (any([a%status,b%status]/=qf_ok).or.a%time_steps/=b%time_steps.or.abs(a%price-b%price)>1.e-11_dp) &
        error stop 'flat curve collapse'
    call discount_forward_path(rf,expiry,rp,st)
    call discount_forward_path(dq,expiry,qp,st)
    dt=actual_cash_time()
    call make_cash_dividends([dt],[12._dp],div,st)
    call make_exercise_schedule([dt],sched,st)
    a=heston_hw_fd_dated_price(qf_call,100._dp,95._dp,expiry,rf,dq,m,hw,-.3_dp,87,23,17,80, &
        exercise_days=[asof+180],cash_days=[asof+180],cash_amounts=[12._dp],exercise_before_cash=.true.)
    b=heston_hw_fd_price(qf_call,100._dp,95._dp,1._dp,.1_dp,.1_dp,m,hw,-.3_dp,87,23,17,80, &
        exercise=sched,dividends=div,exercise_before_cash=.true.,rate_path=rp,yield_path=qp)
    if (any([a%status,b%status]/=qf_ok).or.a%cash_events/=1.or.a%exercise_steps/=1.or.a%price/=b%price) &
        error stop 'coincident dated vs time-based path'
    z=heston_hw_fd_dated_price(qf_call,100._dp,95._dp,expiry,rf,dq,m,hw,-.3_dp, &
        exercise_days=[asof+180],cash_days=[asof+180])
    if (z%status/=qf_invalid) error stop 'missing dividend amounts'
    z=heston_hw_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,.01_dp,m,hw,0._dp,rate_path=malformed)
    if (z%status/=qf_invalid) error stop 'unallocated path'
    call make_discount_curve(asof+1,[expiry],[qdf],wrong,st)
    z=heston_hw_fd_dated_price(qf_call,100._dp,100._dp,expiry,rf,wrong,m,hw,-.3_dp)
    if (z%status/=curve_valuation_mismatch) error stop 'as-of mismatch'
    z=heston_hw_fd_dated_price(qf_put,100._dp,105._dp,asof-1,rf,dq,m,hw,-.3_dp)
    if (z%status/=curve_before_valuation) error stop 'before asof'
    z=heston_hw_fd_dated_price(qf_put,100._dp,105._dp,asof,rf,dq,m,hw,-.3_dp)
    if (z%status/=qf_expired.or.z%price/=5) error stop 'at as-of expiry'
    z=heston_hw_fd_dated_price(qf_put,100._dp,105._dp,expiry+1,rf,dq,m,hw,-.3_dp)
    if (z%status/=curve_beyond_last_pillar) error stop 'no silent extrapolation'
    call make_discount_curve(asof,[expiry],[rdf],extrap,st,extrapolate=.true.)
    z=heston_hw_fd_dated_price(qf_call,100._dp,100._dp,expiry+1,extrap,extrap,m,hw,-.3_dp,65,19,13,48)
    if (z%status/=qf_ok) error stop 'explicit extrapolation'

    ! Existing independent Gaussian quadrature experiment: same expiry factors,
    ! but only the discount at cash changes. Not a relabelled flat-rate case.
    m=heston_parameters(.23_dp**2,1._dp,.23_dp**2,0._dp,-.3_dp)
    hw=heston_hw_rate_parameters(.25_dp,.06_dp)
    rp=forward_path([.5_dp,1._dp,3._dp],[.07_dp,.01_dp,.04_dp])
    call make_cash_dividends([.5_dp],[30._dp],div,st)
    call make_exercise_schedule([1._dp],sched,st)
    strike=100
    quad_err=0
    do j=1,2
        side=merge(qf_call,qf_put,j==1)
        a=heston_hw_fd_price(side,100._dp,strike,3._dp,.04_dp,.03_dp,m,hw,-.35_dp, &
                            145,25,25,110,exercise=sched,dividends=div,rate_path=rp)
        b=heston_hw_fd_price(side,100._dp,strike,3._dp,.04_dp,.03_dp,m,hw,-.35_dp, &
                            145,25,25,110,exercise=sched,dividends=div)
        if (any([a%status,b%status]/=qf_ok)) error stop 'cash curve fixture'
        shift=a%price-b%price
        quad_err=max(quad_err,abs(shift-rate_change(j)))
        print '(a,i2,a,f12.7)', 'Side ',side,' change with matched expiry discount ',shift
    end do
    if (quad_err>.015_dp) error stop 'curve effect vs Gaussian quadrature'
    print '(3(a,es12.5))', 'Parity gap ',parity,'; zero-spot bond gap ',bond_err,'; quadrature change gap ',quad_err
contains
    pure real(dp) function actual_cash_time()
        actual_cash_time=180._dp/365
    end function
end program

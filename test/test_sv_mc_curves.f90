program test_sv_mc_curves
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,black_price
    use qf_discount, only: forward_path,discount_curve,discount_forward_path,make_discount_curve
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_heston, only: heston_parameters,bates_jumps
    use qf_heston_mc, only: heston_european_mc,bates_european_mc,heston_mc_result
    use qf_heston_lsm, only: heston_bermudan_mc,bates_bermudan_mc,heston_lsm_result
    use qf_heston_fd, only: heston_fd_price,bates_fd_price,heston_fd_result
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    real(dp), parameter :: s=100._dp,k=100._dp,t=1._dp,r=.04_dp,q=.012_dp
    type(forward_path) :: flat_r,flat_q,shaped,carry,bad
    type(discount_curve) :: dated
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(heston_mc_result) :: euro,base
    type(heston_lsm_result) :: lsm,flat,equiv
    type(heston_fd_result) :: fd
    type(cash_dividends) :: cash
    type(exercise_schedule) :: dates
    real(dp) :: expected,rd,yd,dd
    integer :: status,asof,mid,last,i,side
    flat_r=forward_path([.3_dp,t],[r,r])
    flat_q=forward_path([.6_dp,t],[q,q])
    shaped=forward_path([.25_dp,.5_dp,t],[.12_dp,-.24_dp,.14_dp])
    carry=forward_path([.25_dp,.5_dp,t],[-.032_dp,.04_dp,.02_dp])
    model=heston_parameters(.035_dp,1.4_dp,.05_dp,.50_dp,-.65_dp)
    jump=bates_jumps(.85_dp,-.11_dp,.20_dp)
    base=bates_european_mc(qf_put,s,k,t,r,q,model,jump,8192,24,41)
    euro=bates_european_mc(qf_put,s,k,t,0._dp,0._dp,model,jump,8192,24,41,flat_r,flat_q)
    call equal_euro(base,euro)
    euro=bates_european_mc(qf_put,s,k,t,0._dp,0._dp,model,jump,8192,24,41,shaped,carry)
    if (euro%status/=qf_ok .or. abs(euro%price-base%price)>1.e-12_dp) error stop 'equal terminal integrals'
    if (euro%normalized_spot_mean/=base%normalized_spot_mean .or. euro%variance_mean/=base%variance_mean) &
        error stop 'curve changed European paths'
    bad=forward_path([.9_dp],[r])
    euro=heston_european_mc(qf_call,s,k,t,r,q,model,rate_path=bad)
    if (euro%status/=qf_invalid) error stop 'invalid forward endpoint'
    bad=forward_path([t],[.6_dp])
    euro=heston_european_mc(qf_call,s,k,t,r,q,model,yield_path=bad)
    if (euro%status/=qf_invalid) error stop 'invalid forward yield'

    ! Read actual irregular day counts; check exact Black under constant
    ! variance with shaped dated carry, not the stochastic grid approximation.
    asof=iso_day('2024-01-01')
    mid=iso_day('2024-04-01')
    last=iso_day('2025-01-01')
    dd=actual_365_fixed(asof,last)
    call make_discount_curve(asof,[mid,last],exp(-[.015_dp,.061_dp]),dated,status)
    if (status/=qf_ok) error stop 'dated fixture'
    call discount_forward_path(dated,last,shaped,status)
    if (status/=qf_ok) error stop 'dated path'
    model=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.5_dp)
    euro=heston_european_mc(qf_call,s,k,dd,r,q,model,rate_path=shaped)
    expected=black_price(qf_call,s*exp(.061_dp-q*dd),k,exp(-.061_dp),sqrt(.04_dp*dd))
    if (euro%status/=qf_ok .or. abs(euro%price-expected)>1.e-12_dp .or. euro%paths/=0) error stop 'dated Black limit'

    ! Both curves have R(1)=.04. A cash drop absorbs spot before the
    ! first decision. Under the shaped rate curve the maximal remaining
    ! discount is at the middle date, not the next date or expiry.
    shaped=forward_path([.25_dp,.5_dp,t],[.12_dp,-.24_dp,.14_dp])
    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],dates,status)
    call make_cash_dividends([.125_dp],[1.e30_dp],cash,status)
    lsm=bates_bermudan_mc(qf_put,s,k,t,r,q,model,jump,dates,4096,8192,24,31,cash,rate_path=shaped)
    flat=bates_bermudan_mc(qf_put,s,k,t,r,q,model,jump,dates,4096,8192,24,31,cash)
    if (lsm%estimate%status/=qf_ok .or. flat%estimate%status/=qf_ok) error stop 'absorbed statuses'
    if (abs(lsm%estimate%price-k*exp(.03_dp))>1.e-12_dp .or. abs(flat%estimate%price-k*exp(-.01_dp))>1.e-12_dp) &
        error stop 'discount timing on absorbed spot'
    if (lsm%estimate%standard_error/=0 .or. flat%estimate%standard_error/=0) error stop 'absorbed variance'
    print '(a,2f14.8)', 'Equal expiry discount, optimal exercise timing (flat and curved): ', &
        flat%estimate%price,lsm%estimate%price

    call make_cash_dividends([.20_dp,.5_dp],[4._dp,5._dp],cash,status)
    model=heston_parameters(.035_dp,1.4_dp,.05_dp,.50_dp,-.65_dp)
    flat=heston_bermudan_mc(qf_put,s,k,t,r,q,model,dates,4096,8192,24,31,cash,.true.)
    equiv=heston_bermudan_mc(qf_put,s,k,t,0._dp,0._dp,model,dates,4096,8192,24,31,cash,.true.,flat_r,flat_q)
    if (flat%estimate%status/=qf_ok .or. equiv%estimate%status/=qf_ok .or. &
        flat%estimate%price/=equiv%estimate%price .or. flat%estimate%standard_error/=equiv%estimate%standard_error .or. &
        flat%simulation_steps/=equiv%simulation_steps) error stop 'explicit flat curve changed scheduled output'
    ! Softer nonflat curves for the stochastic grid comparison, including
    ! a knot coincident with exercise and a cash drop.
    shaped=forward_path([.25_dp,.5_dp,t],[.075_dp,-.015_dp,.05_dp])
    carry=forward_path([.2_dp,.5_dp,t],[.025_dp,.012_dp,.016_dp])
    do i=1,2
        side=merge(qf_put,qf_call,i==1)
        if (i==1) then
            lsm=heston_bermudan_mc(side,s,k,t,r,q,model,dates,32768,98304,48,43,cash,.false.,shaped,carry)
            fd=heston_fd_price(side,s,k,t,r,q,model,exercise=dates,dividends=cash, &
                rate_path=shaped,yield_path=carry,spot_steps=220,variance_steps=70,time_steps=350)
        else
            lsm=bates_bermudan_mc(side,s,k,t,r,q,model,jump,dates,32768,98304,48,43,cash,.true.,shaped,carry)
            fd=bates_fd_price(side,s,k,t,r,q,model,jump,exercise=dates,dividends=cash,exercise_before_cash=.true., &
                rate_path=shaped,yield_path=carry,spot_steps=220,variance_steps=70,time_steps=350)
        end if
        if (lsm%estimate%status/=qf_ok .or. fd%status/=qf_ok) error stop 'curved model status'
        print '(a,i1,3f13.7)', 'Dated cash grid case ',i,fd%price,lsm%estimate%price,lsm%estimate%standard_error
        if (abs(lsm%estimate%price-fd%price)>4*lsm%estimate%standard_error+.08_dp) error stop 'curved model grid check'
    end do
    rd=sum(shaped%rates*[.25_dp,.25_dp,.5_dp])
    yd=sum(carry%rates*[.2_dp,.3_dp,.5_dp])
    euro=bates_european_mc(qf_put,s,k,t,rd,yd,model,jump,8192,24,21)
    lsm=bates_bermudan_mc(qf_put,s,k,t,0._dp,0._dp,model,jump,pricing_paths=8192,steps=24,seed=21, &
        rate_path=shaped,yield_path=carry)
    if (lsm%estimate%status/=qf_ok .or. lsm%estimate%training_paths/=0 .or. &
        abs(euro%price-lsm%estimate%price)>1.e-12_dp) error stop 'curved no-decision dispatch'
contains
    subroutine equal_euro(a,b)
        type(heston_mc_result), intent(in) :: a,b
        if (a%status/=qf_ok .or. b%status/=qf_ok .or. a%price/=b%price .or. a%standard_error/=b%standard_error .or. &
            a%normalized_spot_mean/=b%normalized_spot_mean .or. a%variance_mean/=b%variance_mean) &
            error stop 'explicit flat curve changed European output'
    end subroutine equal_euro
end program test_sv_mc_curves

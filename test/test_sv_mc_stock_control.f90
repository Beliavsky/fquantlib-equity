program test_sv_mc_stock_control
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_discount, only: forward_path
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_heston, only: heston_parameters,bates_jumps
    use qf_heston_lsm, only: heston_bermudan_mc,bates_bermudan_mc,heston_lsm_result
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(heston_lsm_result) :: raw,cv,other
    type(exercise_schedule) :: at_zero,dates
    type(cash_dividends) :: cash
    type(forward_path) :: rp,qp
    real(dp), parameter :: s=100._dp,t=1._dp,r=.04_dp
    real(dp) :: strike,q,expected
    integer :: status,i,side
    call make_exercise_schedule([0._dp],at_zero,status)
    call make_exercise_schedule([.25_dp,.50_dp,.75_dp],dates,status)
    model=heston_parameters(.035_dp,1.8_dp,.045_dp,.35_dp,-.60_dp)
    jump=bates_jumps(.85_dp,-.11_dp,.20_dp)

    ! Today or expiry, strongly negative continuous yield and tiny
    ! strike: no early exercise and every sampled payoff is affine in
    ! terminal stock. The control must reduce this sample SE to roundoff,
    ! use beta=1, and recover the known discounted mean, even with a curve.
    rp=forward_path([.25_dp,t],[.08_dp,.02_dp])
    qp=forward_path([.5_dp,t],[-.24_dp,-.16_dp])
    strike=1.e-6_dp
    expected=s*exp(.20_dp)-strike*exp(-.035_dp)
    cv=bates_bermudan_mc(qf_call,s,strike,t,r,0._dp,model,jump,at_zero,4096,8192,24,5, &
        rate_path=rp,yield_path=qp,stock_control=.true.)
    if (cv%estimate%status/=qf_ok .or. .not. cv%stock_control_used) error stop 'affine control status'
    if (abs(cv%stock_beta-1)>1.e-12_dp .or. cv%estimate%standard_error>5.e-12_dp .or. &
        abs(cv%estimate%price-expected)>1.e-11_dp .or. cv%raw_standard_error<=.1_dp) error stop 'affine control oracle'

    strike=100
    do i=1,4
        side=merge(qf_put,qf_call,mod(i,2)==1)
        q=merge(.005_dp,.095_dp,side==qf_put)
        if (i<=2) then
            raw=heston_bermudan_mc(side,s,strike,t,r,q,model,dates,8192,32768,32,20+i)
            cv=heston_bermudan_mc(side,s,strike,t,r,q,model,dates,8192,32768,32,20+i,stock_control=.true.)
        else
            raw=bates_bermudan_mc(side,s,strike,t,r,q,model,jump,dates,8192,32768,32,20+i)
            cv=bates_bermudan_mc(side,s,strike,t,r,q,model,jump,dates,8192,32768,32,20+i,stock_control=.true.)
        end if
        if (cv%estimate%status/=qf_ok .or. raw%estimate%status/=qf_ok .or. .not. cv%stock_control_used) &
            error stop 'stock-control status'
        if (raw%estimate%price/=cv%raw_price .or. raw%estimate%standard_error/=cv%raw_standard_error .or. &
            raw%estimate%early_exercise_fraction/=cv%estimate%early_exercise_fraction) error stop 'control altered held-out paths'
        if (sign(1._dp,cv%stock_beta)/=real(side,dp)) error stop 'wrong beta sign'
        if (cv%estimate%standard_error>=.88_dp*cv%raw_standard_error) error stop 'no material noise reduction'
        if (abs(cv%estimate%price-cv%raw_price)>4*cv%raw_standard_error) error stop 'price adjustment'
        print '(a,i2,5f13.7)', 'Stock control case ',i,cv%raw_price,cv%estimate%price, &
            cv%raw_standard_error,cv%estimate%standard_error,cv%stock_beta
    end do

    call make_cash_dividends([.25_dp],[2._dp],cash,status)
    cv=heston_bermudan_mc(qf_put,s,strike,t,r,.005_dp,model,dates,4096,8192,24,11,cash,stock_control=.true.)
    if (cv%estimate%status/=qf_invalid) error stop 'cash-adjusted stock mean is not known'
    call make_cash_dividends([.25_dp],[0._dp],cash,status)
    cv=heston_bermudan_mc(qf_put,s,strike,t,r,.005_dp,model,dates,4096,8192,24,11,cash,stock_control=.true.)
    if (cv%estimate%status/=qf_ok .or. .not. cv%stock_control_used) error stop 'zero cash should not disable control'
    raw=heston_bermudan_mc(qf_put,s,strike,t,r,.005_dp,model,pricing_paths=8192,steps=24,seed=11)
    cv=heston_bermudan_mc(qf_put,s,strike,t,r,.005_dp,model,pricing_paths=8192,steps=24,seed=11,stock_control=.true.)
    if (cv%estimate%status/=qf_ok .or. cv%stock_control_used .or. &
        cv%estimate%price/=raw%estimate%price) error stop 'expiry-only bypass'
    raw=bates_bermudan_mc(qf_put,120._dp,strike,t,r,.005_dp,model,jump,at_zero,4096,8192,24,35)
    cv=bates_bermudan_mc(qf_put,120._dp,strike,t,r,.005_dp,model,jump,at_zero,4096,8192,24,35,stock_control=.true.)
    other=bates_bermudan_mc(qf_put,120._dp,strike,t,r,.005_dp,model,jump,at_zero,8192,8192,24,35,stock_control=.true.)
    if (cv%estimate%status/=qf_ok .or. other%estimate%status/=qf_ok .or. &
        .not. cv%stock_control_used .or. .not. other%stock_control_used) error stop 'independent fit status'
    if (cv%raw_price/=other%raw_price .or. cv%raw_price/=raw%estimate%price .or. cv%stock_beta==other%stock_beta) &
        error stop 'training draws should change beta but not held-out paths'
end program test_sv_mc_stock_control

program test_one_cash_bid_ask
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_ill_conditioned,black_price
    use qf_cash_calibration, only: one_cash_model,cash_bid_ask_quote,one_cash_band_fit, &
        fit_one_cash_bid_ask,one_cash_european,check_one_cash_quote
    use qf_cash_calibration_demo, only: one_cash_band_demo_result,one_cash_band_roundtrip
    implicit none
    type(one_cash_band_demo_result) :: demo
    type(one_cash_model) :: m
    type(cash_bid_ask_quote) :: q(3)
    type(one_cash_band_fit) :: fit
    real(dp) :: widths(3),wide(3),f,df,expected(2)
    demo=one_cash_band_roundtrip()
    if (demo%fit%status/=qf_ok .or. .not. all(demo%fit%feasible)) error stop 'narrow interval fit'
    if (any(demo%fit%counts/=[4,8,4])) error stop 'stage sizes'
    if (demo%wide%status/=qf_ok .or. .not. all(demo%wide%feasible)) error stop 'wide interval fit'
    widths=demo%fit%vol_high-demo%fit%vol_low
    wide=demo%wide%vol_high-demo%wide%vol_low
    if (any(widths<=0) .or. any(wide<=5*widths)) error stop 'wide spreads should loosen identification'
    if (any(demo%holdout%status/=qf_ok) .or. maxval(demo%holdout%miss)>0) error stop 'holdout misses'
    if (demo%bad_holdout%miss<.12_dp) error stop 'shifted holdout not flagged'
    if (demo%conflict%status/=qf_ok .or. demo%conflict%feasible(1)) error stop 'conflict not flagged'
    if (abs(demo%conflict%widening(1)-.01_dp)>1.e-8_dp) error stop 'incorrect minimax widening'
    print '(a,3f10.6)', 'Narrow vol widths: ',widths
    print '(a,3f10.6)', 'Wide vol widths:   ',wide
    print '(a,f10.6)', 'Conflicting first-stage widening per side: ',demo%conflict%widening(1)
    print '(a,f10.6)', 'Deliberately shifted holdout miss: ',demo%bad_holdout%miss

    ! Independent Black early-band endpoints. Include a post-drop put
    ! that decreases with wing vol throughout the search due to the floor.
    m=one_cash_model(100._dp,.08_dp,.01_dp,.125_dp,.375_dp,80._dp,.14_dp,.19_dp,.65_dp,.27_dp)
    f=m%spot*exp((m%r-m%q)*m%change)
    df=exp(-m%r*m%change)
    expected=[.18_dp,.20_dp]
    q(1)=cash_bid_ask_quote(qf_call,100._dp,m%change, &
        black_price(qf_call,f,100._dp,df,expected(1)*sqrt(m%change)), &
        black_price(qf_call,f,100._dp,df,expected(2)*sqrt(m%change)))
    q(2)=cash_bid_ask_quote(qf_put,200._dp,m%ex_date, &
        one_cash_european(m,qf_put,200._dp,m%ex_date),one_cash_european(m,qf_put,200._dp,m%ex_date))
    q(3)=cash_bid_ask_quote(qf_call,30._dp,.75_dp, &
        one_cash_european(m,qf_call,30._dp,.75_dp),one_cash_european(m,qf_call,30._dp,.75_dp))
    fit=fit_one_cash_bid_ask(m,q)
    if (fit%status/=qf_ok .or. .not. all(fit%feasible)) error stop 'decreasing post-drop put'
    if (maxval(abs([fit%vol_low(1),fit%vol_high(1)]-expected))>1.e-7_dp) error stop 'wrong early endpoints'
    if (abs(fit%model%wing_vol-m%wing_vol)>1.e-6_dp) error stop 'wrong wing vol for decreasing put'
    if (abs(fit%model%post_vol-m%post_vol)>1.e-6_dp) error stop 'locked post vol'
    q(2)%strike=100
    fit=fit_one_cash_bid_ask(m,q)
    if (fit%status/=qf_ill_conditioned .or. fit%unsupported_quote/=2) error stop 'turning put not reported'
    q(1)%bid=q(1)%ask+1
    fit=fit_one_cash_bid_ask(m,q)
    if (fit%status/=qf_invalid .or. check_invalid(m,q(1))/=qf_invalid) error stop 'crossed market accepted'
contains
    pure integer function check_invalid(model,z) result(status)
        use qf_cash_calibration, only: cash_quote_check
        type(one_cash_model), intent(in) :: model
        type(cash_bid_ask_quote), intent(in) :: z
        type(cash_quote_check) :: check
        check=check_one_cash_quote(model,z)
        status=check%status
    end function check_invalid
end program

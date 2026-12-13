program hybrid_hw_curves_demo
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan_dated_strip,hybrid_hw_bermudan_result
    implicit none
    integer, parameter :: asof=740000,expiry=asof+1095,days(4)=[asof,asof+183,asof+365,expiry]
    real(dp), parameter :: tx(4)=(days-asof)/365._dp, k(2)=100._dp
    integer, parameter :: side(2)=[qf_call,qf_put]
    type(discount_curve) :: rate,dividend,shifted
    type(hybrid_hw_model) :: model
    type(hybrid_hw_bermudan_result) :: base(2),changed(2)
    integer :: a,b,c
    model%equity=heston_parameters(.23_dp**2,1._dp,.23_dp**2,0._dp,-.3_dp)
    model%rates=heston_hw_rate_parameters(.25_dp,.06_dp)
    model%stock_rate_correlation=-.35_dp
    model%risk_free=0
    model%dividend_yield=0
    model%forward_time=0
    call make_discount_curve(asof,days,exp(-.04_dp*tx),rate,a)
    call make_discount_curve(asof,days,exp(-.03_dp*tx),dividend,b)
    call make_discount_curve(asof,days,exp(-[0._dp,.035_dp,.04_dp,.12_dp]),shifted,c)
    if (any([a,b,c]/=qf_ok)) error stop 'curve construction'
    base=hybrid_hw_bermudan_dated_strip(side,100._dp,k,model,expiry,rate,dividend,[asof+365],50000,140000,48,521, &
        [asof+183],[30._dp])
    changed=hybrid_hw_bermudan_dated_strip(side,100._dp,k,model,expiry,shifted,dividend,[asof+365],50000,140000,48,521, &
        [asof+183],[30._dp])
    if (any(base%status/=qf_ok) .or. any(changed%status/=qf_ok)) error stop 'strip status'
    print '(a)', 'Same expiry and exercise discount factors; rate discount changes only at the cash date.'
    print '(a,2f13.6)', 'Flat curve, call / put:    ',base%price
    print '(a,2f13.6)', 'Shifted curve, call / put: ',changed%price
    print '(a,2f13.6)', 'Changes, call / put:       ',changed%price-base%price
end program hybrid_hw_curves_demo

program test_hybrid_hw_curves
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_discount, only: discount_curve,forward_path,make_discount_curve,curve_beyond_last_pillar,curve_valuation_mismatch
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters,heston_result,heston_hw_price
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan_strip,hybrid_hw_bermudan_dated_strip,hybrid_hw_bermudan_result
    implicit none
    integer, parameter :: side(2)=[qf_call,qf_put],asof=740000,expiry=asof+1095
    real(dp), parameter :: strike(2)=100._dp
    real(dp), parameter :: ref_eu(2,3)=reshape([3.66691577_dp,28.24702895_dp,3.76607080_dp,27.94002001_dp, &
                                               3.58133599_dp,28.51841989_dp],[2,3])
    real(dp), parameter :: ref_change(2,2)=reshape([.10108_dp,-.35255_dp,-.08722_dp,.31127_dp],[2,2])
    type(hybrid_hw_model) :: model
    type(heston_result) :: small_put
    type(cash_dividends) :: cash
    type(exercise_schedule) :: exercise,empty
    type(discount_curve) :: rd,dd,wrong
    type(forward_path) :: r,q
    type(hybrid_hw_bermudan_result) :: base(2),rate_only(2),yield_only(2),bent(2),d(2)
    real(dp) :: minus_put,base_parity
    integer :: stat
    model=hybrid_hw_model(heston_parameters(.23_dp**2,1._dp,.23_dp**2,0._dp,-.3_dp), &
        heston_hw_rate_parameters(.25_dp,.06_dp),.04_dp,.03_dp,-.35_dp,3._dp)
    call make_exercise_schedule([1._dp],exercise,stat)
    if (stat/=qf_ok) error stop 'exercise schedule'
    call make_cash_dividends([.5_dp],[30._dp],cash,stat)
    if (stat/=qf_ok) error stop 'cash schedule'
    base=hybrid_hw_bermudan_strip(side,100._dp,strike,model,exercise,50000,140000,48,521,cash)
    r=forward_path([.5_dp,1._dp,3._dp],[.07_dp,.01_dp,.04_dp])
    q=forward_path([.5_dp,1._dp,3._dp],[.056_dp,.004_dp,.03_dp])
    rate_only=hybrid_hw_bermudan_strip(side,100._dp,strike,model,exercise,50000,140000,48,521,cash,rate_path=r)
    yield_only=hybrid_hw_bermudan_strip(side,100._dp,strike,model,exercise,50000,140000,48,521,cash,yield_path=q)
    r=forward_path([.25_dp,.5_dp,1._dp,2._dp,3._dp],[.02_dp,.06_dp,.04_dp,.07_dp,.01_dp])
    q=forward_path([.25_dp,.5_dp,1._dp,2._dp,3._dp],[.008_dp,.052_dp,.03_dp,.05_dp,.01_dp])
    bent=hybrid_hw_bermudan_strip(side,100._dp,strike,model,exercise,50000,140000,48,521,cash,rate_path=r,yield_path=q)
    if (any(base%status/=qf_ok) .or. any(rate_only%status/=qf_ok) .or. &
        any(yield_only%status/=qf_ok) .or. any(bent%status/=qf_ok)) error stop 'curved strip failed'
    print '(a,2f13.6)', 'Rate-only Bermudan changes: ',rate_only%price-base%price
    print '(a,2f13.6)', 'Yield-only Bermudan changes: ',yield_only%price-base%price
    print '(a,2es13.5)', 'Matched-event Bermudan absolute errors: ',abs(bent%price-base%price)
    if (maxval(abs(bent%price-base%price))>1.e-8_dp) error stop 'matched-event Bermudan invariance'
    if (maxval(abs(bent%european-base%european))>1.e-8_dp) error stop 'matched-event European invariance'
    if (maxval(abs(rate_only%price-base%price-ref_change(:,1)))>.04_dp) error stop 'cash-date rate change'
    if (maxval(abs(yield_only%price-base%price-ref_change(:,2)))>.04_dp) error stop 'cash-date yield change'
    if (maxval(abs(base%european-ref_eu(:,1)))>.15_dp .or. maxval(abs(rate_only%european-ref_eu(:,2)))>.15_dp .or. &
        maxval(abs(yield_only%european-ref_eu(:,3)))>.15_dp) error stop 'European quadrature prices'

    ! A large drop requires the absorbing-zero correction in parity.
    call make_exercise_schedule([real(dp)::],empty,stat)
    call make_cash_dividends([.5_dp],[90._dp],cash,stat)
    d=hybrid_hw_bermudan_strip(side,100._dp,strike,model,empty,0,140000,32,321,cash,rate_path=r,yield_path=q)
    if (any(d%status/=qf_ok) .or. any(d%premium/=0)) error stop 'European cash curved'
    minus_put=d(1)%price-d(2)%price
    base_parity=100*exp(-.09_dp)-(90*exp(-.02_dp)-2.14873910_dp)*exp(-.075_dp)-100*exp(-.12_dp)
    if (abs(minus_put-base_parity)>.06_dp) error stop 'floored cash parity'

    ! Independent-rate stochastic-variance case: obtain the pre-drop
    ! put from the analytic Heston/Hull-White engine, not these paths.
    model%equity=heston_parameters(.0529_dp,1.5_dp,.04_dp,.33_dp,-.3_dp)
    model%stock_rate_correlation=0
    r=forward_path([.5_dp,1._dp,3._dp],[.07_dp,.01_dp,.04_dp])
    d=hybrid_hw_bermudan_strip(side,100._dp,strike,model,empty,0,140000,96,521,cash,rate_path=r)
    small_put=heston_hw_price(qf_put,100._dp,90._dp,.5_dp,.07_dp,.03_dp,model%equity,model%rates)
    base_parity=100*exp(-.09_dp)-(90*exp(-.035_dp)-small_put%price)*exp(-.075_dp)-100*exp(-.12_dp)
    print '(a,2f14.7)', 'Stochastic-variance cash parity, MC and analytic identity: ',d(1)%price-d(2)%price,base_parity
    if (small_put%status/=qf_ok .or. any(d%status/=qf_ok)) error stop 'stochastic cash parity status'
    if (abs(d(1)%price-d(2)%price-base_parity)>.14_dp) error stop 'stochastic cash parity'
    model%equity=heston_parameters(.23_dp**2,1._dp,.23_dp**2,0._dp,-.3_dp)
    model%stock_rate_correlation=-.35_dp

    ! Calendar entry point: it derives horizon and times, including expiry.
    call make_discount_curve(asof,[asof,expiry],exp(-[0._dp,.12_dp]),rd,stat)
    if (stat/=qf_ok) error stop 'rate curve'
    call make_discount_curve(asof,[asof,expiry],exp(-[0._dp,.09_dp]),dd,stat)
    if (stat/=qf_ok) error stop 'yield curve'
    a_flat: block
        type(hybrid_hw_bermudan_result) :: old(2)
        call make_cash_dividends([183._dp/365],[30._dp],cash,stat)
        old=hybrid_hw_bermudan_strip(side,100._dp,strike,model,exercise,1500,6000,32,341,cash)
        d=hybrid_hw_bermudan_dated_strip(side,100._dp,strike,model,expiry,rd,dd,[asof+365],1500,6000,32,341, &
            [asof+183],[30._dp])
        if (any(d%status/=qf_ok) .or. maxval(abs(d%price-old%price))>1.e-10_dp) error stop 'dated flat limit'
    end block a_flat
    a_curved: block
        type(hybrid_hw_bermudan_result) :: fractional(2)
        real(dp), parameter :: dx=183._dp/365
        call make_discount_curve(asof,[asof,asof+183,asof+365,expiry],exp(-[0._dp,.035_dp,.04_dp,.12_dp]),rd,stat)
        if (stat/=qf_ok) error stop 'nonflat dated rate'
        r=forward_path([dx,1._dp,3._dp],[.035_dp/dx,.005_dp/(1-dx),.04_dp])
        fractional=hybrid_hw_bermudan_strip(side,100._dp,strike,model,exercise,1500,6000,32,341,cash,rate_path=r)
        d=hybrid_hw_bermudan_dated_strip(side,100._dp,strike,model,expiry,rd,dd,[asof+365],1500,6000,32,341, &
            [asof+183],[30._dp])
        if (any(d%status/=qf_ok) .or. maxval(abs(d%price-fractional%price))>1.e-10_dp) &
            error stop 'dated nonflat equivalence'
    end block a_curved
    call make_discount_curve(asof+1,[asof+1,expiry],exp(-[0._dp,.09_dp]),wrong,stat)
    d=hybrid_hw_bermudan_dated_strip(side,100._dp,strike,model,expiry,rd,wrong,[asof+365],1500,6000,32,341)
    if (any(d%status/=curve_valuation_mismatch)) error stop 'mismatched as-of dates'
    d=hybrid_hw_bermudan_dated_strip(side,100._dp,strike,model,expiry+1,rd,dd,[asof+365],1500,6000,32,341)
    if (any(d%status/=curve_beyond_last_pillar)) error stop 'curve beyond last pillar'
end program test_hybrid_hw_curves

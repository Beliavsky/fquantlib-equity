program test_cir_equity_term
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cir_equity, only: cir_parameters,cir_equity_market,cir_equity_result,cir_equity_price,cir_equity_term_price, &
                             make_cir_equity_market,make_exercise_schedule,exercise_schedule,cir_bond_discount
    implicit none
    type(cir_equity_market) :: a,b,flat
    type(cir_parameters) :: p
    type(cir_equity_result) :: x(2),y
    type(exercise_schedule) :: day
    real(dp), parameter :: spot=100._dp
    integer :: st

    call make_cir_equity_market([1._dp,1._dp],[.01_dp,.04_dp],[.16_dp,.32_dp],a,st)
    if (st/=qf_invalid) error stop 'duplicate market date'
    p=cir_parameters(.03_dp,1.1_dp,.055_dp,.16_dp,0._dp)
    y=cir_equity_term_price(qf_call,spot,spot,1._dp,p,a)
    if (y%status/=qf_invalid) error stop 'uninitialized market'

    call make_cir_equity_market([1._dp,2._dp],[.015_dp,.055_dp],[.16_dp,.32_dp],a,st)
    if (st/=qf_ok) error stop 'market A'
    call make_cir_equity_market([1._dp,2._dp],[.055_dp,.015_dp],[.32_dp,.16_dp],b,st)
    if (st/=qf_ok) error stop 'market B'
    call make_cir_equity_market([1._dp],[.015_dp],[.16_dp],flat,st)
    if (st/=qf_ok) error stop 'flat market'
    y=cir_equity_term_price(qf_call,spot,spot,2.000001_dp,p,a)
    if (y%status/=qf_invalid) error stop 'unexpected extrapolation'

    x=cir_equity_term_price([qf_call,qf_put],spot,spot,2._dp,p,a)
    if (any(x%status/=qf_ok).or..not.all(ieee_is_finite(x%theta))) error stop 'term strip and theta'
    y=cir_equity_term_price(qf_call,spot,spot,2._dp,p,b)
    if (y%status/=qf_ok.or.abs(y%price-x(1)%price)>.004_dp) error stop 'independent rate variance additivity'
    if (abs(y%theta-x(1)%theta)<.5_dp) error stop 'theta must use near-term yield and volatility'
    x(1)=cir_equity_term_price(qf_call,spot,spot,1._dp,p,a)
    x(2)=cir_equity_term_price(qf_call,spot,spot,1._dp,p,flat)
    y=cir_equity_price(qf_call,spot,spot,1._dp,.015_dp,.16_dp,p)
    if (any(x%status/=qf_ok).or.y%status/=qf_ok) error stop 'exact final market knot status'
    if (maxval(abs(x%price-y%price))>1.e-11_dp) error stop 'next regime incorrectly used at expiry'
    if (maxval(abs(x%theta-y%theta))>1.e-8_dp) error stop 'flat theta mismatch'

    call make_exercise_schedule([1._dp],day,st)
    if (st/=qf_ok) error stop 'Bermudan date'
    x(1)=cir_equity_term_price(qf_put,spot,spot,2._dp,p,a,exercise=day)
    x(2)=cir_equity_term_price(qf_put,spot,spot,2._dp,p,b,exercise=day)
    if (any(x%status/=qf_ok).or.abs(x(1)%price-x(2)%price)<.08_dp) error stop 'Bermudan term order'
    print '(a,2f10.5)', 'Bermudan put, late versus early high carry and vol: ',x%price
    p%rho=.6_dp
    x=cir_equity_term_price([qf_call,qf_put],spot,spot,2._dp,p,a)
    if (any(x%status/=qf_ok)) error stop 'signed correlation term status'
    if (abs(x(1)%price-x(2)%price-spot*(exp(-.07_dp)-cir_bond_discount(2._dp,p)))>.004_dp) &
        error stop 'term CIR put-call parity with signed correlation'
    p%rho=-.6_dp
    y=cir_equity_term_price(qf_call,spot,spot,2._dp,p,a)
    if (y%status/=qf_ok.or.x(1)%price-y%price<.2_dp) error stop 'term signed correlation effect'
end program

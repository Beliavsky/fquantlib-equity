program test_cir_equity
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired,black_price
    use qf_cir_equity, only: cir_parameters,cir_equity_result,cir_equity_price,cir_bond_discount, &
                             cash_dividends,make_cash_dividends,exercise_schedule,make_exercise_schedule
    implicit none
    type(cir_parameters) :: p
    type(cir_equity_result) :: a,b,c
    type(exercise_schedule) :: event
    type(cash_dividends) :: cash
    real(dp), parameter :: t=2._dp,q=.025_dp,vol=.22_dp
    real(dp) :: df
    integer :: st
    p=cir_parameters(.03_dp,1.1_dp,.055_dp,.16_dp,0._dp)
    df=cir_bond_discount(t,p)
    if (abs(df-.914452651604875_dp)>1.e-13_dp) error stop 'CIR zero coupon'
    a=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p)
    b=cir_equity_price(qf_put,100._dp,100._dp,t,q,vol,p)
    if (a%status/=qf_ok.or.b%status/=qf_ok) error stop 'stochastic CIR status'
    if (abs(a%price-b%price-100*(exp(-q*t)-df))>.002_dp) error stop 'CIR put-call parity'
    if (a%delta<.35_dp.or.a%delta>.80_dp.or.a%gamma<=0) error stop 'CIR Greeks'
    a=cir_equity_price(qf_call,100._dp,90._dp,0._dp,q,vol,p)
    if (a%status/=qf_expired.or.a%price/=10) error stop 'expired option'
    p%rho=.6_dp
    a=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p)
    p%rho=-.6_dp
    b=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.a%price-b%price<.2_dp) error stop 'signed CIR rate correlation'

    p%rate_vol=0
    df=cir_bond_discount(t,p)
    a=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p)
    if (a%status/=qf_ok.or.a%steps/=0) error stop 'deterministic CIR status'
    if (abs(a%price-black_price(qf_call,100*exp(-q*t)/df,100._dp,df,vol*sqrt(t)))>1.e-12_dp) &
        error stop 'deterministic CIR exact Black limit'
    call make_exercise_schedule([1._dp],event,st)
    if (st/=qf_ok) error stop 'exercise fixture'
    call make_cash_dividends([1._dp],[10._dp],cash,st)
    if (st/=qf_ok) error stop 'cash fixture'
    a=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p,exercise=event,dividends=cash,before_cash=.true.)
    b=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p,exercise=event,dividends=cash,before_cash=.false.)
    c=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p,dividends=cash)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.c%status/=qf_ok) error stop 'cash CIR status'
    if (abs(a%price-10.354300108_dp)>.012_dp.or.abs(b%price-8.939745488_dp)>.012_dp) error stop 'cash quadrature'
    if (.not.(a%price>b%price.and.b%price>=c%price)) error stop 'coincident early exercise ordering'
    a=cir_equity_price(qf_call,100._dp,100._dp,t,q,vol,p,american=.true.,exercise=event)
    if (a%status/=qf_invalid) error stop 'ambiguous exercise mode'
    p=cir_parameters(0._dp,1._dp,0._dp,0._dp,0._dp)
    call make_cash_dividends([1._dp],[120._dp],cash,st)
    if (st/=qf_ok) error stop 'cash floor fixture'
    a=cir_equity_price(qf_call,100._dp,90._dp,t,0._dp,0._dp,p,exercise=event,dividends=cash)
    b=cir_equity_price(qf_call,100._dp,90._dp,t,0._dp,0._dp,p,exercise=event,dividends=cash,before_cash=.false.)
    c=cir_equity_price(qf_put,100._dp,90._dp,t,0._dp,0._dp,p,exercise=event,dividends=cash,before_cash=.false.)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.c%status/=qf_ok) error stop 'cash floor status'
    if (abs(a%price-10)>1.e-10_dp.or.abs(b%price)>1.e-10_dp.or.abs(c%price-90)>1.e-10_dp) &
        error stop 'cash jump to absorbing zero'
end program

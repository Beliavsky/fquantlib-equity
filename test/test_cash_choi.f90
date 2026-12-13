program test_cash_choi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_put,qf_call,black_price
    use qf_cash_choi
    implicit none
    type(choi_cash_schedule) :: ch,merged
    type(choi_cash_result) :: a(2),b,ref
    real(dp),parameter :: r=.03_dp,q=.01_dp,v=.24_dp,s=100._dp,k=100._dp,t=1._dp
    real(dp) :: d,par
    d=182._dp/365
    ch=prepare_choi_cash(t,r,q,v,[d],[8._dp])
    a=cash_dividend_choi_price(ch,[qf_call,qf_put],s,k)
    if (any(a%status/=qf_ok)) error stop 'One intermediate cash flow'
    if (abs(a(1)%price-6.723898143735201_dp)>1.e-9_dp) error stop 'QuantLib one cash benchmark'
    par=s*exp(-q*t)-k*exp(-r*t)-8*exp(-(r-q)*d-q*t)
    if (abs(a(1)%price-a(2)%price-par)>3.e-13_dp) error stop 'Native put-call parity'
    b=cash_dividend_choi_price(ch,qf_call,s,k,escrowed=.true.)
    if (abs(b%price-6.349501817109512_dp)>1.e-10_dp) error stop 'Escrow reference'
    ch=prepare_choi_cash(t,r,q,v,[91._dp/365,274._dp/365],[4._dp,7._dp])
    b=cash_dividend_choi_price(ch,qf_put,s,k)
    if (b%status/=qf_ok.or.abs(b%price-14.491633724294392_dp)>1.e-9_dp) error stop 'QuantLib two cash reference'
    merged=prepare_choi_cash(t,r,q,v,[274._dp/365,91._dp/365,274._dp/365,2._dp],[3._dp,4._dp,4._dp,99._dp])
    ref=cash_dividend_choi_price(merged,qf_put,s,k)
    if (ref%status/=qf_ok.or.abs(ref%price-b%price)>1.e-12_dp) error stop 'Sort, consolidate, ignore later cash'
    ch=prepare_choi_cash(t,r,q,v,[t],[8._dp])
    b=cash_dividend_choi_price(ch,qf_call,s,k)
    if (b%status/=qf_ok.or.abs(b%price-black_price(qf_call,s*exp((r-q)*t),k+8,exp(-r*t),v))>1.e-12_dp) &
        error stop 'Expiry-day cash means payoff after cash'
    ch=prepare_choi_cash(t,r,q,v,[0._dp],[8._dp])
    b=cash_dividend_choi_price(ch,qf_call,s,k)
    if (b%status/=qf_ok.or.abs(b%price-black_price(qf_call,(s-8)*exp((r-q)*t),k,exp(-r*t),v))>1.e-12_dp) &
        error stop 'Same-day cash is taken immediately'
    b=cash_dividend_choi_price(ch,qf_call,s,0._dp)
    if (b%status/=qf_ok.or.abs(b%price-(s-8)*exp(-q*t))>1.e-12_dp) error stop 'Zero strike no stochastic cash'
    ch=prepare_choi_cash(t,r,q,0._dp,[.2_dp,.8_dp],[12._dp,4._dp])
    b=cash_dividend_choi_price(ch,qf_put,s,k)
    if (b%status/=qf_ok.or.b%nodes/=0.or..not.ieee_is_finite(b%price)) error stop 'Deterministic limit'
    ch=prepare_choi_cash(t,r,q,v,[.5_dp],[-2._dp])
    b=cash_dividend_choi_price(ch,qf_put,s,k)
    if (b%status/=qf_invalid) error stop 'Negative dividend is outside scope'
    print '(a)','Choi cash dividends: one/two cash, escrow, parity, sorted cash, ex-date limits passed.'
end program

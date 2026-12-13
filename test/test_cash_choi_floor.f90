program test_cash_choi_floor
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_put,qf_call
    use qf_cash_choi
    implicit none
    real(dp), parameter :: s=100._dp,r=.04_dp,q=.02_dp,v=.35_dp
    real(dp), parameter :: ts(*)=[.25_dp,.50_dp],ds(*)=[65._dp,45._dp]
    real(dp), parameter :: ks(*)=[.000001_dp,.01_dp,1._dp,20._dp,60._dp,120._dp]
    real(dp) :: adjusted
    type(choi_cash_schedule) :: a,b,c,d
    type(choi_cash_floor_cache) :: cache
    type(choi_cash_result) :: tail,tail2,ref,x,y,strip(size(ks)),calls(size(ks)),signed(size(ks))
    a=prepare_choi_cash(.5_dp,r,q,v,ts,ds)
    b=prepare_choi_cash(1._dp,r,q,v,ts,ds)
    c=prepare_choi_cash(1.5_dp,r,q,v,ts,ds)
    cache=prepare_choi_cash_floor(b,s)
    tail=choi_cash_floor_correction(b,s)
    tail2=choi_cash_floor_correction(a,s,cache=cache)
    ref=choi_cash_floor_correction(c,s,cache=cache)
    if (any([tail%status,tail2%status,ref%status]/=qf_ok)) error stop 'Correction status'
    if (tail%nodes<=0.or.tail2%nodes/=0.or.ref%nodes/=0) error stop 'Reused anchor eliminates integration'
    if (abs(tail%price-13.057898002137_dp)>2.e-7_dp) error stop 'Risk-neutral two-cash correction'
    if (abs(tail2%price*exp(-.5_dp*q)-tail%price)>1.e-13_dp) error stop 'Post-dividend expiry correction'
    if (abs(tail%price*exp(-.5_dp*q)-ref%price)>1.e-13_dp) error stop 'Yield scaling across expiries'
    d=prepare_choi_cash(.49_dp,r,q,v,ts,ds)
    x=choi_cash_floor_correction(d,s,cache=cache)
    if (x%status/=qf_invalid) error stop 'Cash inclusion matters'
    x=choi_cash_floor_correction(b,s+1,cache=cache)
    if (x%status/=qf_invalid) error stop 'Spot matters'
    x=choi_cash_floor_correction(b,s,effort=20._dp,cache=cache)
    if (x%status/=qf_invalid) error stop 'Numerical controls matter'
    strip=cash_dividend_choi_price(b,qf_put,s,ks,zero_floor=.true.,floor_cache=cache)
    calls=cash_dividend_choi_price(b,qf_call,s,ks,zero_floor=.true.,floor_cache=cache)
    signed=cash_dividend_choi_price(b,qf_call,s,ks)
    if (any(strip%status/=qf_ok).or.any(calls%status/=qf_ok)) error stop 'Strip convergence'
    if (any(calls%price/=signed%price)) error stop 'Calls must be bit-identical'
    if (any(strip%price<0).or.any(strip%price>ks*exp(-r))) error stop 'Put bounds'
    if (any(strip(2:)%price<strip(:size(ks)-1)%price)) error stop 'Put strike monotonicity'
    adjusted=s*exp(-q)-sum(ds*exp(-(r-q)*ts-q))+tail%price
    if (maxval(abs(calls%price-strip%price+ks*exp(-r)-adjusted))>3.e-13_dp) error stop 'Adjusted parity'
    x=cash_dividend_choi_price(b,qf_put,s,ks(5),zero_floor=.true.)
    if (x%status/=qf_ok.or.x%price/=strip(5)%price.or.x%nodes<=strip(5)%nodes) error stop 'Cached put'
    print '(a,i0,a,i0)','Six puts: quadrature nodes ',sum(strip%nodes)+size(ks)*tail%nodes, &
        ' independently; ',sum(strip%nodes)+tail%nodes
    x=cash_dividend_choi_price(b,qf_put,s,1.e-15_dp,zero_floor=.true.)
    if (x%status/=qf_no_convergence) error stop 'Guard subtractive cancellation'
    x=cash_dividend_choi_price(b,qf_put,s,0._dp,budget=1,zero_floor=.true.)
    if (x%status/=qf_ok.or.x%price/=0.or.x%nodes/=0) error stop 'Zero-strike floored put'
    x=cash_dividend_choi_price(b,qf_put,s,s,escrowed=.true.,zero_floor=.true.)
    if (x%status/=qf_invalid) error stop 'Escrow is not spot plus a floor'
    a=prepare_choi_cash(1._dp,r,q,v,[0._dp,.5_dp],[110._dp,4._dp])
    x=cash_dividend_choi_price(a,qf_put,s,60._dp,zero_floor=.true.)
    if (x%status/=qf_ok.or.x%price/=60*exp(-r)) error stop 'Time-zero absorbing state'
    a=prepare_choi_cash(1._dp,r,q,0._dp,ts,ds)
    x=cash_dividend_choi_price(a,qf_put,s,60._dp,zero_floor=.true.)
    if (x%status/=qf_ok.or.x%price/=60*exp(-r)) error stop 'Deterministic floor'
    a=prepare_choi_cash(1._dp,r,q,v,[2._dp],[110._dp])
    x=cash_dividend_choi_price(a,qf_put,s,60._dp,zero_floor=.true.)
    y=cash_dividend_choi_price(a,qf_put,s,60._dp)
    if (x%status/=qf_ok.or.x%price/=y%price) error stop 'No in-life cash'
    print '(a)','Choi stock floor: scalar, strip, shared expiry anchor, parity and edge cases passed.'
end program

program test_tree_tian
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_tree
    implicit none
    real(dp),parameter :: s=100._dp,t=1._dp,r=.06_dp,q=.015_dp,v=.25_dp
    real(dp) :: ks(137),parity,p,up,down,expected,estimated
    integer :: sides(137),i,scheme,sel(4)
    type(tree_result) :: a(137),b(137),one,pair(2),odd
    ks=[(65._dp+mod(19*i,80),i=1,size(ks))]
    sides=[(merge(qf_call,qf_put,mod(i,3)==0),i=1,size(ks))]
    ks(2)=ieee_value(0._dp,ieee_quiet_nan)
    ks(64)=-1._dp
    sides(129)=0
    do scheme=tree_crr,tree_tian
        a=binomial_strip(sides,s,ks,t,r,q,v,66,.true.,scheme)
        b=binomial_price(sides,s,ks,t,r,q,v,66,.true.,scheme)
        if (any(a%status/=b%status).or.any(a%exercise_now.neqv.b%exercise_now)) error stop 'Strip statuses differ'
        do i=1,size(ks)
            if (a(i)%status/=qf_ok) cycle
            if (abs(a(i)%price-b(i)%price)>2.e-11_dp) error stop 'Strip price differs from scalar'
        end do
        if (any(a([2,64,129])%status/=qf_invalid)) error stop 'Isolate invalid rows across tiles'
    end do
    sel=[100,99,1,3]
    a(:4)=binomial_strip(sides(sel),s,ks(sel),t,r,q,v,66,.false.,tree_tian)
    b(:4)=binomial_price(sides(sel),s,ks(sel),t,r,q,v,66,.false.,tree_tian)
    if (any(a(:4)%status/=qf_ok).or.maxval(abs(a(:4)%price-b(:4)%price))>2.e-11_dp) error stop 'European strip'
    pair=binomial_strip([qf_put,qf_call],s,[105._dp,105._dp],t,r,q,v,128,.false.,tree_tian)
    parity=s*exp(-q*t)-105*exp(-r*t)
    if (any(pair%status/=qf_ok)) error stop 'European Tian strip status'
    if (abs(pair(2)%price-pair(1)%price-parity)>7.e-11_dp) error stop 'Tian risk-neutral parity'
    one=binomial_price(qf_put,s,105._dp,t,r,q,v,129,.true.,tree_tian)
    if (one%status/=qf_ok.or.abs(one%price-10.743530955804232_dp)>2.e-9_dp) error stop 'QuantLib Tian put'
    odd=binomial_price(qf_put,s,105._dp,t,r,q,v,128,.true.,tree_tian)
    if (odd%status/=qf_ok.or.odd%price==one%price) error stop 'Tian does not promote even steps'
    one=binomial_price(qf_call,s,95._dp,t,.03_dp,.07_dp,v,65,.true.,tree_tian)
    if (one%status/=qf_ok.or.abs(one%price-10.465264463528705_dp)>2.e-9_dp) error stop 'QuantLib Tian call'
    pair=binomial_strip([qf_put,qf_call],s,[105._dp,105._dp],t,r,q,1.e-9_dp,128,.false.,tree_tian)
    if (any(pair%status/=qf_ok)) error stop 'Stable exponential differences in tiny-variance limit'
    if (abs(pair(2)%price-pair(1)%price-parity)>7.e-11_dp) error stop 'Tiny-variance parity'
    pair=binomial_strip([qf_put],s,[105._dp,105._dp],t,r,q,v,128,scheme=tree_tian)
    if (any(pair%status/=qf_invalid)) error stop 'Require matching side and strike arrays'
    ! Recover the one-step distribution from two calls between its two nodes.
    pair=binomial_strip([qf_call,qf_call],s,[95._dp,105._dp],t,r,q,v,1,.false.,tree_tian)
    if (any(pair%status/=qf_ok)) error stop 'One-step moment witness'
    p=(pair(1)%price-pair(2)%price)*exp(r*t)/10
    up=95+pair(1)%price*exp(r*t)/p
    down=(s*exp((r-q)*t)-p*up)/(1-p)
    if (down>=95.or.up<=105) error stop 'Witness strikes must be between nodes'
    do i=1,3
        expected=s**i*exp((i*(r-q)+.5_dp*i*(i-1)*v*v)*t)
        estimated=p*up**i+(1-p)*down**i
        if (abs(estimated/expected-1)>2.e-13_dp) error stop 'Match the first three raw stock moments'
    end do
    print '(a)','Tian and shared strips: QuantLib, parity, even grid, multiple tiles and invalid rows passed.'
end program

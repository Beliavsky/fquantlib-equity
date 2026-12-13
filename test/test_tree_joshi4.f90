program test_tree_joshi4
    use qf_equity, only: dp,qf_put,qf_call,qf_ok,qf_invalid,bsm_price_greeks,bsm_result
    use qf_tree
    implicit none
    real(dp), parameter :: s=100._dp,k=105._dp,t=1._dp,r=.06_dp,q=.015_dp,vol=.25_dp
    type(tree_result) :: a,b,pair(2)
    type(tree_refinement) :: ref
    type(bsm_result) :: bs

    a=binomial_price(qf_put,s,k,t,r,q,vol,129,.true.,tree_joshi4)
    if (a%status/=qf_ok.or.abs(a%price-10.73804606328676_dp)>2.e-9_dp) error stop 'QuantLib Joshi4 American put'
    b=binomial_price(qf_put,s,k,t,r,q,vol,128,.true.,tree_joshi4)
    if (b%status/=qf_ok.or.b%price/=a%price) error stop 'Even request uses next odd grid throughout'
    ref=refine_binomial(qf_put,s,k,t,r,q,vol,128,.true.,tree_joshi4)
    b=binomial_price(qf_put,s,k,t,r,q,vol,259,.true.,tree_joshi4)
    if (ref%coarse%price/=a%price.or.ref%fine%price/=b%price) error stop 'Odd-grid refinement'
    b=binomial_price(qf_call,s,95._dp,t,.03_dp,.07_dp,.25_dp,65,.true.,tree_joshi4)
    if (b%status/=qf_ok.or.abs(b%price-10.438153829364893_dp)>2.e-9_dp) error stop 'QuantLib Joshi4 American call'
    pair=binomial_price([qf_call,qf_put],s,k,t,r,q,vol,129,.false.,tree_joshi4)
    if (any(pair%status/=qf_ok)) error stop 'Elemental European pricing'
    if (abs(pair(1)%price-pair(2)%price-s*exp(-q*t)+k*exp(-r*t))>1.e-10_dp) error stop 'Put-call parity'
    bs=bsm_price_greeks(qf_put,s,k,t,r,q,vol)
    if (abs(pair(2)%price-bs%price)>1.e-6_dp) error stop 'European Black-Scholes price'
    b=binomial_price(qf_call,s,300._dp,.1_dp,0._dp,0._dp,.10_dp,3,.false.,tree_joshi4)
    if (b%status/=tree_bad_probability) error stop 'Coarse extreme wing must fail, not clip or silently fall back'
    b=binomial_price(qf_put,s,k,t,r,q,vol,1,.true.,tree_joshi4)
    if (b%status/=qf_invalid) error stop 'Joshi4 needs at least three normalized steps'
    b=binomial_price(qf_put,s,k,t,r,q,0._dp,3,.true.,tree_joshi4)
    if (b%status/=qf_ok.or.b%price/=k-s) error stop 'Deterministic American exercise'
    print '(a)','Joshi4: parity, price fixtures, exercise, odd-grid convergence and invalid wing passed.'
end program

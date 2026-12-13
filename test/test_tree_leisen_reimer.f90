program test_tree_leisen_reimer
    use qf_equity, only: dp,qf_put,qf_call,qf_ok,qf_invalid,bsm_price_greeks,bsm_result
    use qf_tree
    implicit none
    real(dp),parameter :: s=100._dp,k=105._dp,t=1._dp,r=.06_dp,q=.015_dp,vol=.25_dp
    real(dp) :: parity
    type(tree_result) :: pair(2),even,odd,put_,def,crr
    type(bsm_result) :: bs
    type(tree_refinement) :: ref
    pair=binomial_price([qf_call,qf_put],s,k,t,r,q,vol,129,.false.,tree_leisen_reimer)
    if (any(pair%status/=qf_ok)) error stop 'Leisen-Reimer vector result'
    parity=s*exp(-q*t)-k*exp(-r*t)
    if (abs(pair(1)%price-pair(2)%price-parity)>5.e-11_dp) error stop 'Risk-neutral put-call parity'
    bs=bsm_price_greeks(qf_put,s,k,t,r,q,vol)
    if (abs(pair(2)%price-bs%price)>1.e-4_dp) error stop 'European analytic check'
    odd=binomial_price(qf_put,s,k,t,r,q,vol,129,.true.,tree_leisen_reimer)
    even=binomial_price(qf_put,s,k,t,r,q,vol,128,.true.,tree_leisen_reimer)
    if (odd%status/=qf_ok.or.even%status/=qf_ok) error stop 'Odd-grid status'
    if (odd%price/=even%price.or.odd%price<pair(2)%price) error stop 'Odd grid and exercise premium'
    ref=refine_binomial(qf_put,s,k,t,r,q,vol,128,.true.,tree_leisen_reimer)
    put_=binomial_price(qf_put,s,k,t,r,q,vol,259,.true.,tree_leisen_reimer)
    if (ref%coarse%price/=odd%price.or.ref%fine%price/=put_%price) error stop 'Refinement promotes the base grid'
    put_=binomial_price(qf_put,50._dp,k,t,r,q,vol,129,.true.,tree_leisen_reimer)
    if (put_%status/=qf_ok.or.put_%price/=55._dp.or..not.put_%exercise_now) error stop 'Exercise at spot'
    put_=binomial_price(qf_put,s,k,t,r,q,0._dp,129,.true.,tree_leisen_reimer)
    if (put_%status/=qf_ok.or.put_%price<k-s) error stop 'Deterministic limit'
    put_=binomial_price(qf_put,s,k,t,r,q,vol,tree_max_steps,.true.,tree_leisen_reimer)
    if (put_%status/=qf_invalid) error stop 'Odd step cap'
    put_=binomial_price(qf_put,s,k,t,r,q,1.e-20_dp,129,.true.,tree_leisen_reimer)
    if (put_%status/=tree_resolution) error stop 'Subresolution variance'
    def=binomial_price(qf_put,s,k,t,r,q,vol,128)
    crr=binomial_price(qf_put,s,k,t,r,q,vol,128,scheme=tree_crr)
    if (def%status/=qf_ok.or.def%price/=crr%price) error stop 'Default is still CRR'
    print '(a)','Leisen-Reimer: parity, Black-Scholes, grid promotion, American exercise and edge cases passed.'
end program

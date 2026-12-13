program test_bates_double_exp
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_expired,qf_no_convergence,qf_call,qf_put
    use qf_heston, only: heston_price
    use qf_bates, only: heston_parameters,heston_result,bates_double_exp_jumps, &
                         bates_double_exp_price,bates_double_exp_price_strip
    implicit none
    real(dp), parameter :: s=100._dp,t=.2_dp,r=.04_dp,q=.01_dp
    real(dp), parameter :: strike(6)=[75._dp,100._dp,125._dp,75._dp,100._dp,125._dp]
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(heston_parameters) :: h
    type(bates_double_exp_jumps) :: j
    type(heston_result) :: prices(6),scalar(6),base(6),bad
    integer(int64) :: evaluations
    integer :: falls
    h=heston_parameters(.04_dp,1.6_dp,.035_dp,.42_dp,-.55_dp)
    j=bates_double_exp_jumps(1.6_dp,.08_dp,.23_dp,.25_dp)
    scalar=bates_double_exp_price(side,s,strike,t,r,q,h,j)
    call bates_double_exp_price_strip(side,s,strike,t,r,q,h,j,prices,evaluations,falls)
    if (any(prices%status/=qf_ok).or.any(scalar%status/=qf_ok)) error stop 'pricing status'
    if (maxval(abs(scalar%price-prices%price))>3.e-8_dp) error stop 'strip vs scalar'
    if (evaluations>=sum(int(scalar%evaluations,int64)).or.falls/=0) error stop 'strip did not share the transform'
    if (maxval(abs(prices(:3)%price-prices(4:)%price-s*exp(-q*t)+strike(:3)*exp(-r*t)))>1.e-11_dp) &
        error stop 'put call parity'
    call bates_double_exp_price_strip(side,s,strike,t,r,q,h,j,prices,evaluations,falls,fast_quadrature=.true.)
    if (any(prices%status/=qf_ok).or.maxval(abs(scalar%price-prices%price))>3.e-8_dp) error stop 'fast quadrature'
    j%intensity=0
    base=heston_price(side,s,strike,t,r,q,h)
    scalar=bates_double_exp_price(side,s,strike,t,r,q,h,j)
    if (any(scalar%status/=qf_ok).or.any(scalar%price/=base%price)) error stop 'zero intensity Heston limit'
    j=bates_double_exp_jumps(1.6_dp,.0_dp,.23_dp,1._dp)
    scalar=bates_double_exp_price(side,s,strike,t,r,q,h,j)
    if (any(scalar%price/=base%price)) error stop 'all jumps have zero size'
    j=bates_double_exp_jumps(1.6_dp,1._dp,.23_dp,.25_dp)
    bad=bates_double_exp_price(qf_call,s,100._dp,t,r,q,h,j)
    if (bad%status/=qf_invalid.or..not.ieee_is_nan(bad%price)) error stop 'infinite stock jump moment'
    j%up_mean=.08_dp
    bad=bates_double_exp_price(qf_call,s,90._dp,0._dp,r,q,h,j)
    if (bad%status/=qf_expired.or.bad%price/=10) error stop 'expiry payoff'
    h%sigma=0
    scalar=bates_double_exp_price(side,s,strike,t,r,q,h,j)
    call bates_double_exp_price_strip(side,s,strike,t,r,q,h,j,prices,evaluations,falls)
    if (any(prices%status/=qf_ok).or.any(scalar%status/=qf_ok)) error stop 'deterministic variance limit'
    if (maxval(abs(scalar%price-prices%price))>3.e-8_dp) error stop 'deterministic variance strip vs scalar'
    h%v0=0
    h%theta=0
    bad=bates_double_exp_price(qf_put,s,100._dp,t,r,q,h,j)
    if (bad%status/=qf_no_convergence) error stop 'pure jump no-convergence signal'
    print '(a)', 'Double-exponential Bates: strip, fast rule, parity, variance and jump limits passed.'
end program

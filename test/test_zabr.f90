program test_zabr
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_zabr
    implicit none
    type(zabr_parameters) :: m
    type(zabr_result) :: v,w
    type(zabr_price_result) :: c,p
    real(dp) :: k,nu,rho,z,atm,n,pr,df
    integer :: i,mode
    ! Pinned QuantLib v1.44 short-maturity lognormal smile reference.
    m=zabr_parameters(.2_dp,.7_dp,.4_dp,-.55_dp,.8_dp)
    v=zabr_short_smile(1._dp,.9_dp,m)
    if (v%status/=qf_ok .or. abs(v%lognormal_vol-.2153365861702779_dp)>1.e-8_dp) error stop 'reference lognormal'
    c=zabr_european_price(qf_call,1._dp,1.1_dp,.082_dp,1._dp,m,zabr_normal)
    if (c%status/=qf_ok .or. abs(c%price-.0008533568511556499_dp)>1.e-8_dp) error stop 'normal reference price'
    v=zabr_short_smile(1._dp,1._dp,m)
    if (abs(v%normal_vol-.2_dp)>1.e-15_dp .or. abs(v%lognormal_vol-.2_dp)>1.e-15_dp) error stop 'ATM'
    w=zabr_short_smile(1._dp,1+epsilon(1._dp),m)
    if (w%status/=qf_ok .or. abs(v%lognormal_vol-w%lognormal_vol)>1.e-14_dp) error stop 'near-ATM limit'
    v=zabr_short_smile(1._dp,.91_dp,m)
    m%alpha=m%alpha*100**(1-m%beta)
    w=zabr_short_smile(100._dp,91._dp,m)
    if (abs(v%lognormal_vol-w%lognormal_vol)>1.e-13_dp .or. abs(100*v%normal_vol-w%normal_vol)>1.e-12_dp) &
        error stop 'scale invariance'
    k=83._dp
    df=.99_dp
    do mode=zabr_normal,zabr_lognormal
        c=zabr_european_price(qf_call,100._dp,k,.4_dp,df,m,mode)
        p=zabr_european_price(qf_put,100._dp,k,.4_dp,df,m,mode)
        if (c%status/=qf_ok .or. p%status/=qf_ok) error stop 'paired options'
        if (abs(c%price-p%price-df*(100-k))>2.e-14_dp) error stop 'put-call parity'
    end do
    ! At gamma=1 and beta=1, the standardized distance has an analytic SABR limit.
    nu=.6_dp
    rho=-.4_dp
    atm=.22_dp
    m=zabr_parameters(atm,1._dp,nu,rho,1._dp)
    do i=-8,8
        if (i==0) cycle
        k=exp(-i*.02_dp)
        z=nu*log(1/k)/atm
        pr=sqrt(1+z*z-2*rho*z)
        n=log((pr+z-rho)/(1-rho))
        v=zabr_short_smile(1._dp,k,m)
        if (abs(v%lognormal_vol-atm*z/n)>2.e-14_dp) error stop 'SABR analytic distance'
        m%gamma=1+1.e-8_dp
        w=zabr_short_smile(1._dp,k,m)
        if (w%status/=qf_ok .or. abs(w%lognormal_vol-v%lognormal_vol)>1.e-9_dp) error stop 'ODE SABR limit'
        m%gamma=1
    end do
    m%nu=0
    v=zabr_short_smile(1._dp,.8_dp,m)
    if (abs(v%lognormal_vol-atm)>1.e-15_dp) error stop 'constant volatility limit'
    c=zabr_european_price(qf_put,1._dp,1.1_dp,0._dp,1._dp,m,zabr_normal)
    if (c%status/=qf_expired .or. abs(c%price-.1_dp)>1.e-15_dp) error stop 'expiry'
    v=zabr_short_smile(-1._dp,.8_dp,m)
    if (v%status/=qf_invalid .or. .not. ieee_is_nan(v%lognormal_vol)) error stop 'unsupported signed forwards'
    m%nu=3
    m%gamma=3
    v=zabr_short_smile(1._dp,1.e-3_dp,m)
    if (v%status==qf_ok .or. .not. ieee_is_nan(v%lognormal_vol)) error stop 'refuse unresolved branch'
    print *, 'ZABR: QuantLib prices, scale, ATM, parity, SABR limits, and domain checks passed.'
end program

program test_merton
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,bsm_result,bsm_price_greeks,qf_ok,qf_expired,qf_invalid
    use qf_merton
    implicit none
    type(merton_parameters) :: m,bum
    type(merton_result) :: a(4),g,u,d
    type(bsm_result) :: b
    real(dp), parameter :: s=100._dp,t=.35_dp,r=.04_dp,q=.015_dp,h=1.e-5_dp
    real(dp), parameter :: k(4)=[95._dp,95._dp,105._dp,105._dp]
    integer, parameter :: side(4)=[1,-1,1,-1]
    integer :: j
    m=merton_parameters(.22_dp,0._dp,-.10_dp,.25_dp)
    g=merton_european(1,s,k(1),t,r,q,m)
    b=bsm_price_greeks(1,s,k(1),t,r,q,m%volatility)
    if (g%status/=qf_ok .or. abs(g%price-b%price)>1.e-13_dp .or. abs(g%theta-b%theta)>1.e-13_dp) error stop 'Black limit'
    m%intensity=1.8_dp
    call merton_strip(side,s,k,t,r,q,m,a)
    if (any(a%status/=qf_ok)) error stop 'strip'
    if (abs(a(1)%price-a(2)%price-(s*exp(-q*t)-k(1)*exp(-r*t)))>1.e-12_dp) error stop 'price parity'
    if (abs(a(1)%delta-a(2)%delta-exp(-q*t))>1.e-13_dp) error stop 'delta parity'
    do j=1,4
        g=merton_european(side(j),s,k(j),t,r,q,m)
        if (g%price/=a(j)%price .or. a(j)%price_tail_bound>1.e-12_dp) error stop 'shared terms'
        u=merton_european(side(j),s+h,k(j),t,r,q,m)
        d=merton_european(side(j),s-h,k(j),t,r,q,m)
        if (abs(g%delta-(u%price-d%price)/(2*h))>3.e-9_dp) error stop 'delta finite diff'
        if (abs(g%gamma-(u%delta-d%delta)/(2*h))>3.e-10_dp) error stop 'gamma finite diff'
        u=merton_european(side(j),s,k(j),t+h,r,q,m)
        d=merton_european(side(j),s,k(j),t-h,r,q,m)
        if (abs(g%theta+(u%price-d%price)/(2*h))>3.e-8_dp) error stop 'theta finite diff'
        bum=m
        bum%volatility=m%volatility+h
        u=merton_european(side(j),s,k(j),t,r,q,bum)
        bum%volatility=m%volatility-h
        d=merton_european(side(j),s,k(j),t,r,q,bum)
        if (abs(g%vega-(u%price-d%price)/(2*h))>3.e-8_dp) error stop 'vol finite diff'
    end do
    m=merton_parameters(.2_dp,1200._dp,0._dp,.04_dp)
    g=merton_european(1,s,s,1._dp,r,q,m)
    if (g%status/=qf_ok .or. g%price<40 .or. g%terms>900) error stop 'high Poisson mean'
    m=merton_parameters(0._dp,0._dp,0._dp,0._dp)
    g=merton_european(1,s,s,t,r,r,m)
    if (g%status/=qf_ok .or. g%price/=0 .or. .not. ieee_is_nan(g%delta)) error stop 'kink'
    g=merton_european(1,s,90._dp,0._dp,r,q,m)
    if (g%status/=qf_expired .or. g%price/=10) error stop 'expiry'
    g=merton_european(0,s,90._dp,0._dp,r,q,m)
    if (g%status/=qf_invalid) error stop 'invalid option'
    print *, 'Merton: Black limit, shared mixture, parity, Greeks, high Poisson mean and expiry passed.'
end program

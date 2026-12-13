program test_gjr_garch
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_gjr_garch, only: gjr_garch_result, gjr_garch_parameters, gjr_garch_moments, &
        gjr_garch_european, gjr_garch_strip, gjr_garch_log_moments
    implicit none
    type(gjr_garch_parameters) :: m
    type(gjr_garch_moments) :: mom
    type(gjr_garch_result) :: res, strip(4)
    integer, parameter :: side(4)=[qf_call,qf_put,qf_call,qf_put]
    real(dp), parameter :: k(4)=[95._dp,95._dp,115._dp,115._dp]
    real(dp) :: df,qdf,sigma,d1,p
    integer :: i
    m=gjr_garch_parameters(.00016_dp,2.e-6_dp,.024_dp,.93_dp,.03_dp,.1_dp)
    df=.988_dp
    qdf=.995_dp
    strip=gjr_garch_strip(side,100._dp,k,df,qdf,63,m)
    if (any(strip%status/=qf_ok)) error stop 'strip status'
    do i=1,4
        res=gjr_garch_european(side(i),100._dp,k(i),df,qdf,63,m)
        if (abs(res%price-strip(i)%price)>1.e-12_dp) error stop 'strip vs scalar'
    end do
    if (abs(strip(1)%price-6.8681939257637623_dp)>1.e-10_dp) error stop '63-step call reference'
    if (abs(strip(3)%price-.17270321570662972_dp)>1.e-10_dp) error stop '63-step OTM reference'
    do i=1,3,2
        if (abs(strip(i)%price-strip(i+1)%price-(100*qdf-k(i)*df))>1.e-12_dp) error stop 'put-call parity'
    end do

    res=gjr_garch_european(qf_call,100._dp,95._dp,1._dp,1._dp,0,m)
    if (res%status/=qf_ok.or.abs(res%price-5._dp)>1.e-12_dp) error stop 'expiry'
    sigma=sqrt(m%initial_variance)
    d1=(log(qdf/df)+sigma*sigma/2)/sigma
    p=50*(qdf*erfc(-d1/sqrt(2._dp))-df*erfc(-(d1-sigma)/sqrt(2._dp)))
    res=gjr_garch_european(qf_call,100._dp,100._dp,df,qdf,1,m)
    if (res%status/=qf_ok.or.abs(p-res%price)>1.e-12_dp) error stop 'one-step exact Black limit'

    m%alpha=0
    m%gamma=0
    m%beta=1
    mom=gjr_garch_log_moments(31,m)
    p=31*m%initial_variance+31*30*m%omega/2
    if (mom%status/=qf_ok.or.abs(mom%variance-p)>1.e-14_dp) error stop 'deterministic variance path'
    sigma=sqrt(p)
    d1=(log(qdf/df)+p/2)/sigma
    p=50*(qdf*erfc(-d1/sqrt(2._dp))-df*erfc(-(d1-sigma)/sqrt(2._dp)))
    res=gjr_garch_european(qf_call,100._dp,100._dp,df,qdf,31,m)
    if (res%status/=qf_ok.or.abs(p-res%price)>1.e-12_dp) error stop 'deterministic Black price'

    m=gjr_garch_parameters(.00036_dp,9.e-6_dp,.08_dp,.8_dp,.12_dp,-.15_dp)
    df=exp(-.04_dp*5/365)
    qdf=exp(-.015_dp*5/365)
    res=gjr_garch_european(qf_put,100._dp,80._dp,df,qdf,5,m)
    if (res%status/=qf_ok.or..not.res%violates_bounds) error stop 'wing price must be flagged, not clipped'
    if (res%price>=0) error stop 'signed Edgeworth price'
    m%gamma=-.09_dp
    res=gjr_garch_european(qf_put,100._dp,80._dp,df,qdf,5,m)
    if (res%status/=qf_invalid.or..not.ieee_is_nan(res%price)) error stop 'negative variance coefficient'
    mom=gjr_garch_log_moments(2521,m)
    if (mom%status/=qf_invalid) error stop 'step limit'
end program test_gjr_garch

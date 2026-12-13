program test_bsm_vasicek
    use qf_equity,only: dp,qf_ok,qf_expired,qf_invalid,qf_ill_conditioned,qf_call,qf_put,black_price
    use qf_bsm_hull_white,only: bsm_hw_parameters,bsm_hw_result,bsm_hw_discount_price
    use qf_bsm_vasicek,only: bsm_vasicek_parameters,bsm_vasicek_result,vasicek_bond_result, &
        bsm_vasicek_price,bsm_vasicek_discount_price,bsm_vasicek_price_strip,vasicek_bond
    implicit none
    type(bsm_vasicek_parameters) :: p
    type(bsm_vasicek_result) :: out(5),a,b,lo,hi
    type(vasicek_bond_result) :: d
    type(bsm_hw_result) :: hw
    type(bsm_hw_parameters) :: hp
    real(dp),parameter :: t=7._dp,q=.02_dp
    real(dp) :: time,discount,variance,mean_rate,var_rate
    integer :: i,j,k
    p=bsm_vasicek_parameters(.04_dp,.18_dp,.045_dp,.018_dp,.22_dp,-.6_dp,.1_dp)
    call bsm_vasicek_price_strip([1,-1,1,-1,0],100._dp,[100._dp,100._dp,120._dp,80._dp,100._dp],t,q,p,out)
    if (any(out(:4)%status/=qf_ok).or.out(5)%status/=qf_invalid) error stop 'strip status'
    d=vasicek_bond(t,p)
    if (d%status/=qf_ok) error stop 'bond status'
    if (abs(d%discount-.72809036817156592_dp)>3.e-14_dp) error stop 'Vasicek bond'
    if (abs(out(1)%price-24.495535685972825_dp)>4.e-12_dp) error stop 'seven-year call'
    if (abs(out(1)%price-out(2)%price-100*(exp(-q*t)-d%discount))>1.e-13_dp) error stop 'put-call parity'
    if (abs(out(1)%total_variance-sum([out(1)%equity_variance,out(1)%rate_variance, &
                                      out(1)%cross_variance]))>1.e-14_dp) error stop 'variance components'
    a=bsm_vasicek_discount_price(qf_call,100._dp,100._dp,t,exp(-q*t),p)
    if (a%price/=out(1)%price) error stop 'dividend discount'
    call bsm_vasicek_price_strip([1],100._dp,[100._dp],t,q,p,out)
    if (any(out%status/=qf_invalid)) error stop 'shape guard'

    ! Hull–White and Vasicek have the same random rate kernel. With matched
    ! initial discounts their European prices must coincide.
    do i=0,2
        p%mean_reversion=.35_dp*i
        do j=-1,1
            p%correlation=.8_dp*j
            hp=bsm_hw_parameters(p%equity_vol,p%mean_reversion,p%rate_vol,p%correlation)
            do k=1,8
                time=k*.75_dp
                d=vasicek_bond(time,p)
                a=bsm_vasicek_price(qf_call,100._dp,110._dp,time,q,p)
                hw=bsm_hw_discount_price(qf_call,100._dp,110._dp,time,d%discount,exp(-q*time),hp)
                if (a%status/=qf_ok.or.hw%status/=qf_ok) error stop 'matched Hull-White status'
                if (abs(hw%price-a%price)>1.e-13_dp) error stop 'matched Hull-White price'
            end do
        end do
    end do

    p%mean_reversion=0
    p%correlation=-1
    p%rate_vol=.025_dp
    p%lambda=.3_dp
    p%equity_vol=p%rate_vol*t/2
    d=vasicek_bond(t,p)
    mean_rate=t*p%initial_rate+p%lambda*p%rate_vol*t*t/2
    var_rate=p%rate_vol**2*t**3/3
    if (abs(d%mean_integrated_rate-mean_rate)>1.e-14_dp.or. &
        abs(d%variance_integrated_rate-var_rate)>1.e-14_dp) error stop 'Brownian short rate'
    a=bsm_vasicek_price(qf_put,100._dp,110._dp,t,q,p)
    variance=p%rate_vol**2*t**3/12
    if (a%status/=qf_ok.or.abs(a%total_variance-variance)>1.e-14_dp) error stop 'perfect anticorrelation'
    p%mean_reversion=1.e-12_dp
    b=bsm_vasicek_price(qf_put,100._dp,110._dp,t,q,p)
    if (b%status/=qf_ok.or.abs(b%price-a%price)>2.e-10_dp) error stop 'continuous small-reversion limit'

    p=bsm_vasicek_parameters(-.03_dp,.25_dp,.02_dp,0._dp,.22_dp,.8_dp)
    do k=1,3
        time=.25_dp*k
        discount=exp(-p%long_run_rate*time-(p%initial_rate-p%long_run_rate)* &
                                            (1-exp(-p%mean_reversion*time))/p%mean_reversion)
        a=bsm_vasicek_price(qf_call,100._dp,100._dp,time,0._dp,p)
        if (a%status/=qf_ok.or.a%discount<=1) error stop 'negative deterministic rate'
        if (abs(a%price-black_price(qf_call,100/discount,100._dp,discount,.22_dp*sqrt(time)))>2.e-13_dp) &
            error stop 'deterministic rates reduce to Black'
    end do
    p%equity_vol=0
    a=bsm_vasicek_price(qf_put,100._dp,100._dp,3._dp,q,p)
    if (a%status/=qf_ok.or.a%total_variance/=0) error stop 'zero variance'
    if (abs(a%price-max(100*a%discount-100*exp(-3*q),0._dp))>2.e-13_dp) error stop 'deterministic payoff'
    a=bsm_vasicek_price(qf_put,100._dp,110._dp,0._dp,q,p)
    if (a%status/=qf_expired.or.a%price/=10) error stop 'expiry'
    a=bsm_vasicek_discount_price(qf_put,100._dp,110._dp,0._dp,.9_dp,p)
    if (a%status/=qf_invalid) error stop 'expiry discount validation'
    p%correlation=1.1_dp
    a=bsm_vasicek_price(qf_put,100._dp,110._dp,1._dp,q,p)
    if (a%status/=qf_invalid) error stop 'invalid correlation'
    p=bsm_vasicek_parameters(.02_dp,0._dp,.01_dp,1._dp,1._dp,0._dp)
    d=vasicek_bond(50._dp,p)
    if (d%status/=qf_ill_conditioned) error stop 'ill-conditioned bond'

    p=bsm_vasicek_parameters(.04_dp,.18_dp,.045_dp,.018_dp,.22_dp,-.6_dp,.1_dp)
    lo=bsm_vasicek_price(qf_call,100._dp,100._dp,t,q,p)
    p%correlation=.6_dp
    hi=bsm_vasicek_price(qf_call,100._dp,100._dp,t,q,p)
    if (hi%discount/=lo%discount.or.hi%price<=lo%price.or.hi%total_variance<=lo%total_variance) &
        error stop 'stock/rate correlation'
    print '(a,2f12.7)', 'Vasicek matched Hull-White, parity and limits; 7Y calls at rho -0.6/+0.6: ',lo%price,hi%price
end program

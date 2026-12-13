program test_bsm_hull_white
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,bsm_result,bsm_price_greeks
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_price,bsm_hw_discount_price,bsm_hw_dated_price
    use qf_dates, only: iso_day
    use qf_discount, only: discount_curve,make_discount_curve,curve_beyond_last_pillar,curve_valuation_mismatch
    implicit none
    integer, parameter :: days_vec(4)=[365,1095,3650,7300]
    type(discount_curve) :: rate,dividend,other
    type(bsm_hw_parameters) :: m
    type(bsm_hw_result) :: p,d,z(2)
    type(bsm_result) :: bsm
    real(dp) :: k,t,dr,dq,ref,err,worst,vr,vc,var,raw,change(3)
    integer :: now,unit,ios,n,kind,days,side,status,j
    character(160) :: header

    now=iso_day('2025-01-01')
    call make_discount_curve(now,now+days_vec,[.973_dp,.904_dp,.650_dp,.350_dp],rate,status)
    if (status/=qf_ok) error stop 'risk-free test curve'
    call make_discount_curve(now,now+days_vec,[.986_dp,.966_dp,.880_dp,.730_dp],dividend,status)
    if (status/=qf_ok) error stop 'dividend test curve'
    call make_discount_curve(now+1,now+days_vec,[.986_dp,.966_dp,.880_dp,.730_dp],other,status)
    if (status/=qf_ok) error stop 'mismatched test curve'
    open(newunit=unit,file='fixtures/bsm_hw_quantlib.csv',status='old',action='read')
    read(unit,'(a)') header
    worst=0
    n=0
    do
        read(unit,*,iostat=ios) kind,days,side,k,dr,dq,m%equity_vol,m%mean_reversion,m%rate_vol,m%correlation,ref
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'invalid QuantLib fixture'
        t=days/365._dp
        p=bsm_hw_discount_price(side,100._dp,k,t,dr,dq,m)
        if (kind==0) then
            d=bsm_hw_price(side,100._dp,k,t,.027_dp,.014_dp,m)
        else
            d=bsm_hw_dated_price(side,100._dp,k,now+days,rate,dividend,m)
        end if
        if (p%status/=qf_ok .or. d%status/=qf_ok) error stop 'pricing status'
        if (abs(p%price-d%price)>2.e-12_dp) error stop 'curve and factor prices differ'
        err=abs(p%price-ref)
        if (err>2.e-10_dp) then
            print *,kind,days,side,k,p%price,ref,err
            error stop 'QuantLib pricing difference'
        end if
        worst=max(worst,err)
        n=n+1
    end do
    close(unit)
    if (n/=1152) error stop 'incomplete QuantLib fixture'
    print '(a,i0,a,es12.4)', 'Black-Scholes/Hull-White: ',n,' QuantLib comparisons; maximum difference ',worst

    open(newunit=unit,file='fixtures/bsm_hw_quadrature.csv',status='old',action='read')
    read(unit,'(a)') header
    worst=0
    n=0
    do
        read(unit,*,iostat=ios) side,k,t,dr,dq,m%equity_vol,m%mean_reversion,m%rate_vol,m%correlation,var,vr,vc,ref
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'invalid independent fixture'
        p=bsm_hw_discount_price(side,100._dp,k,t,dr,dq,m)
        if (p%status/=qf_ok) error stop 'independent pricing status'
        if (maxval(abs([p%total_variance-var,p%rate_variance-vr,p%cross_variance-vc]))>5.e-13_dp) &
            error stop 'variance components differ from numerical integration'
        err=abs(p%price-ref)
        if (err>1.e-10_dp) error stop 'independent pricing difference'
        worst=max(worst,err)
        n=n+1
    end do
    close(unit)
    if (n/=72) error stop 'incomplete quadrature fixture'
    print '(a,i0,a,es12.4)', 'Independent covariance-kernel checks: ',n,' prices; maximum difference ',worst

    m=bsm_hw_parameters(.18_dp,.08_dp,0._dp,.77_dp)
    bsm=bsm_price_greeks(qf_call,100._dp,110._dp,7._dp,.04_dp,.015_dp,.18_dp)
    p=bsm_hw_price(qf_call,100._dp,110._dp,7._dp,.04_dp,.015_dp,m)
    if (abs(p%price-bsm%price)>1.e-12_dp .or. p%rate_variance/=0 .or. p%cross_variance/=0) &
        error stop 'zero rate-volatility limit'
    raw=p%price
    m%rate_vol=.015_dp
    do j=1,3
        m%correlation=(j-2)*.6_dp
        p=bsm_hw_price(qf_call,100._dp,110._dp,7._dp,.04_dp,.015_dp,m)
        if (p%status/=qf_ok) error stop 'correlation comparison failed'
        change(j)=p%price-raw
    end do
    if (change(1)>=0 .or. change(2)<=0 .or. change(3)<=change(2)) error stop 'correlation sign'
    print '(a,3f13.6)', '7-year call change vs deterministic rates, rho=-0.6/0/+0.6: ',change
    z=bsm_hw_dated_price([qf_call,qf_put],100._dp,110._dp,now+1374,rate,dividend,m)
    if (any(z%status/=qf_ok)) error stop 'elemental mixed rights'
    p=z(1)
    d=z(2)
    if (abs((p%price-d%price)-discount_at_parity())>1.e-12_dp) error stop 'dated put-call parity'
    d=bsm_hw_dated_price(qf_call,100._dp,110._dp,now+7400,rate,dividend,m)
    if (d%status/=curve_beyond_last_pillar) error stop 'curve domain status'
    d=bsm_hw_dated_price(qf_call,100._dp,110._dp,now+1374,rate,other,m)
    if (d%status/=curve_valuation_mismatch) error stop 'valuation date mismatch'
    d=bsm_hw_price(qf_put,100._dp,110._dp,0._dp,.04_dp,.015_dp,m)
    if (d%status/=qf_expired .or. d%price/=10) error stop 'expiry treatment'
    d=bsm_hw_discount_price(qf_put,100._dp,110._dp,0._dp,.99_dp,1._dp,m)
    if (d%status/=qf_invalid) error stop 'nonunit expiry factor'
    m%correlation=1.1_dp
    d=bsm_hw_price(qf_call,100._dp,100._dp,1._dp,.04_dp,0._dp,m)
    if (d%status/=qf_invalid) error stop 'invalid correlation accepted'
contains
    real(dp) function discount_at_parity() result(v)
        use qf_discount, only: discount_at,discount_point
        type(discount_point) :: x,y
        x=discount_at(rate,now+1374)
        y=discount_at(dividend,now+1374)
        v=100*y%discount-110*x%discount
    end function discount_at_parity
end program

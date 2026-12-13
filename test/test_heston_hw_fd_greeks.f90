program test_heston_hw_fd_greeks
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters,heston_result,heston_hw_price
    use qf_heston_hw_fd
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_discount_price
    use qf_dates, only: iso_day
    use qf_discount, only: discount_curve,make_discount_curve
    implicit none
    type(heston_parameters) :: m,up,dn
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: a,b,plain,strip(3),scaled
    type(heston_result) :: fp,fm
    type(discount_curve) :: rf,dq
    integer :: day,expiry,st,hit
    real(dp) :: z(3),ref(3),bsm_err(3),vol,actual(4)
    real(dp), parameter :: cash_ref(4,2)=reshape([ &
        .14745942997611_dp,.05775942363225_dp,.01844428038431_dp,3.547963833369_dp, &
        1.11363776279449_dp,.78479823820768_dp,.24622246877234_dp,1.790378542291_dp],[4,2])
    real(dp), parameter :: strikes(3)=[85._dp,100._dp,115._dp]
    day=iso_day('2026-07-02')
    expiry=day+365
    vol=.2_dp
    ! In this limit an initial-volatility change is a constant-volatility
    ! change. The European Gaussian solution is independent of the grid.
    m=heston_parameters(vol**2,0._dp,.04_dp,0._dp,-.3_dp)
    hw=heston_hw_rate_parameters(.15_dp,.025_dp)
    call make_discount_curve(day,day+[90,365],exp(-[.01_dp,.04_dp]),rf,st)
    if (st/=qf_ok) error stop 'funding curve'
    call make_discount_curve(day,day+[180,365],exp(-[.002_dp,.01_dp]),dq,st)
    if (st/=qf_ok) error stop 'yield curve'
    call heston_hw_fd_dated_strip(qf_call,100._dp,strikes,expiry,rf,dq,m,hw,.35_dp,strip, &
                                  121,33,17,80,greeks=.true.)
    if (any(strip%status/=qf_ok).or.any(strip%greeks_status/=qf_ok)) error stop 'dated strip'
    a=strip(2)
    z=[analytic(99._dp,vol),analytic(100._dp,vol),analytic(101._dp,vol)]
    ref=[.5_dp*(z(3)-z(1)),(z(3)-z(2))-(z(2)-z(1)), &
         (analytic(100._dp,vol+.0001_dp)-analytic(100._dp,vol-.0001_dp))/.0002_dp]
    bsm_err=abs([a%delta,a%gamma,a%initial_vol_vega]-ref)
    print '(a,3es14.5)', 'Gaussian delta/gamma/vega errors: ',bsm_err
    if (any(bsm_err>[.002_dp,.003_dp,.12_dp])) error stop 'Gaussian Greeks'
    b=heston_hw_fd_dated_price(qf_put,100._dp,100._dp,expiry,rf,dq,m,hw,.35_dp,121,33,17,80,greeks=.true.)
    if (b%greeks_status/=qf_ok.or.abs(a%delta-b%delta-exp(-.01_dp))>.0002_dp.or. &
        abs(a%gamma-b%gamma)>.00012_dp.or.abs(a%initial_vol_vega-b%initial_vol_vega)>.02_dp) &
        error stop 'put-call Greek parity'
    plain=heston_hw_fd_dated_price(qf_call,100._dp,100._dp,expiry,rf,dq,m,hw,.35_dp,121,33,17,80)
    if (plain%status/=qf_ok.or.abs(plain%price-a%price)>1.e-12_dp.or.plain%time_steps/=a%time_steps.or. &
        plain%greeks_status/=qf_invalid.or..not.ieee_is_nan(plain%delta)) error stop 'opt-in price unchanged'
    scaled=heston_hw_fd_dated_price(qf_call,200._dp,200._dp,expiry,rf,dq,m,hw,.35_dp,121,33,17,80,greeks=.true.)
    if (scaled%greeks_status/=qf_ok.or.abs(scaled%delta-a%delta)>1.e-12_dp.or. &
        abs(2*scaled%gamma-a%gamma)>1.e-12_dp.or.abs(scaled%initial_vol_vega-2*a%initial_vol_vega)>1.e-10_dp) &
        error stop 'strike scaling'
    b=heston_hw_fd_dated_price(qf_call,100._dp,100._dp,day,rf,dq,m,hw,.35_dp,greeks=.true.)
    if (b%status/=qf_expired.or.b%greeks_status/=qf_expired.or..not.ieee_is_nan(b%delta).or. &
        .not.ieee_is_nan(b%gamma).or.b%initial_vol_vega/=0) error stop 'expiry at payoff kink'
    b=heston_hw_fd_price(qf_put,80._dp,100._dp,0._dp,.04_dp,0._dp,m,hw,0._dp,greeks=.true.)
    if (b%greeks_status/=qf_expired.or.b%delta/=-1.or.b%gamma/=0) error stop 'expiry intrinsic'
    b=heston_hw_fd_price(qf_call,100._dp,45.52_dp,.01_dp,.04_dp,0._dp,m,hw,0._dp, &
                        513,5,5,12,greeks=.true.)
    print '(a,2i4)', 'Interior price near Greek edge statuses:', b%status,b%greeks_status
    if (b%status/=qf_ok.or.b%greeks_status/=qf_no_convergence.or..not.ieee_is_nan(b%gamma)) &
        error stop 'valid price but bump outside grid'
    m=heston_parameters(.05_dp,1.1_dp,.045_dp,.38_dp,-.55_dp)
    a=heston_hw_fd_price(qf_put,100._dp,100._dp,1._dp,.035_dp,.018_dp,m,hw,0._dp, &
                        145,37,19,90,greeks=.true.)
    up=m; dn=m
    vol=sqrt(m%v0)
    up%v0=(vol+.0003_dp)**2
    dn%v0=(vol-.0003_dp)**2
    fp=heston_hw_price(qf_put,100._dp,100._dp,1._dp,.035_dp,.018_dp,up,hw)
    fm=heston_hw_price(qf_put,100._dp,100._dp,1._dp,.035_dp,.018_dp,dn,hw)
    if (any([a%greeks_status,fp%status,fm%status]/=qf_ok)) error stop 'stochastic variance vega status'
    print '(a,2f12.6)', 'Stochastic variance vega, grid and Fourier: ',a%initial_vol_vega,(fp%price-fm%price)/.0006_dp
    if (abs(a%initial_vol_vega-(fp%price-fm%price)/.0006_dp)>.12_dp) error stop 'Fourier Heston-HW vega'
    ! Well inside the exercise region all spot samples lie on the payoff.
    m=heston_parameters(.04_dp,1._dp,.04_dp,.25_dp,-.4_dp)
    a=heston_hw_fd_price(qf_put,100._dp,130._dp,.12_dp,.14_dp,0._dp,m,hw,.35_dp, &
                        81,21,15,64,american=.true.,greeks=.true.)
    if (a%greeks_status/=qf_ok.or.abs(a%price-30)>1.e-10_dp.or.abs(a%delta+1)>1.e-10_dp.or. &
        abs(a%gamma)>1.e-10_dp.or.abs(a%initial_vol_vega)>1.e-9_dp) error stop 'exercise region Greeks'
    ! Independent conditional Gaussian integration, including the one-day
    ! exercise step and cash remap; tools/compare_heston_hw_fd_greeks.py.
    expiry=day+45
    m=heston_parameters(.04_dp,0._dp,.04_dp,0._dp,-.3_dp)
    call make_discount_curve(day,[expiry],exp(-[.04_dp*45/365]),rf,st)
    if (st/=qf_ok) error stop 'cash funding curve'
    call make_discount_curve(day,[expiry],exp(-[.01_dp*45/365]),dq,st)
    if (st/=qf_ok) error stop 'cash yield curve'
    do hit=1,2
        a=heston_hw_fd_dated_price(qf_call,100._dp,99._dp,expiry,rf,dq,m,hw,.35_dp, &
            129,37,21,96,exercise_days=[day+1],cash_days=[day+1],cash_amounts=[12._dp], &
            exercise_before_cash=hit==2,greeks=.true.)
        if (a%status/=qf_ok.or.a%greeks_status/=qf_ok.or.a%cash_events/=1.or.a%exercise_steps/=1) &
            error stop 'dated cash Greeks status'
        actual=[a%price,a%delta,a%gamma,a%initial_vol_vega]
        print '(a,i1,a,4es14.5)', 'Cash convention ',hit,' errors: ',abs(actual-cash_ref(:,hit))
        if (any(abs(actual-cash_ref(:,hit))>[.022_dp,.02_dp,.035_dp,.23_dp])) error stop 'dated cash Greek fixture'
    end do
contains
    pure real(dp) function analytic(s,initial_vol)
        real(dp), intent(in) :: s,initial_vol
        type(bsm_hw_result) :: x
        x=bsm_hw_discount_price(qf_call,s,100._dp,1._dp,exp(-.04_dp),exp(-.01_dp), &
                                bsm_hw_parameters(initial_vol,.15_dp,.025_dp,.35_dp))
        analytic=x%price
    end function
end program

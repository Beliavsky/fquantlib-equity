program test_heston_expansion
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_price,heston_result
    use qf_heston_expansion
    implicit none
    type(heston_parameters) :: p
    type(heston_expansion_state) :: state
    type(heston_expansion_result) :: pair(2),a,b
    type(heston_result) :: ref
    real(dp), parameter :: market_ref(3)=[8.30014577864465_dp,8.32080938744178_dp,7.47960037199525_dp]
    real(dp) :: target
    integer :: method
    p=heston_parameters(.04_dp,1.5_dp,.04_dp,.4_dp,-.7_dp)
    target=100*(exp(-.01_dp)-exp(-.03_dp))
    do method=heston_lpp2,heston_forde
        call heston_expansion_price_strip([qf_call,qf_put],100._dp,[100._dp,100._dp],1._dp,.03_dp,.01_dp,p,method,pair)
        state=prepare_heston_expansion(100._dp,1._dp,.03_dp,.01_dp,p,method)
        a=evaluate_heston_expansion(state,qf_call,100._dp)
        b=heston_expansion_price(qf_call,100._dp,100._dp,1._dp,.03_dp,.01_dp,p,method)
        if (any(pair%status/=qf_ok).or.a%status/=qf_ok.or.b%status/=qf_ok) error stop 'unexpected status'
        if (abs(a%price-pair(1)%price)>1.e-13_dp.or.abs(b%price-a%price)>1.e-13_dp) error stop 'strip or scalar'
        if (abs(a%price-market_ref(method))>1.e-8_dp) error stop 'reference prices'
        if (abs(pair(1)%price-pair(2)%price-target)>1.e-12_dp) error stop 'parity'
        a=evaluate_heston_expansion(state,qf_call,ieee_value(0._dp,ieee_quiet_nan))
        if (a%status/=qf_invalid) error stop 'invalid strike'
        a=heston_expansion_price(qf_call,100._dp,95._dp,0._dp,.03_dp,.01_dp,p,method)
        if (a%status/=qf_expired.or.a%price/=5) error stop 'expired'
    end do
    a=heston_expansion_price(qf_call,100._dp,100._dp,.001_dp,.03_dp,.01_dp,p,heston_lpp3)
    if (a%status/=qf_no_convergence) error stop 'guard short LPP3'
    a=heston_expansion_price(qf_call,100._dp,100._dp,10._dp,.03_dp,.01_dp,p,heston_forde)
    if (.not.a%floored.or.a%status/=qf_ok.or.abs(a%vol-1.e-4_dp)>1.e-15_dp) error stop 'Forde variance floor'
    p=heston_parameters(0._dp,1.e-6_dp,.04_dp,0._dp,-.7_dp)
    ref=heston_price(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,p)
    do method=heston_lpp2,heston_forde
        a=heston_expansion_price(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,p,method)
        if (a%status/=qf_ok.or.a%floored.or.abs(a%price-ref%price)>1.e-12_dp) error stop 'deterministic variance'
    end do
    p=heston_parameters(.04_dp,30._dp,.04_dp,.4_dp,-.7_dp)
    a=heston_expansion_price(qf_call,100._dp,100._dp,1._dp,.03_dp,.01_dp,p,heston_lpp3)
    if (a%status/=qf_ok) error stop 'high kappa*t boundary'
    print '(a)', 'Heston expansion tests passed'
end program

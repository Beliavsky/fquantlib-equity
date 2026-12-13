program test_rough_heston_pade
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_expired
    use qf_heston, only: heston_parameters
    use qf_rough_heston
    implicit none
    type(rough_heston_parameters) :: m
    type(rough_heston_result) :: raw(4), fallback(4), base(4), scalar
    type(rough_heston_diagnostics) :: raw_diag, fallback_diag, base_diag
    real(dp) :: t, k(4)
    real(dp), parameter :: ref(3)=[4.229900929406858_dp,2.056181780170421_dp,.6221142967242068_dp]
    integer, parameter :: sides(4)=[qf_call,qf_call,qf_call,qf_put]
    complex(dp) :: lc
    m=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    t=30/365._dp
    k=[97._dp,100._dp,103._dp,100._dp]
    call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,raw,raw_diag,method=rough_heston_pade)
    if (raw_diag%method_used/=rough_heston_pade.or.raw_diag%used_adams_fallback) error stop 'wrong engine'
    if (any(raw%status/=qf_ok).or.raw_diag%characteristic_evaluations/=129) error stop 'strip status'
    if (maxval(abs(raw(:3)%price-ref))>2.e-10_dp) error stop 'QuantLib v1.44 Padé prices'
    if (abs(raw(2)%price-raw(4)%price-100*(exp(-.01_dp*t)-exp(-.03_dp*t)))>2.e-13_dp) error stop 'parity'
    scalar=rough_heston_price(qf_call,100._dp,100._dp,t,.03_dp,.01_dp,m,method=rough_heston_pade)
    if (scalar%status/=qf_ok.or.abs(scalar%price-raw(2)%price)>2.e-13_dp) error stop 'scalar versus strip'
    lc=rough_heston_log_cf(cmplx(0._dp,-1._dp,dp),t,m,method=rough_heston_pade)
    if (abs(lc)>0) error stop 'martingale normalization'
    m%hurst=.5_dp
    m%variance_model=heston_parameters(.05_dp,1.5_dp,.04_dp,.5_dp,-.75_dp)
    scalar=rough_heston_price(qf_call,100._dp,100._dp,2._dp,.03_dp,.01_dp,m,method=rough_heston_pade)
    if (scalar%status/=qf_ok.or.abs(scalar%price-12.11535344198092_dp)>2.e-10_dp) error stop 'gamma poles at H=1/2'
    m%variance_model%sigma=0
    k(3)=ieee_value(0._dp,ieee_quiet_nan)
    call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,raw,raw_diag, &
                                  method=rough_heston_pade,adams_fallback=.false.)
    if (raw(2)%status/=qf_no_convergence.or.raw(3)%status/=qf_invalid) error stop 'raw guard'
    call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,base,base_diag)
    call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,fallback,fallback_diag,method=rough_heston_pade)
    if (.not.fallback_diag%used_adams_fallback.or.fallback_diag%method_used/=rough_heston_adams) error stop 'fallback'
    if (any(fallback%status/=[qf_ok,qf_ok,qf_invalid,qf_ok])) error stop 'isolated invalid strike'
    if (any(base%status/=fallback%status).or.fallback(2)%price/=base(2)%price) error stop 'fallback not exact Adams'
    if (fallback_diag%discarded_pade_evaluations/=1.or.fallback_diag%characteristic_evaluations/=130) &
        error stop 'fallback work accounting'
    lc=rough_heston_log_cf(cmplx(2._dp,0._dp,dp),t,m,method=rough_heston_pade)
    if (.not.ieee_is_nan(real(lc,dp))) error stop 'raw transform does not silently fall back'
    scalar=rough_heston_price(qf_call,100._dp,99._dp,0._dp,.03_dp,.01_dp,m,method=rough_heston_pade)
    if (scalar%status/=qf_expired.or.scalar%price/=1) error stop 'expired strike'
    scalar=rough_heston_price(qf_call,100._dp,99._dp,t,.03_dp,.01_dp,m,method=999)
    if (scalar%status/=qf_invalid) error stop 'bad method'
    print *, 'Rough Heston Padé: QuantLib fixtures, parity, fractional limit, and Adams fallback passed'
end program

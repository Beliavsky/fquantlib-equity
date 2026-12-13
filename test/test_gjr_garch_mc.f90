program test_gjr_garch_mc
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, black_price
    use qf_gjr_garch, only: gjr_garch_parameters
    use qf_gjr_garch_mc, only: gjr_garch_mc_result, gjr_garch_mc_strip, gjr_garch_mc_european
    implicit none
    type(gjr_garch_parameters) :: model
    type(gjr_garch_mc_result) :: strip(4), reversed(4), out
    integer :: sides(4) = [qf_call,qf_put,qf_put,qf_call]
    real(dp) :: k(4) = [100._dp,90._dp,90._dp,105._dp]
    real(dp), parameter :: df=.99_dp, qdf=.997_dp
    real(dp) :: ref
    model = gjr_garch_parameters(.00036_dp,9.e-6_dp,.08_dp,.80_dp,.12_dp,-.15_dp)
    strip = gjr_garch_mc_strip(sides,100._dp,k,df,qdf,21,model,4096,78_int64)
    reversed = gjr_garch_mc_strip(sides(4:1:-1),100._dp,k(4:1:-1),df,qdf,21,model,4096,78_int64)
    if (any(strip%status /= qf_ok) .or. any(strip%pairs /= 4096)) error stop 'strip status'
    if (any(abs(strip%price-reversed(4:1:-1)%price)>1.e-13_dp)) error stop 'order dependence'
    if (abs(strip(2)%price-strip(3)%price)>1.e-13_dp) error stop 'duplicate strike'
    if (any(strip%standard_error <= 0)) error stop 'nonpositive stochastic standard error'
    out = gjr_garch_mc_european(qf_call,100._dp,k(4),df,qdf,21,model,4096,78_int64)
    if (abs(out%price-strip(4)%price)>1.e-13_dp) error stop 'scalar vs strip'
    if (abs(out%standard_error-strip(4)%standard_error)>1.e-13_dp) error stop 'scalar vs strip standard error'
    out = gjr_garch_mc_european(qf_call,100._dp,100._dp,df,qdf,1,model)
    ref = black_price(qf_call,100._dp*qdf/df,100._dp,df,sqrt(model%initial_variance))
    if (out%status/=qf_ok .or. out%pairs/=0 .or. abs(out%price-ref)>1.e-13_dp) error stop 'one-step exact price'
    if (out%standard_error/=0) error stop 'one-step standard error'
    model%alpha = 0
    model%gamma = 0
    model%beta = 1
    out = gjr_garch_mc_european(qf_put,100._dp,105._dp,df,qdf,18,model)
    ref = black_price(qf_put,100._dp*qdf/df,105._dp,df,sqrt(18*model%initial_variance+153*model%omega))
    if (out%status/=qf_ok .or. abs(out%price-ref)>1.e-13_dp .or. out%standard_error/=0) error stop 'deterministic limit'
    out = gjr_garch_mc_european(qf_call,100._dp,105._dp,1._dp,1._dp,0,model)
    if (out%status/=qf_ok .or. out%price/=0 .or. out%standard_error/=0) error stop 'at expiry'
    model%gamma=-.1_dp
    out = gjr_garch_mc_european(qf_call,100._dp,100._dp,df,qdf,21,model)
    if (out%status/=qf_invalid .or. .not.ieee_is_nan(out%price)) error stop 'invalid model'
    out = gjr_garch_mc_european(qf_call,100._dp,100._dp,df,qdf,21,model,seed=2_int64**32)
    if (out%status/=qf_invalid) error stop 'seed above range'
end program test_gjr_garch_mc

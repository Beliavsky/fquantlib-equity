program test_european_basket
    use iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_ill_conditioned, black_price
    use qf_basket_european, only: basket_option_result, basket_mc_stats, european_basket_strip, basket_sobol, basket_philox
    implicit none
    type(basket_option_result) :: a(5)
    type(basket_mc_stats) :: s
    real(dp) :: corr(2,2), bad(3,3), replicates(5,8), prev, example(5,8)
    real(dp), parameter :: df=.97_dp
    real(dp), parameter :: f(2)=[100.0_dp,110.0_dp], w(2)=[.6_dp,.4_dp], vol(2)=[.25_dp,.30_dp]
    real(dp), parameter :: k(5)=[100.0_dp,105.0_dp,110.0_dp,105.0_dp,1.e19_dp]
    integer, parameter :: side(5)=[qf_call,qf_call,qf_call,qf_put,qf_call]

    corr=1.0_dp
    call european_basket_strip(f,[.25_dp,.25_dp],w,corr,1.0_dp,df,side,k,2048,8,911_int64,basket_sobol,a,s)
    if (.not. s%analytic .or. s%factor_rank/=1 .or. any(a%status/=qf_ok)) error stop 'perfect correlation limit'
    if (abs(a(2)%price-black_price(qf_call,104.0_dp,105.0_dp,df,.25_dp))>2.e-13_dp) error stop 'one factor limit'
    call european_basket_strip(f,[.25_dp,0.0_dp],w,corr,1.0_dp,df,side,k,2048,8,911_int64,basket_philox,a,s)
    if (.not. s%analytic .or. abs(a(2)%price-black_price(qf_call,60.0_dp,61.0_dp,df,.25_dp))>2.e-13_dp) &
        error stop 'fixed cash holding shift'
    corr=reshape([1.0_dp,0.3_dp,0.3_dp,1.0_dp],[2,2])
    call european_basket_strip(f,vol,w,corr,1.0_dp,df,side,k,4096,8,911_int64,basket_sobol,a,s,replicates)
    if (s%analytic .or. s%factor_rank/=2 .or. any(a(:4)%status/=qf_ok)) error stop 'simulated strip'
    if (a(5)%status/=qf_ill_conditioned .or. .not. ieee_is_nan(a(5)%standard_error)) error stop 'unresolved tail'
    if (any(replicates(1,:)<replicates(2,:)) .or. any(replicates(2,:)<replicates(3,:))) error stop 'shared monotonicity'
    if (any(replicates(1,:)-2*replicates(2,:)+replicates(3,:)<0)) error stop 'shared convexity'
    if (abs(a(2)%price-a(4)%price-df*(s%sampled_forward-105))>2.e-12_dp) error stop 'sample parity'
    if (abs(s%sampled_forward-s%forward)>.025_dp) error stop 'forward diagnostic'
    example=replicates
    prev=a(2)%price
    call european_basket_strip(f,vol,w,corr,1.0_dp,df,side,k,4096,8,911_int64,basket_sobol,a,s,replicates)
    if (any(example/=replicates)) error stop 'seed reproducibility'
    corr=reshape([1.0_dp,0.8_dp,0.8_dp,1.0_dp],[2,2])
    call european_basket_strip(f,vol,w,corr,1.0_dp,df,side,k,4096,8,911_int64,basket_sobol,a,s)
    if (a(2)%price-prev<.8_dp) error stop 'correlation scenario'
    bad=reshape([1.0_dp,.9_dp,.9_dp,.9_dp,1.0_dp,-.9_dp,.9_dp,-.9_dp,1.0_dp],[3,3])
    call european_basket_strip([100.0_dp,100.0_dp,100.0_dp],[.2_dp,.2_dp,.2_dp],[.3_dp,.3_dp,.4_dp], &
        bad,1.0_dp,df,side,k,4096,8,911_int64,basket_sobol,a,s)
    if (s%status/=qf_invalid .or. any(a%status/=qf_invalid)) error stop 'indefinite input must not be repaired'
end program test_european_basket

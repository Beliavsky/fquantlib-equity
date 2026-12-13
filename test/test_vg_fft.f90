program test_vg_fft
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_variance_gamma, only: vg_result,vg_parameters,variance_gamma_strip
    use qf_vg_fft, only: vg_fft_info,variance_gamma_fft_strip,variance_gamma_fft_grid, &
        vg_fft_used,vg_fft_grid_error,vg_fft_moment,vg_fft_degenerate,vg_fft_bad_input
    implicit none
    real(dp), parameter :: s=100,r=.04_dp,q=.015_dp,df=exp(-r),qdf=exp(-q)
    real(dp) :: k(8),nan
    integer :: side(8)
    type(vg_result) :: a(8),b(8),c(8)
    type(vg_fft_info) :: info
    type(vg_parameters), parameter :: m=vg_parameters(.25_dp,.2_dp,-.15_dp), &
        heavy=vg_parameters(.40_dp,1.5_dp,.25_dp)
    k=[80._dp,100._dp,95._dp,100._dp,120._dp,120._dp,80._dp,101._dp]
    side=[1,1,-1,-1,1,-1,-1,1]
    call variance_gamma_fft_strip(side,s,k,1._dp,r,q,m,a,info,.01_dp)
    if (info%route/=vg_fft_used .or. info%transforms/=3 .or. any(a%status/=qf_ok)) error stop 'ordinary FFT route'
    b=variance_gamma_strip(side,s,k,1._dp,r,q,m)
    if (maxval(abs(a%price-b%price))>.001_dp) error stop 'ordinary strip versus quadrature'
    if (abs(a(2)%price-a(4)%price-(s*qdf-k(2)*df))>2.e-14_dp) error stop 'parity'
    call variance_gamma_fft_strip(side,10*s,10*k,1._dp,r,q,m,c,info,.1_dp)
    if (info%route/=vg_fft_used .or. maxval(abs(c%price-10*a%price))>2.e-12_dp) error stop 'currency scaling'
    call variance_gamma_fft_grid(side,s,k,1._dp,df,qdf,m,.004_dp,4096,c)
    if (any(c%status/=qf_ok) .or. abs(c(2)%price-10.91169873983258_dp)>3.e-10_dp) error stop 'fixed grid'
    call variance_gamma_fft_grid(side,s,k,1._dp,df,qdf,m,.004_dp,4095,c)
    if (any(c%status/=qf_invalid)) error stop 'reject non radix-two grid'

    call variance_gamma_fft_strip(side,s,k,1._dp,r,q,heavy,a,info,.01_dp)
    if (info%route/=vg_fft_moment .or. info%transforms/=0 .or. any(a%status/=qf_ok)) error stop 'moment guard'
    if (abs(a(2)%price-25.3429641_dp)>1.e-5_dp) error stop 'legal price on rejected contour'
    call variance_gamma_fft_grid(side,s,k,1._dp,df,qdf,heavy,.004_dp,4096,c)
    if (any(c%status/=qf_invalid)) error stop 'raw contour guard'
    call variance_gamma_fft_strip(side,s,k,1._dp/365,r,q,m,a,info,.001_dp)
    if (info%route/=vg_fft_grid_error .or. any(a%status/=qf_ok)) error stop 'short strip fallback'
    if (abs(a(2)%price-.126861_dp)>1.e-6_dp) error stop 'one-day call'
    call variance_gamma_fft_strip(side,s,k,0._dp,r,q,m,a,info)
    if (info%route/=vg_fft_degenerate .or. any(a%status/=qf_expired)) error stop 'expiry boundary'
    if (maxval(abs(a%price-max(0._dp,side*(s-k))))>0) error stop 'intrinsic'
    call variance_gamma_fft_strip(side,s,k,1._dp,r,q,vg_parameters(.25_dp,0._dp,.3_dp),a,info)
    if (info%route/=vg_fft_degenerate .or. any(a%status/=qf_ok)) error stop 'Black limit'
    nan=ieee_value(0._dp,ieee_quiet_nan)
    k(1)=nan
    call variance_gamma_fft_strip(side,s,k,1._dp,r,q,m,a,info,.01_dp)
    if (.not. ieee_is_nan(a(1)%price) .or. a(1)%status/=qf_invalid .or. any(a(2:)%status/=qf_ok)) error stop 'invalid row'
    call variance_gamma_fft_strip(side(:7),s,k,1._dp,r,q,m,a,info)
    if (info%route/=vg_fft_bad_input .or. any(a%status/=qf_invalid)) error stop 'misaligned inputs'
end program test_vg_fft

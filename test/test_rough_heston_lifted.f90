program test_rough_heston_lifted
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters,heston_price,heston_result
    use qf_rough_heston
    implicit none
    real(dp), parameter :: t=30/365._dp, k(4)=[97._dp,100._dp,103._dp,100._dp]
    integer, parameter :: sides(4)=[qf_call,qf_call,qf_call,qf_put],factors(4)=[8,20,40,80]
    ! QuantLib 1.44 analytic lifted engine (128 Fourier nodes, 512 time steps).
    real(dp), parameter :: ref(3,4)=reshape([4.235567173802764_dp,2.068951796728433_dp,.6334578880158938_dp, &
        4.231462541510762_dp,2.056940452548093_dp,.6208541717664734_dp, &
        4.230495101317878_dp,2.054159958983351_dp,.6179768015193869_dp, &
        4.230151000150107_dp,2.053174620469028_dp,.6169603645667887_dp],[3,4])
    type(rough_heston_parameters) :: m
    type(rough_heston_result) :: strip(4),adams(4),single
    type(heston_result) :: classical
    type(rough_heston_diagnostics) :: diag,other
    real(dp) :: previous,err,parity
    complex(dp) :: z,p,pc
    integer :: i
    m=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,adams,other,1024)
    if (any(adams%status/=qf_ok)) error stop 'Adams reference status'
    previous=huge(1._dp)
    parity=100*(exp(-.01_dp*t)-exp(-.03_dp*t))
    do i=1,size(factors)
        call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,strip,diag, &
                                      method=rough_heston_lifted,factors=factors(i))
        if (any(strip%status/=qf_ok).or.diag%used_adams_fallback.or.diag%method_used/=rough_heston_lifted) &
            error stop 'lifted status'
        if (diag%characteristic_evaluations/=129.or.diag%lifted_factors/=factors(i)) error stop 'strip diagnostics'
        if (maxval(abs(strip(:3)%price-ref(:,i)))>1.e-9_dp) error stop 'QuantLib v1.44 lift fixtures'
        if (abs(strip(2)%price-strip(4)%price-parity)>2.e-13_dp) error stop 'parity'
        err=maxval(abs(strip%price-adams%price))
        if (err>=previous) error stop 'factor refinement on reference fixture'
        previous=err
    end do
    if (previous>.001_dp) error stop 'final reference factor refinement'
    single=rough_heston_price(qf_call,100._dp,100._dp,t,.03_dp,.01_dp,m,method=rough_heston_lifted)
    if (single%status/=qf_ok.or.abs(single%price-ref(2,2))>1.e-9_dp) error stop 'default factor count'
    z=cmplx(2._dp,0._dp,dp)
    p=rough_heston_log_cf(z,t,m,method=rough_heston_lifted)
    pc=rough_heston_log_cf(-z,t,m,method=rough_heston_lifted)
    if (abs(p-conjg(pc))>1.e-13_dp.or.real(p,dp)>0) error stop 'CF symmetry'
    p=rough_heston_log_cf(cmplx(0._dp,-1._dp,dp),t,m,method=rough_heston_lifted)
    if (abs(p)>1.e-15_dp) error stop 'martingale normalization'
    p=rough_heston_log_cf(z,t,m,method=rough_heston_lifted,factors=0)
    if (.not.ieee_is_nan(real(p,dp))) error stop 'bad factor count'
    m%hurst=.5_dp
    call rough_heston_price_strip(sides,100._dp,k,1._dp,.03_dp,.01_dp,m,strip,diag, &
                                  time_steps=1024,method=rough_heston_lifted,factors=80)
    classical=heston_price(qf_call,100._dp,100._dp,1._dp,.03_dp,.01_dp,m%variance_model)
    if (strip(2)%status/=qf_ok.or.classical%status/=qf_ok.or.diag%lifted_factors/=1) error stop 'classical limit status'
    if (abs(strip(2)%price-classical%price)>1.e-4_dp) error stop 'classical Heston limit'
    print '(a,es12.4)', 'Lifted 80-factor gap on the short reference strip: ',previous
end program

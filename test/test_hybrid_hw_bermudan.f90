program test_hybrid_hw_bermudan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model,hybrid_hw_mc_result,hybrid_hw_european_strip
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan,hybrid_hw_bermudan_strip,hybrid_hw_bermudan_result
    use qf_bsm_hw_bermudan, only: bsm_hw_bermudan,hw_bermudan_result
    use qf_bsm_hull_white, only: bsm_hw_parameters
    implicit none
    integer, parameter :: sides(2)=[qf_put,qf_call]
    real(dp), parameter :: strikes(2)=[105._dp,90._dp]
    real(dp), parameter :: quantlib(2,2)=reshape([11.768577757638715_dp,16.218146784486482_dp, &
                                                12.515490484602788_dp,16.87945280226991_dp],[2,2])
    type(hybrid_hw_model) :: m
    type(hybrid_hw_bermudan_result) :: p(2),permuted(2),a
    type(hybrid_hw_mc_result) :: eu(2)
    type(hw_bermudan_result) :: gaussian
    type(exercise_schedule) :: empty,one,two,today
    integer :: stat,j
    real(dp) :: error,errmax,gaussian_gap

    call make_exercise_schedule([real(dp)::],empty,stat)
    if (stat/=qf_ok) error stop 'empty schedule'
    call make_exercise_schedule([1._dp],one,stat)
    if (stat/=qf_ok) error stop 'one exercise'
    call make_exercise_schedule([183._dp/365,1._dp],two,stat)
    if (stat/=qf_ok) error stop 'two exercises'
    call make_exercise_schedule([0._dp],today,stat)
    if (stat/=qf_ok) error stop 'valuation exercise'

    m=hybrid_hw_model(heston_parameters(.04_dp,1.3_dp,.045_dp,.34_dp,-.45_dp), &
        heston_hw_rate_parameters(.15_dp,.035_dp),.06_dp,.05_dp,-.5_dp,2._dp)
    p=hybrid_hw_bermudan_strip(sides,100._dp,strikes,m,empty,0,4096,48,42)
    call hybrid_hw_european_strip(sides,100._dp,strikes,m,4096,48,42,eu)
    if (any(p%status/=qf_ok) .or. any(p%price/=eu%price) .or. any(p%standard_error/=eu%standard_error)) &
        error stop 'expiry-only must reproduce raw European strip'
    if (any(p%premium/=0) .or. any(p%early_fraction/=0)) error stop 'expiry-only premium'

    p=hybrid_hw_bermudan_strip(sides,100._dp,strikes,m,two,2048,4096,64,19)
    permuted=hybrid_hw_bermudan_strip(sides(2:1:-1),100._dp,strikes(2:1:-1),m,two,2048,4096,64,19)
    if (any(p%status/=qf_ok) .or. any(p%price/=permuted(2:1:-1)%price)) error stop 'strip permutation'
    a=hybrid_hw_bermudan(qf_put,100._dp,105._dp,m,two,2048,4096,64,19)
    if (a%price/=p(1)%price) error stop 'scalar wrapper'

    m%equity%sigma=0
    m%equity%theta=m%equity%v0
    m%stock_rate_correlation=.4_dp
    a=hybrid_hw_bermudan(qf_put,100._dp,110._dp,m,one,36000,75000,24,314)
    gaussian=bsm_hw_bermudan(qf_put,100._dp,110._dp,2._dp,.06_dp,.05_dp, &
        bsm_hw_parameters(.2_dp,.15_dp,.035_dp,.4_dp),one,0,140000,314_int64)
    gaussian_gap=abs(a%price-gaussian%price)
    print '(a,3f13.6)', 'Constant vol Bermudan: LSM, Gaussian, gap ',a%price,gaussian%price,gaussian_gap
    if (a%status/=qf_ok .or. gaussian%status/=qf_ok .or. &
        gaussian_gap>3*sqrt(a%standard_error**2+gaussian%standard_error**2)+.035_dp) error stop 'Gaussian Bermudan limit'
    a=hybrid_hw_bermudan(qf_put,50._dp,200._dp,m,today,1024,4096,16,315)
    if (a%status/=qf_ok .or. a%price/=150 .or. a%standard_error/=0 .or. a%early_fraction/=1) &
        error stop 'exercise at valuation'
    a=hybrid_hw_bermudan(qf_put,100._dp,110._dp,m,one,0,1000,20,314)
    if (a%status/=qf_invalid) error stop 'no training'

    m%equity=heston_parameters(.04_dp,1.3_dp,.045_dp,.34_dp,-.45_dp)
    errmax=0
    do j=1,2
        m%stock_rate_correlation=j-1.5_dp
        p=hybrid_hw_bermudan_strip(sides,100._dp,strikes,m,two,50000,140000,120,555)
        if (any(p%status/=qf_ok) .or. any(p%early_fraction<=0) .or. any(p%early_fraction>=1)) error stop 'exercise status'
        if (any(p%premium<=0) .or. any(p%premium_error<=0)) error stop 'held-out premium'
        if (maxval(abs(p%price-p%european-p%premium))>2.e-12_dp) error stop 'premium identity'
        error=maxval(abs(p%price-quantlib(:,j)))
        errmax=max(errmax,error)
        print '(a,f5.2,a,6f12.5)', 'rho ',m%stock_rate_correlation,' MC, FD, price SE: ', &
            p%price,quantlib(:,j),p%standard_error
        print '(a,4f12.5)', 'Early fraction and paired premium: ',p%early_fraction,p%premium
        if (any(abs(p%price-quantlib(:,j))>3*p%standard_error+.06_dp)) error stop 'full model FD'
    end do
    print '(a,f12.6)', 'Maximum FD price gap: ',errmax
end program test_hybrid_hw_bermudan

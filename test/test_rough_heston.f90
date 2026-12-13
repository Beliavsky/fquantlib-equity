program test_rough_heston
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,black_price
    use qf_heston, only: heston_parameters,heston_price,heston_result
    use qf_rough_heston
    implicit none
    type(rough_heston_parameters) :: model
    type(rough_heston_result) :: q(6), single
    type(rough_heston_diagnostics) :: diag
    type(heston_result) :: classic
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp), parameter :: k(6)=[75._dp,100._dp,130._dp,75._dp,100._dp,130._dp]
    real(dp), parameter :: ts(3)=[.25_dp,1._dp,2._dp]
    ! Independent published benchmarks in QuantLib v1.44 test-suite/roughhestonmodel.cpp.
    real(dp), parameter :: ref(3,3)=reshape([25.762400_dp,3.793313_dp,.001586_dp, &
        28.394103_dp,8.336634_dp,.202295_dp,31.520600_dp,12.722717_dp,1.285820_dp],[3,3])
    complex(dp) :: cf
    real(dp) :: t,expected,worst
    integer :: i
    model=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    worst=0
    do i=1,3
        t=ts(i)
        call rough_heston_price_strip(side,100._dp,k,t,.03_dp,0._dp,model,q,diag)
        if (any(q%status/=qf_ok)) error stop 'strip status'
        if (diag%characteristic_evaluations/=129) error stop 'not reusing characteristic nodes'
        worst=max(worst,maxval(abs(q(:3)%price-ref(:,i))))
        if (worst>5.e-4_dp) error stop 'independent reference'
        if (maxval(abs(q(:3)%price-q(4:)%price-(100-exp(-.03_dp*t)*k(:3))))>3.e-13_dp) error stop 'parity'
        single=rough_heston_price(qf_call,100._dp,100._dp,t,.03_dp,0._dp,model)
        if (single%status/=qf_ok.or.abs(single%price-q(2)%price)>1.e-13_dp) error stop 'scalar strip agreement'
    end do
    cf=rough_heston_log_cf(cmplx(0._dp,-1._dp,dp),1._dp,model)
    if (abs(cf)>1.e-14_dp) error stop 'martingale moment'
    cf=rough_heston_log_cf(cmplx(0._dp,0._dp,dp),1._dp,model)
    if (abs(cf)>1.e-14_dp) error stop 'normalization'
    cf=rough_heston_log_cf(cmplx(3._dp,0._dp,dp),1._dp,model)
    if (abs(cf-conjg(rough_heston_log_cf(cmplx(-3._dp,0._dp,dp),1._dp,model)))>1.e-13_dp) error stop 'symmetry'
    single=rough_heston_price(qf_call,100._dp,95._dp,0._dp,.03_dp,0._dp,model)
    if (single%status/=qf_expired.or.single%price/=5) error stop 'expiry intrinsic'
    single=rough_heston_price(qf_call,100._dp,ieee_value(0._dp,ieee_quiet_nan),1._dp,.03_dp,0._dp,model)
    if (single%status/=qf_invalid) error stop 'reject nonfinite strike'
    single=rough_heston_price(qf_call,100._dp,100._dp,1._dp,.03_dp,0._dp,model,0)
    if (single%status/=qf_invalid) error stop 'reject invalid grid'
    model%hurst=.5_dp
    classic=heston_price(qf_call,100._dp,100._dp,1._dp,.03_dp,.01_dp,model%variance_model)
    single=rough_heston_price(qf_call,100._dp,100._dp,1._dp,.03_dp,.01_dp,model)
    if (single%status/=qf_ok.or.classic%status/=qf_ok.or.abs(single%price-classic%price)>1.e-4_dp) &
        error stop 'classical Heston limit'
    model%hurst=.1_dp
    model%variance_model%sigma=0
    single=rough_heston_price(qf_call,100._dp,100._dp,1._dp,.03_dp,.01_dp,model)
    expected=black_price(qf_call,100*exp(.02_dp),100._dp,exp(-.03_dp),.2_dp)
    if (single%status/=qf_ok.or.abs(single%price-expected)>1.e-4_dp) error stop 'Black constant-variance limit'
    print '(a,es13.5)', 'Max absolute error over 9 independent references: ',worst
end program

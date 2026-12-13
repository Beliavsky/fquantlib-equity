program h1_hw_demo
    use qf_equity, only: dp,qf_call,qf_ok
    use qf_heston, only: h1_hw_price,heston_result,heston_parameters,heston_hw_rate_parameters
    implicit none
    type(heston_parameters) :: p
    type(heston_hw_rate_parameters), parameter :: hw=heston_hw_rate_parameters(.01_dp,.01_dp)
    type(heston_result) :: independent,correlated
    real(dp), parameter :: vol_of_vol(*)=[.3_dp,.6_dp]
    integer :: j
    print '(a)', 'ATM call, 10 years, spot 100, r=2%, q=0%, stock-rate correlation 0 or +0.60'
    print '(a)', ' Vol-of-vol     Independent rates        H1-HW          Price lift'
    do j=1,size(vol_of_vol)
        p=heston_parameters(.05_dp,.3_dp,.05_dp,vol_of_vol(j),-.3_dp)
        independent=h1_hw_price(qf_call,100._dp,100._dp,10._dp,.02_dp,0._dp,p,hw,0._dp)
        correlated=h1_hw_price(qf_call,100._dp,100._dp,10._dp,.02_dp,0._dp,p,hw,.6_dp)
        if (independent%status/=qf_ok .or. correlated%status/=qf_ok) error stop 'pricing did not converge'
        print '(f10.2,4x,3f17.6)', p%sigma,independent%price,correlated%price,correlated%price-independent%price
    end do
end program h1_hw_demo

program bsm_hull_white_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_price
    implicit none
    type(bsm_hw_parameters) :: m
    type(bsm_hw_result) :: base,options(2)
    real(dp), parameter :: rho(3)=[-.6_dp,0._dp,.6_dp]
    integer :: j
    m=bsm_hw_parameters(.18_dp,.08_dp,0._dp,0._dp)
    base=bsm_hw_price(qf_call,100._dp,110._dp,7._dp,.04_dp,.015_dp,m)
    if (base%status/=qf_ok) error stop 'deterministic baseline failed'
    print '(a,f12.6)', 'Deterministic-rate call: ',base%price
    print '(a)',' Correlation       Call          Put      Call change   Effective vol'
    m%rate_vol=.015_dp
    do j=1,size(rho)
        m%correlation=rho(j)
        options=bsm_hw_price([qf_call,qf_put],100._dp,110._dp,7._dp,.04_dp,.015_dp,m)
        if (any(options%status/=qf_ok)) error stop 'Hull-White pricing failed'
        print '(f10.2,4f15.6)',rho(j),options(1)%price,options(2)%price, &
            options(1)%price-base%price,options(1)%effective_vol
    end do
end program

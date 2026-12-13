program test_heston_hw_mc
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_expired,qf_call,qf_put
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters,heston_hw_price,heston_result
    use qf_heston_hw_mc, only: heston_hw_mc_result,heston_hw_mc_strip
    implicit none
    real(dp), parameter :: strike(6)=[80._dp,100._dp,120._dp,80._dp,100._dp,120._dp]
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp), parameter :: rho(3)=[0._dp,-.6_dp,.6_dp],one_k(2)=[100._dp,100._dp]
    integer, parameter :: both(2)=[qf_call,qf_put]
    real(dp), parameter :: det_call(3)=[23.45357881_dp,19.81448778_dp,26.41088633_dp]
    real(dp), parameter :: det_put(3)=[11.27262142_dp,7.63353039_dp,14.22992893_dp]
    ! QuantLib 1.41, use the independently refined signed-correlation grid.
    real(dp), parameter :: fd(3)=[30.626296883730863_dp,29.1694573962231_dp,31.983495500191047_dp]
    type(heston_parameters) :: p
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_mc_result) :: out(6,3),coarse(2,3),det(2,3),repeat(2,3)
    type(heston_result) :: oracle
    integer :: j,k
    real(dp) :: mc_lift(3),lift_se(3),refinement,ratio

    p=heston_parameters(.09_dp,1.7_dp,.0225_dp,0._dp,-.3_dp)
    hw=heston_hw_rate_parameters(.22_dp,.03_dp)
    call heston_hw_mc_strip(both,100._dp,one_k,7._dp,.03_dp,.01_dp,p,hw,rho,2,1,7,det)
    if (any(det%status/=qf_ok) .or. any(det%paths/=0) .or. any(det%standard_error/=0)) error stop 'deterministic status'
    if (maxval(abs(det(1,:)%price-det_call))>1.e-8_dp .or. &
        maxval(abs(det(2,:)%price-det_put))>1.e-8_dp) error stop 'changing deterministic variance'
    call heston_hw_mc_strip(both,100._dp,one_k,7._dp,.03_dp,.01_dp,p,hw,[0._dp,-.99_dp,.6_dp],2,1,7,det)
    if (any(det%status/=qf_invalid)) error stop 'non PSD correlation matrix'
    call heston_hw_mc_strip(both,90._dp,one_k,0._dp,.03_dp,.01_dp,p,hw,rho,2,1,7,det)
    if (any(det%status/=qf_expired) .or. any(det(2,:)%price/=10) .or. any(det%paired_change/=0)) error stop 'expiry'

    p=heston_parameters(.05_dp,.3_dp,.05_dp,.6_dp,-.3_dp)
    hw=heston_hw_rate_parameters(.01_dp,.01_dp)
    call heston_hw_mc_strip(side,100._dp,strike,10._dp,.02_dp,0._dp,p,hw,rho,65536,512,42,out)
    call heston_hw_mc_strip(both,100._dp,one_k,10._dp,.02_dp,0._dp,p,hw,rho,32768,256,42,coarse)
    if (any(out%status/=qf_ok) .or. any(coarse%status/=qf_ok)) error stop 'simulation status'
    do k=1,3
        if (maxval(abs(out(:3,k)%price-out(4:,k)%price-(100-strike(:3)*exp(-.2_dp))))>1.e-12_dp) error stop 'parity'
        if (any(out(:3,k)%paired_change/=out(4:,k)%paired_change)) error stop 'put/call common-path lift'
    end do
    if (any(out(:,2)%paired_change>=0) .or. any(out(:,3)%paired_change<=0)) error stop 'signed monotonicity'
    do j=1,6
        oracle=heston_hw_price(side(j),100._dp,strike(j),10._dp,.02_dp,0._dp,p,hw)
        if (oracle%status/=qf_ok .or. abs(out(j,1)%price-oracle%price)>4*out(j,1)%standard_error+.025_dp) &
            error stop 'zero correlation analytic limit'
    end do
    mc_lift=out(2,:)%paired_change
    lift_se=out(2,:)%paired_error
    refinement=maxval(abs(coarse(1,:)%paired_change-mc_lift))
    ratio=maxval(lift_se(2:)/sqrt(out(2,1)%standard_error**2+out(2,2:)%standard_error**2))
    print '(a,3f13.6)', 'MC ATM prices: ',out(2,:)%price
    print '(a,3f13.6)', 'Signed lifts: ',mc_lift
    print '(a,3f13.6)', 'Paired errors: ',lift_se
    print '(a,3f13.6)', 'FD lifts: ',fd-fd(1)
    print '(a,2f13.6)', 'Max refinement change and paired/independent SE ratio: ',refinement,ratio
    if (any(abs(out(2,:)%price-fd)>4*out(2,:)%standard_error+.025_dp)) error stop 'FD price'
    if (any(abs(mc_lift-(fd-fd(1)))>4*lift_se+.025_dp)) error stop 'FD correlation lift'
    if (refinement>.040_dp .or. ratio>.25_dp) error stop 'refinement or variance reduction'
    call heston_hw_mc_strip(both,100._dp,one_k,10._dp,.02_dp,0._dp,p,hw,rho,32768,256,42,repeat)
    if (any(repeat%price/=coarse%price) .or. any(repeat%paired_change/=coarse%paired_change)) error stop 'reproducibility'
end program test_heston_hw_mc

program test_heston_hw_fd
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters,heston_result,heston_hw_price,heston_price
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_price,bsm_hw_result
    use qf_heston_hw_fd
    use qf_exercise
    implicit none
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: a(3),b(3),e,p,u,neg,pos,coarse
    type(heston_result) :: ref
    type(bsm_hw_result) :: bsm
    type(exercise_schedule) :: berm,empty
    real(dp), parameter :: k(3)=[85._dp,100._dp,115._dp],r=.035_dp,q=.018_dp
    real(dp) :: maxerr,parity
    integer :: j,st
    m=heston_parameters(.05_dp,1.1_dp,.045_dp,.38_dp,-.55_dp)
    hw=heston_hw_rate_parameters(.09_dp,.018_dp)
    call heston_hw_fd_price_strip(qf_call,100._dp,k,1._dp,r,q,m,hw,0._dp,a,113,29,19,80)
    call heston_hw_fd_price_strip(qf_put,100._dp,k,1._dp,r,q,m,hw,0._dp,b,113,29,19,80)
    if (any(a%status/=qf_ok).or.any(b%status/=qf_ok)) error stop 'baseline grid'
    maxerr=0
    parity=0
    do j=1,3
        ref=heston_hw_price(qf_call,100._dp,k(j),1._dp,r,q,m,hw)
        if (ref%status/=qf_ok) error stop 'Fourier reference status'
        maxerr=max(maxerr,abs(a(j)%price-ref%price))
        parity=max(parity,abs(a(j)%price-b(j)%price-100*exp(-q)+k(j)*exp(-r)))
    end do
    if (maxerr>.025_dp.or.parity>.001_dp) error stop 'European Fourier or parity check'
    if (any(a(2:)%price>=a(:2)%price).or.any(b(2:)%price<=b(:2)%price)) error stop 'strike monotonicity'
    coarse=heston_hw_fd_price(qf_call,100._dp,100._dp,1._dp,r,q,m,hw,0._dp,65,17,13,48)
    ref=heston_hw_price(qf_call,100._dp,100._dp,1._dp,r,q,m,hw)
    if (coarse%status/=qf_ok.or.abs(a(2)%price-ref%price)>=abs(coarse%price-ref%price)) error stop 'refinement'
    neg=heston_hw_fd_price(qf_call,100._dp,100._dp,2._dp,r,q,m,hw,-.6_dp,81,23,15,64)
    pos=heston_hw_fd_price(qf_call,100._dp,100._dp,2._dp,r,q,m,hw,+.6_dp,81,23,15,64)
    if (neg%status/=qf_ok.or.pos%status/=qf_ok.or.pos%price-neg%price<.4_dp) error stop 'signed covariance'
    e=heston_hw_fd_price(qf_call,100._dp,100._dp,1._dp,r,q,m,heston_hw_rate_parameters(.09_dp,0._dp),0._dp,97,25,7,72)
    ref=heston_price(qf_call,100._dp,100._dp,1._dp,r,q,m)
    if (e%status/=qf_ok.or.ref%status/=qf_ok.or.abs(e%price-ref%price)>.023_dp) error stop 'zero rate volatility'
    m=heston_parameters(.04_dp,1.1_dp,.04_dp,0._dp,-.55_dp)
    e=heston_hw_fd_price(qf_call,100._dp,100._dp,1._dp,r,q,m,hw,-.6_dp,111,25,19,80)
    bsm=bsm_hw_price(qf_call,100._dp,100._dp,1._dp,r,q,bsm_hw_parameters(.2_dp,.09_dp,.018_dp,-.6_dp))
    if (e%status/=qf_ok.or.bsm%status/=qf_ok.or.abs(e%price-bsm%price)>.015_dp) error stop 'BSM–HW limit'
    m=heston_parameters(.05_dp,1.1_dp,.045_dp,.38_dp,-.55_dp)
    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],berm,st)
    if (st/=qf_ok) error stop 'valid schedule'
    call make_exercise_schedule([real(dp)::],empty,st)
    if (st/=qf_ok) error stop 'valid empty schedule'
    e=heston_hw_fd_price(qf_put,100._dp,105._dp,1._dp,r,q,m,hw,-.4_dp,89,25,17,64)
    p=heston_hw_fd_price(qf_put,100._dp,105._dp,1._dp,r,q,m,hw,-.4_dp,89,25,17,64,exercise=empty)
    if (p%status/=qf_ok.or.e%status/=qf_ok.or.p%price/=e%price) error stop 'empty schedule equivalence'
    p=heston_hw_fd_price(qf_put,100._dp,105._dp,1._dp,r,q,m,hw,-.4_dp,89,25,17,64,exercise=berm)
    u=heston_hw_fd_price(qf_put,100._dp,105._dp,1._dp,r,q,m,hw,-.4_dp,89,25,17,64,american=.true.)
    if (p%status/=qf_ok.or.u%status/=qf_ok.or.p%exercise_steps/=3.or.u%exercise_steps/=64) error stop 'exercise steps'
    if (u%price<p%price.or.p%price<=e%price.or.p%price<5) error stop 'early exercise ordering'
    u=heston_hw_fd_price(qf_put,100._dp,105._dp,1._dp,r,q,m,hw,.9_dp)
    if (u%status/=qf_invalid) error stop 'non-PSD correlation accepted'
    u=heston_hw_fd_price(qf_put,100._dp,105._dp,0._dp,r,q,m,hw,0._dp)
    if (u%status/=qf_expired.or.u%price/=5) error stop 'expiry'
    print '(a,f10.6,a,f10.6)', 'Three-factor Fourier gap ',maxerr,'; parity gap ',parity
end program

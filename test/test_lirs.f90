program test_lirs
    use qf_equity
    implicit none
    type(iv_result) :: b
    type(lirs_iv_result) :: v
    real(dp) :: p,t,r,k,f,d
    integer :: i,nfast,tail
    t=1._dp/365
    r=-log(.97_dp)/t
    p=9.80454738428e-17_dp
    v=bsm_implied_vol_lirs(qf_put,100._dp*.97_dp,92._dp,t,r,0._dp,p)
    if (.not.v%used_brent.or.v%iv%status/=qf_ill_conditioned) error stop 'direct tiny OTM put fallback'
    if (abs(v%iv%vol-.2_dp)>1.e-10_dp) error stop 'tail IV'
    if (abs(v%iv%price_error)>1.e-10_dp*p) error stop 'tiny OTM premium lost'
    v=bsm_implied_vol_lirs(qf_call,100._dp*.97_dp,92._dp,t,r,0._dp,black_price(qf_call,100._dp,92._dp,.97_dp,0._dp))
    b=bsm_implied_vol(qf_call,100._dp*.97_dp,92._dp,t,r,0._dp,black_price(qf_call,100._dp,92._dp,.97_dp,0._dp))
    if (v%iv%status/=b%status) error stop 'rounded ITM quote handling'
    nfast=0
    do i=1,120
        t=.01_dp+.01_dp*i
        r=.02_dp
        f=100*exp(r*t)
        d=exp(-r*t)
        k=f*(.8_dp+.004_dp*i)
        tail=merge(qf_put,qf_call,k<f)
        p=black_price(tail,f,k,d,.25_dp*sqrt(t))
        b=bsm_implied_vol(tail,100._dp,k,t,r,0._dp,p)
        v=bsm_implied_vol_lirs(tail,100._dp,k,t,r,0._dp,p)
        if (b%status/=v%iv%status) error stop 'status parity'
        if (b%status==qf_ok.and.abs(v%iv%vol-b%vol)>1.e-10_dp) error stop 'LiRS vs Brent'
        if (.not.v%used_brent) nfast=nfast+1
    end do
    if (nfast<90) error stop 'fast solver not exercised'
    v=bsm_implied_vol_lirs(qf_put,100._dp,100._dp,1._dp,0._dp,0._dp,0._dp)
    if (v%iv%status/=qf_at_lower.or.v%used_brent) error stop 'zero value boundary'
    v=bsm_implied_vol_lirs(qf_put,100._dp,100._dp,1._dp,0._dp,0._dp,100._dp)
    if (v%iv%status/=qf_at_upper.or.v%used_brent) error stop 'upper boundary'
    v=bsm_implied_vol_lirs(qf_put,100._dp,100._dp,1._dp,0._dp,0._dp,-1._dp)
    if (v%iv%status/=qf_outside_bounds.or.v%used_brent) error stop 'outside bounds'
end program test_lirs

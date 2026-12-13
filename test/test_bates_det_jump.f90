program test_bates_det_jump
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_bates
    implicit none
    real(dp), parameter :: s=100._dp,r=.06_dp,q=.06_dp
    integer, parameter :: side(6)=[qf_call,qf_put,qf_call,qf_put,qf_call,qf_put]
    real(dp), parameter :: k(6)=[75._dp,75._dp,100._dp,100._dp,125._dp,125._dp]
    type(heston_parameters) :: h
    type(bates_jump_intensity) :: front,back,flat,p
    type(heston_result) :: a(6),b(6),scalar(6),c
    integer(int64) :: evals
    integer :: falls

    front=bates_jump_intensity(4._dp,4._dp,.3_dp)
    back=bates_jump_intensity(.2_dp,4._dp,1.5359212946980743_dp)
    h=heston_parameters(.04_dp,1.3_dp,.045_dp,.45_dp,-.65_dp)
    if (abs(bates_cumulative_intensity(1._dp,front)-1.2080580340279208_dp)>1.e-14_dp) error stop 'front count'
    if (abs(bates_cumulative_intensity(1._dp,back)-bates_cumulative_intensity(1._dp,front))>1.e-14_dp) &
        error stop 'equal terminal count'
    if (abs(bates_cumulative_intensity(.5_dp,back)-.4791796453744652_dp)>1.e-14_dp) error stop 'midyear count'
    p=bates_jump_intensity(0._dp,1.e-8_dp,2._dp)
    if (abs(bates_cumulative_intensity(1._dp/365,p)/7.506098705129425e-14_dp-1)>5.e-14_dp) error stop 'tiny decay'
    p=bates_jump_intensity(0._dp,4._dp,2._dp)
    if (abs(bates_cumulative_intensity(.5_dp,p)-.5676676416183064_dp)>1.e-14_dp) error stop 'zero initial'
    p=bates_jump_intensity(1.5_dp,0._dp,9._dp)
    if (bates_mean_intensity(1._dp,p)/=1.5_dp.or.bates_cumulative_intensity(0._dp,p)/=0) error stop 'zero decay'
    flat=bates_jump_intensity(1.5_dp,4._dp,1.5_dp)
    if (bates_mean_intensity(20._dp,flat)/=1.5_dp) error stop 'constant profile'
    a=bates_det_jump_price(side,s,k,1._dp,r,q,h,p,-.12_dp,.18_dp)
    b=bates_price(side,s,k,1._dp,r,q,h,bates_jumps(1.5_dp,-.12_dp,.18_dp))
    if (any(a%status/=qf_ok).or.any(a%price/=b%price)) error stop 'constant normal regression'
    a=bates_double_exp_det_jump_price(side,s,k,1._dp,r,q,h,flat,.08_dp,.23_dp,.25_dp)
    b=bates_double_exp_price(side,s,k,1._dp,r,q,h,bates_double_exp_jumps(1.5_dp,.08_dp,.23_dp,.25_dp))
    if (any(a%status/=qf_ok).or.any(a%price/=b%price)) error stop 'constant double exponential regression'

    call bates_det_jump_price_strip(side,s,k,1._dp,r,q,h,front,-.12_dp,.18_dp,a,evals,falls)
    call bates_det_jump_price_strip(side,s,k,1._dp,r,q,h,back,-.12_dp,.18_dp,b,evals,falls)
    if (any(a%status/=qf_ok).or.any(b%status/=qf_ok).or.maxval(abs(a%price-b%price))>1.e-9_dp) &
        error stop 'matched annual normal strip'
    call bates_double_exp_det_jump_price_strip(side,s,k,.5_dp,r,q,h,front,.08_dp,.23_dp,.25_dp,a,evals,falls)
    scalar=bates_double_exp_det_jump_price(side,s,k,.5_dp,r,q,h,front,.08_dp,.23_dp,.25_dp)
    call bates_double_exp_det_jump_price_strip(side,s,k,.5_dp,r,q,h,back,.08_dp,.23_dp,.25_dp,b,evals,falls, &
                                               fast_quadrature=.true.)
    if (any(a%status/=qf_ok).or.any(b%status/=qf_ok).or.any(scalar%status/=qf_ok)) error stop 'double exp strip status'
    if (a(3)%price-b(3)%price<1.or.maxval(abs(a%price-scalar%price))>2.e-8_dp) error stop 'midyear double exp'
    if (abs(a(1)%price-a(2)%price-(s-k(1))*exp(-r*.5_dp))>1.e-11_dp) error stop 'put-call parity'
    c=bates_det_jump_price(qf_call,s,90._dp,0._dp,r,q,h,front,-.12_dp,.18_dp)
    if (c%status/=qf_expired.or.c%price/=10) error stop 'expiry'
    p=bates_jump_intensity(1._dp,-1._dp,1._dp)
    c=bates_det_jump_price(qf_call,s,100._dp,1._dp,r,q,h,p,-.12_dp,.18_dp)
    if (c%status/=qf_invalid.or..not.ieee_is_nan(c%price)) error stop 'invalid intensity'
    print '(a)', 'Deterministic Bates intensity: zero decay, mass, parity, and held-out expiry passed.'
end program

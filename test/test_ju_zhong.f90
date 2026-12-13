program test_ju_zhong
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,qf_invalid,qf_at_lower,qf_expired,iv_result,bsm_result,bsm_price_greeks
    use qf_ju_zhong
    use qf_baw, only: baw_price,baw_strip,baw_result
    use qf_american_approx_iv, only: approx_implied_vol
    implicit none
    integer, parameter :: n=297
    real(dp), parameter :: k(5)=[80._dp,90._dp,100._dp,110._dp,120._dp]
    integer, parameter :: side(5)=[qf_put,qf_call,qf_put,qf_call,qf_call]
    type(ju_zhong_result) :: j,scaled,strip(5),bad(5)
    type(baw_result) :: b(5),scalar
    type(iv_result) :: iv
    type(bsm_result) :: euro
    integer :: i,st,u,d,grp,option_side,solves
    real(dp) :: s,strike,t,r,q,v,reference(3),qd,slope,err(3)
    open(newunit=u,file='fixtures/american_ju_zhong_quantlib_144.csv',status='old',action='read')
    read(u,*)
    err=0
    do i=1,n
        read(u,*,iostat=st) option_side,s,strike,d,r,q,v,grp,reference,qd,slope
        if (st/=0) error stop 'missing fixture row'
        t=d/365._dp
        j=ju_zhong_price(option_side,s,strike,t,r,q,v)
        if (j%status/=qf_ok) then
            print *,i,option_side,s,strike,t,r,q,v,j%status
            error stop 'Ju price or Greek unavailable'
        end if
        err=max(err,abs([j%price,j%delta,j%gamma]-reference))
    end do
    close(u)
    print '(a,3es14.5)', 'Max QuantLib 1.44 differences (price, delta, gamma): ',err
    if (any(err>[5.e-8_dp,5.e-8_dp,5.e-8_dp])) error stop 'QuantLib Ju comparison'
    call ju_zhong_strip(side,100._dp,k,1._dp,.05_dp,.03_dp,.25_dp,strip,solves)
    if (solves/=2.or.any(strip%status/=qf_ok)) error stop 'shared Ju solves'
    call ju_zhong_strip(side,100._dp,k,1._dp,.05_dp,.03_dp,.25_dp,bad(:4),solves)
    if (solves/=0.or.any(bad(:4)%status/=qf_invalid)) error stop 'shape mismatch'
    call ju_zhong_strip(side,100._dp,k,1._dp,.05_dp,0._dp,.25_dp,bad,solves)
    if (solves/=1.or.any(bad%status/=qf_ok)) error stop 'no boundary in European branch'
    b=baw_strip(side,100._dp,k,1._dp,.05_dp,.03_dp,.25_dp)
    do i=1,size(k)
        j=ju_zhong_price(side(i),100._dp,k(i),1._dp,.05_dp,.03_dp,.25_dp)
        scaled=ju_zhong_price(side(i),1000._dp,10*k(i),1._dp,.05_dp,.03_dp,.25_dp)
        scalar=baw_price(side(i),100._dp,k(i),1._dp,.05_dp,.03_dp,.25_dp)
        if (j%status/=qf_ok.or.scaled%status/=qf_ok.or.b(i)%status/=scalar%status) error stop 'scalar status'
        if (abs(j%price-strip(i)%price)>1.e-12_dp.or.abs(j%price-scaled%price/10)>1.e-12_dp.or. &
            abs(j%delta-scaled%delta)>1.e-12_dp.or.abs(j%gamma-10*scaled%gamma)>1.e-12_dp.or. &
            abs(b(i)%price-scalar%price)>1.e-12_dp) error stop 'shared pricing/scaling'
    end do
    j=ju_zhong_price(qf_call,100._dp,100._dp,1._dp,0._dp,.05_dp,.2_dp)
    if (j%status/=qf_ok.or.j%branch/=ju_continue.or.abs(j%price-6.09037_dp)>.04_dp) &
        error stop 'zero-rate dividend call vs refined CRR'
    iv=approx_implied_vol(qf_call,100._dp,100._dp,1._dp,0._dp,.05_dp,j%price)
    if (iv%status/=qf_ok.or.abs(iv%vol-.2_dp)>1.e-9_dp) error stop 'Ju IV round trip'
    j=ju_zhong_price(qf_call,100._dp,60._dp,3._dp,.03_dp,.02_dp,.1_dp)
    if (j%status/=qf_ok.or.j%branch/=ju_exercise.or.j%price/=40.or.j%delta/=1.or.j%gamma/=0) error stop 'exercise floor'
    iv=approx_implied_vol(qf_call,100._dp,60._dp,3._dp,.03_dp,.02_dp,j%price)
    if (iv%status/=qf_at_lower.or..not.ieee_is_nan(iv%vol)) error stop 'flat quote is not zero IV'
    j=ju_zhong_price(qf_call,220._dp,100._dp,2._dp,-.20_dp,-.10_dp,0._dp)
    if (j%status/=ju_negative_rate.or..not.ieee_is_nan(j%price)) error stop 'no endpoint shortcut at negative rates'
    j=ju_zhong_price(qf_call,100._dp,100._dp,1._dp,-.02_dp,-.03_dp,.2_dp)
    euro=bsm_price_greeks(qf_call,100._dp,100._dp,1._dp,-.02_dp,-.03_dp,.2_dp)
    if (j%status/=qf_ok.or.j%branch/=ju_european.or.abs(j%price-euro%price)>1.e-12_dp) &
        error stop 'negative-rate European identity'
    iv=approx_implied_vol(qf_call,100._dp,100._dp,1._dp,-.02_dp,-.03_dp,j%price)
    if (iv%status/=qf_ok.or.abs(iv%vol-.2_dp)>1.e-9_dp) error stop 'signed-rate European IV'
    j=ju_zhong_price(qf_put,100._dp,100._dp,0._dp,.03_dp,.03_dp,.2_dp)
    if (j%status/=qf_expired.or.j%price/=0.or..not.ieee_is_nan(j%delta)) error stop 'expiry kink'
end program

program test_qdfp_iv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,qf_at_lower,qf_outside_bounds,qf_expired,qf_invalid,qf_ill_conditioned
    use qf_qdfp, only: qdfp_price,qdfp_result,qdfp_domain
    use qf_qdfp_iv
    implicit none
    integer, parameter :: n=6
    integer, parameter :: side(n)=[qf_call,qf_put,qf_put,qf_call,qf_call,qf_put]
    real(dp), parameter :: k(n)=[95._dp,102._dp,115._dp,99._dp,100._dp,100._dp]
    real(dp), parameter :: t(n)=[.5_dp,.25_dp,2._dp,7._dp/365,1._dp,1.5_dp]
    real(dp), parameter :: q(n)=[.03_dp,.01_dp,.09_dp,.02_dp,0._dp,.02_dp]
    real(dp), parameter :: v(n)=[.26_dp,.35_dp,.44_dp,.18_dp,.2_dp,.25_dp]
    type(qdfp_iv_result) :: warm(n),cold(n),a
    type(qdfp_result) :: target(n),l,h
    integer :: i
    target=qdfp_price(side,100._dp,k,t,.04_dp,q,v)
    if (any(target%status/=qf_ok)) error stop 'native price targets'
    warm=qdfp_implied_vol(side,100._dp,k,t,.04_dp,q,target%price)
    cold=qdfp_implied_vol(side,100._dp,k,t,.04_dp,q,target%price,seeded=.false.)
    if (any(warm%status/=qf_ok).or.any(cold%status/=qf_ok)) then
        print *,warm%status,cold%status
        error stop 'inversion failed'
    end if
    if (any(warm%vol_lo>v).or.any(warm%vol_hi<v).or.any(cold%vol_lo>v).or.any(cold%vol_hi<v)) &
        error stop 'known true vol outside numerical bracket'
    if (any(abs(warm%vol-v)>.00025_dp).or.any(abs(cold%vol-v)>.00025_dp)) error stop 'vol midpoint tolerance'
    do i=1,n
        l=qdfp_price(side(i),100._dp,k(i),t(i),.04_dp,q(i),warm(i)%vol_lo)
        h=qdfp_price(side(i),100._dp,k(i),t(i),.04_dp,q(i),warm(i)%vol_hi)
        if (l%status/=qf_ok.or.h%status/=qf_ok) error stop 'fresh bracket prices'
        if (l%price>target(i)%price.or.h%price<target(i)%price) error stop 'price bracket inconsistency'
        if (max(target(i)%price-l%price,h%price-target(i)%price)>1.e-5_dp*max(100._dp,k(i))) &
            error stop 'price envelope tolerance'
    end do
    if (.not.any(warm%route==qdiv_seed_confirmed)) error stop 'fast route not exercised'
    if (any(cold%route/=qdiv_full)) error stop 'cold route'
    print '(a,6i4)', 'Warm QdFp evaluations:', warm%positive_vol_evals
    print '(a,6i4)', 'Cold QdFp evaluations:', cold%positive_vol_evals
    a=qdfp_implied_vol(qf_put,50._dp,100._dp,1._dp,.04_dp,.02_dp,50._dp)
    if (a%status/=qf_at_lower.or.a%positive_vol_evals/=0.or..not.ieee_is_nan(a%vol)) error stop 'intrinsic IV'
    ! A QuantLib high-precision quote just above exercise: native QdFp
    ! has apparent roots near both 18.74% and 25.68% on this input.
    a=qdfp_implied_vol(qf_put,57.381848766594899_dp,100._dp,1._dp,.07_dp,.10_dp,42.618151939014957_dp)
    if (a%status/=qf_ill_conditioned.or.a%positive_vol_evals/=0.or..not.ieee_is_nan(a%vol)) &
        error stop 'do not report an IV on the numerical exercise floor'
    a=qdfp_implied_vol(qf_put,50._dp,100._dp,1._dp,.04_dp,.02_dp,49._dp)
    if (a%status/=qf_outside_bounds.or.a%positive_vol_evals/=0) error stop 'below lower bound'
    a=qdfp_implied_vol(qf_call,100._dp,100._dp,1._dp,.04_dp,.02_dp,120._dp)
    if (a%status/=qf_outside_bounds.or.a%positive_vol_evals/=0) error stop 'above upper bound'
    a=qdfp_implied_vol(qf_call,100._dp,100._dp,1._dp,.04_dp,.02_dp,95._dp,max_vol=.22_dp)
    if (a%status/=qf_outside_bounds.or.a%positive_vol_evals/=1) error stop 'above volatility cap'
    a=qdfp_implied_vol(qf_call,100._dp,100._dp,1._dp,-.04_dp,.02_dp,7._dp)
    if (a%status/=qdfp_domain.or.a%positive_vol_evals/=0) error stop 'negative-rate scope'
    a=qdfp_implied_vol(qf_call,100._dp,100._dp,0._dp,.04_dp,.02_dp,0._dp)
    if (a%status/=qf_expired.or.a%positive_vol_evals/=0) error stop 'expired IV'
    a=qdfp_implied_vol(qf_call,100._dp,100._dp,1._dp,.04_dp,.02_dp,8._dp,vol_tol=0._dp)
    if (a%status/=qf_invalid.or.a%positive_vol_evals/=0) error stop 'invalid tolerance'
end program

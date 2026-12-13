program test_essvi_short_end
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_ssvi, only: essvi_fit_result,ssvi_price,evaluate_essvi
    use qf_dupire, only: dupire_result,dupire_outside_domain,essvi_local_vol,dupire_from_derivatives
    use qf_essvi_short_end_demo, only: short_end_demo,short_end_demo_result
    implicit none
    real(dp), parameter :: times(2)=[.75_dp,1.125_dp],lo(2)=[-.55_dp,-.4_dp],hi(2)=[.55_dp,.6_dp]
    real(dp), parameter :: k=.23_dp,t=.30_dp,a=.8_dp,h=1.e-4_dp
    real(dp), parameter :: exact_euro=7.38783726_dp,exact_berm(3)=[8.03175417_dp,7.71268786_dp,7.48026209_dp]
    real(dp) :: w1,wm,wp,u,lambda,nan
    type(essvi_fit_result) :: fit
    type(ssvi_price) :: anchor
    type(dupire_result) :: lhs,rhs,old,origin,mid,witness
    type(short_end_demo_result) :: demo

    fit%theta=[.048_dp,.081_dp]
    fit%rho=[-.55_dp,-.42_dp]
    fit%eta=.53_dp
    fit%gamma=.29_dp
    fit%status=qf_ok
    lhs=essvi_local_vol(fit,times,lo,hi,t,k)
    if (lhs%status/=dupire_outside_domain) error stop 'short end must be opt-in'
    origin=essvi_local_vol(fit,times,lo,hi,0._dp,k,short_end_clock=a)
    mid=essvi_local_vol(fit,times,lo,hi,t,k,short_end_clock=a)
    if (origin%status/=qf_ok .or. mid%status/=qf_ok) error stop 'missing short-end result'
    if (origin%total_variance/=0 .or. origin%time_side/=1 .or. origin%local_variance<=0) error stop 'origin limit'
    lhs=essvi_local_vol(fit,times,lo,hi,times(1),k,-1,a)
    rhs=essvi_local_vol(fit,times,lo,hi,times(1),k,1,a)
    old=essvi_local_vol(fit,times,lo,hi,times(1),k)
    if (any([lhs%status,rhs%status,old%status]/=qf_ok)) error stop 'missing knot sides'
    if (lhs%time_side/=-1 .or. rhs%time_side/=1 .or. rhs%local_variance/=old%local_variance) error stop 'knot sides'
    anchor=evaluate_essvi(fit,1,k)
    w1=anchor%variance
    if (abs(lhs%total_variance-w1)>1.e-14_dp .or. abs(rhs%total_variance-w1)>1.e-14_dp) error stop 'first anchor'
    if (abs(lhs%calendar_derivative-w1/times(1)*(1-a))>1.e-13_dp) error stop 'left derivative'
    anchor=evaluate_essvi(fit,1,k-h)
    wm=anchor%variance
    anchor=evaluate_essvi(fit,1,k+h)
    wp=anchor%variance
    u=t/times(1)
    lambda=u*(1+a*(1-u))
    witness=dupire_from_derivatives(k,lambda*w1,w1/times(1)*(1+a*(1-2*u)), &
        lambda*(wp-wm)/(2*h),lambda*(wp+wm-2*w1)/h**2)
    if (witness%status/=qf_ok .or. abs(mid%volatility-witness%volatility)>1.e-8_dp) error stop 'short-end Dupire'
    lhs=essvi_local_vol(fit,times,lo,hi,1.e-15_dp,k,short_end_clock=a)
    if (lhs%status/=qf_ok .or. abs(lhs%volatility-origin%volatility)>1.e-12_dp) error stop 'small time limit'
    lhs=essvi_local_vol(fit,times,lo,hi,t,.56_dp,short_end_clock=a)
    if (lhs%status/=dupire_outside_domain) error stop 'no wing completion'
    lhs=essvi_local_vol(fit,times,lo,hi,times(1),-.5_dp,-1,a)
    rhs=essvi_local_vol(fit,times,lo,hi,times(1),-.5_dp,1,a)
    if (lhs%status/=qf_ok .or. rhs%status/=dupire_outside_domain) error stop 'side-specific strike range'
    lhs=essvi_local_vol(fit,times,lo,hi,t,k,short_end_clock=1._dp)
    nan=ieee_value(0._dp,ieee_quiet_nan)
    rhs=essvi_local_vol(fit,times,lo,hi,t,k,short_end_clock=nan)
    if (lhs%status/=qf_invalid .or. rhs%status/=qf_invalid) error stop 'invalid clock'
    lhs=essvi_local_vol(fit,times,lo,hi,-t,k,short_end_clock=a)
    if (lhs%status/=dupire_outside_domain) error stop 'negative time'

    demo=short_end_demo()
    if (demo%status/=qf_ok) error stop 'FD benchmark failed'
    if (demo%fit_rms>2.e-7_dp) error stop 'synthetic calibration did not recover quotes'
    if (any(demo%max_error(2,:)>=demo%max_error(1,:)) .or. maxval(demo%max_error(2,:))>.003_dp) &
        error stop 'fitted European prices'
    if (maxval(abs(demo%european-exact_euro))>.002_dp) error stop 'European deterministic variance oracle'
    if (maxval(abs(demo%bermudan-exact_berm))>.002_dp) error stop 'Bermudan integration oracle'
    print '(a)','Short-end eSSVI: analytic limit, knot sides, restricted strikes and price oracles passed.'
end program

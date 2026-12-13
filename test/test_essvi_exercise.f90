program test_essvi_exercise
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_ssvi, only: essvi_fit_result,ssvi_price,evaluate_essvi
    use qf_dupire, only: dupire_outside_domain
    use qf_essvi_exercise, only: essvi_exercise_strip,essvi_exercise_strip_result
    implicit none
    real(dp), parameter :: s=100._dp,r=.075_dp,q=.09_dp,times(*)=[.375_dp,.75_dp], &
        lo(*)=[-.24_dp,-.24_dp],hi(*)=[.24_dp,.24_dp],k(*)=[85._dp,100._dp,115._dp,85._dp,100._dp,115._dp]
    integer, parameter :: side(*)=[qf_put,qf_put,qf_put,qf_call,qf_call,qf_call]
    real(dp), parameter :: euro_exact(*)=[8.320573391943014_dp,7.263067388339827_dp], &
        berm_exact(*)=[8.334133833880264_dp,7.359235284336868_dp], &
        quantlib_american(*)=[8.357411299253084_dp,7.474932680599833_dp]
    real(dp) :: dates(31),f,pv,target
    integer :: j
    type(essvi_fit_result) :: fit
    type(essvi_exercise_strip_result) :: flat,empty,one,dense,bad
    type(ssvi_price) :: reference

    fit%status=qf_ok
    fit%theta=.24_dp**2*times
    fit%rho=[0._dp,0._dp]
    fit%eta=0
    fit%gamma=0
    flat=essvi_exercise_strip(fit,times,lo,hi,2,[qf_put,qf_call],s,[s,s],r,q,[times(1)],2.5_dp,1000,1600)
    if (flat%status/=qf_ok) error stop 'flat strip status'
    if (maxval(abs(flat%european%price-euro_exact))>.0015_dp) error stop 'flat analytic European'
    if (maxval(abs(flat%bermudan%price-berm_exact))>.0015_dp) error stop 'flat independent quadrature Bermudan'
    if (maxval(abs(flat%american%price-quantlib_american))>.0015_dp) error stop 'flat QuantLib American'
    empty=essvi_exercise_strip(fit,times,lo,hi,1,[qf_put,qf_call],s,[s,s],r,q,[real(dp)::],2.5_dp,320,600)
    if (empty%status/=qf_ok) error stop 'empty exercise calendar status'
    if (maxval(abs(empty%european%price-empty%bermudan%price))>1.e-11_dp) error stop 'empty calendar must be European'

    fit%theta=.065_dp*times
    fit%rho=-.58_dp
    fit%eta=.48_dp
    fit%gamma=.25_dp
    dates=[(times(2)*real(j,dp)/32,j=1,31)]
    one=essvi_exercise_strip(fit,times,lo,hi,2,side,s,k,r,q,[times(1)],3._dp,700,1400)
    dense=essvi_exercise_strip(fit,times,lo,hi,2,side,s,k,r,q,dates,3._dp,700,1400)
    if (one%status/=qf_ok .or. dense%status/=qf_ok) error stop 'skew strip status'
    if (one%wing_nodes<=0 .or. one%wing_nodes>=one%sampled_nodes) error stop 'wing coverage diagnostic'
    if (any(dense%european%price>one%bermudan%price)) error stop 'European exceeded one-date Bermudan'
    if (any(one%bermudan%price>dense%bermudan%price)) error stop 'nested dates must not reduce value'
    if (any(dense%bermudan%price>dense%american%price+1.e-5_dp)) error stop 'Bermudan exceeded American'
    if (maxval(dense%american%price-dense%bermudan%price)>.02_dp) error stop 'dense calendar did not approach American'
    f=s*exp((r-q)*times(2))
    pv=s*exp(-q*times(2))
    do j=1,size(k)
        reference=evaluate_essvi(fit,2,log(k(j)/f))
        if (reference%status/=qf_ok) error stop 'analytic skew European status'
        target=pv*merge(reference%normalized_call,reference%normalized_put,side(j)==qf_call)
        if (abs(dense%european(j)%price-target)>.003_dp) error stop 'analytic skew European'
    end do
    bad=essvi_exercise_strip(fit,times,lo,hi,2,side,s,k,r,q,dates,.3_dp,100,100)
    if (bad%status/=dupire_outside_domain .or. allocated(bad%european)) error stop 'wing cap must reject unpriced strip'
    bad=essvi_exercise_strip(fit,times,lo,hi,2,side,s,k,r,q,[times(2)],3._dp,100,100)
    if (bad%status/=qf_invalid) error stop 'expiry already included and must not be passed'
    print '(a)','Fitted eSSVI exercise strips: analytic, quadrature and QuantLib limits, nested calendars and bounds passed.'
end program test_essvi_exercise

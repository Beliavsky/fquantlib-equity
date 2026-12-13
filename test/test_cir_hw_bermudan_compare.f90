program test_cir_hw_bermudan_compare
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cir_equity, only: cir_parameters
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_bsm_hull_white, only: bsm_hw_parameters
    use qf_bsm_hw_bermudan, only: hw_bermudan_result,bsm_hw_bermudan
    use qf_cir_hw_compare, only: cir_hw_match,match_cir_hw
    use qf_cir_hw_bermudan_compare, only: cir_hw_bermudan_result,compare_cir_hw_bermudan_strip
    implicit none
    type(cir_parameters) :: p
    type(cir_hw_match) :: match
    type(exercise_schedule) :: event
    type(cir_hw_bermudan_result) :: ans(2)
    type(bsm_hw_parameters) :: hw
    type(hw_bermudan_result) :: a,b
    real(dp), parameter :: t=2._dp, q=.01_dp, sig=.24_dp, s=100._dp
    integer(int64), parameter :: seed=12345_int64
    integer :: st

    call make_exercise_schedule([1._dp],event,st)
    if (st/=qf_ok) error stop 'construct exercise'
    hw=bsm_hw_parameters(sig,.7_dp,.028_dp,-.6_dp)
    a=bsm_hw_bermudan(qf_put,s,106._dp,t,.04_dp,q,hw,event,0,24000,seed)
    b=bsm_hw_bermudan(qf_put,s,106._dp,t,0._dp,q,hw,event,0,24000,seed,exp(-.04_dp*[1._dp,2._dp]))
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.abs(a%price-b%price)>5.e-13_dp) error stop 'flat discount compatibility'
    b=bsm_hw_bermudan(qf_put,s,106._dp,t,0._dp,q,hw,event,0,24000,seed,[.93_dp])
    if (b%status/=qf_invalid) error stop 'missing exercise-date discount'

    p=cir_parameters(.035_dp,.7_dp,.045_dp,0._dp,0._dp)
    match=match_cir_hw(t,p)
    if (match%status/=qf_ok) error stop 'match deterministic CIR'
    ans=compare_cir_hw_bermudan_strip([qf_put,qf_call],s,[106._dp,106._dp],q,sig,match,event,0,100000,seed,320,80,300)
    if (any(ans%cir_bermudan%status/=qf_ok).or.any(ans%hw%status/=qf_ok)) error stop 'deterministic comparison status'
    if (maxval(abs(ans%cir_european%price-ans%hw%european))>1.e-12_dp) error stop 'deterministic European limit'
    if (abs(ans(1)%premium_difference)>4*ans(1)%hw%standard_error+.003_dp) error stop 'one-date deterministic limit'

    call make_exercise_schedule([real(dp)::],event,st)
    p%rate_vol=.14_dp
    p%rho=-.6_dp
    match=match_cir_hw(t,p)
    ans=compare_cir_hw_bermudan_strip([qf_put,qf_call],s,[106._dp,106._dp],q,sig,match,event,0,2,seed,180,60,180)
    if (any(ans%cir_bermudan%status/=qf_ok).or.any(ans%hw%status/=qf_ok)) error stop 'expiry-only status'
    if (any(ans%cir_premium/=0).or.any(ans%hw_premium/=0).or.any(ans%hw%standard_error/=0)) &
        error stop 'expiry-only must reduce to European'
end program

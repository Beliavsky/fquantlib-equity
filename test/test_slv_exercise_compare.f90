program test_slv_exercise_compare
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,black_price
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface,make_heston_leverage
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_slv_exercise_compare, only: slv_exercise_comparison,compare_slv_exercise
    implicit none
    type(heston_leverage_surface) :: lev
    type(heston_parameters) :: p
    type(exercise_schedule) :: schedule
    type(slv_exercise_comparison) :: z(2)
    real(dp) :: analytic
    integer :: st
    p=heston_parameters(.04_dp,1.7_dp,.04_dp,0._dp,-.6_dp)
    lev=make_heston_leverage([0._dp],[100._dp],reshape([1._dp],[1,1]))
    call make_exercise_schedule([real(dp)::],schedule,st)
    if (st/=qf_ok) error stop 'empty schedule'
    z=compare_slv_exercise([qf_call,qf_put],100._dp,[100._dp,100._dp],1._dp,.04_dp,.04_dp,p,lev,schedule, &
                           [0._dp],[100._dp],reshape([.2_dp],[1,1]),192,64,360,160)
    if (any(z%status/=qf_ok)) error stop 'comparison status'
    analytic=black_price(qf_call,100._dp,100._dp,exp(-.04_dp),.2_dp)
    if(any(abs(z%local_european-analytic)>.012_dp).or.any(abs(z%slv_european-analytic)>.012_dp)) &
        error stop 'Black reference in deterministic-vol limit'
    if(any(abs(z%local_premium)>1.e-12_dp).or.any(abs(z%slv_premium)>1.e-12_dp)) error stop 'expiry-only premium'
    call make_exercise_schedule([.5_dp],schedule,st)
    z=compare_slv_exercise([qf_call,qf_put],100._dp,[100._dp,100._dp],1._dp,.04_dp,.04_dp,p,lev,schedule, &
                           [0._dp],[100._dp],reshape([.2_dp],[1,1]),192,64,360,160)
    if (any(z%status/=qf_ok).or.any(z%local_premium<=0).or.any(z%slv_premium<=0)) error stop 'early exercise'
    if (any(abs(z%local_premium-z%slv_premium)>.004_dp)) error stop 'same model premium limit'
end program test_slv_exercise_compare

program test_heston_lsm
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,bsm_result,bsm_price_greeks
    use qf_heston, only: heston_parameters
    use qf_heston_mc, only: heston_mc_result,heston_european_mc
    use qf_heston_fd, only: heston_fd_result,heston_fd_price
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_longstaff_schwartz, only: lsm_result,lsm_bermudan_price
    use qf_heston_lsm, only: heston_lsm_result,heston_bermudan_mc,heston_continuation_fit, &
        fit_heston_continuation,exercise_heston,heston_continuation
    implicit none
    type(heston_continuation_fit) :: fit
    type(exercise_schedule) :: schedule,invalid
    type(heston_parameters) :: model
    type(heston_lsm_result) :: coarse,fine,repeat
    type(heston_mc_result) :: european
    type(heston_fd_result) :: fd
    type(lsm_result) :: constant
    type(bsm_result) :: lo,hi
    real(dp) :: state(8),variance(8),target(8),t,r,q,gap,maxgap
    integer :: side,i,status

    ! Only variance differs. Fit the production regression to the two
    ! analytic conditional targets, and reproduce the exercise reversal.
    lo=bsm_price_greeks(qf_put,90._dp,100._dp,.5_dp,.05_dp,0._dp,.1_dp)
    hi=bsm_price_greeks(qf_put,90._dp,100._dp,.5_dp,.05_dp,0._dp,.4_dp)
    state=90
    variance=[.01_dp,.16_dp,.01_dp,.16_dp,.01_dp,.16_dp,.01_dp,.16_dp]
    target=[lo%price,hi%price,lo%price,hi%price,lo%price,hi%price,lo%price,hi%price]
    fit=fit_heston_continuation(state,variance,target)
    if (maxval(abs(heston_continuation(state,variance,fit)-target))>2.e-12_dp) error stop 'two-state rank reduction'
    if (.not. exercise_heston(90._dp,.01_dp,10._dp,fit)) error stop 'low variance should exercise'
    if (exercise_heston(90._dp,.16_dp,10._dp,fit)) error stop 'high variance should continue'
    fit=fit_heston_continuation(state(:5),variance(:5),target(:5))
    if (exercise_heston(90._dp,.01_dp,10._dp,fit)) error stop 'sparse rule must continue'

    ! All six independent polynomial features have their intended covariates.
    state=[70._dp,91._dp,82._dp,75._dp,88._dp,95._dp,68._dp,99._dp]
    variance=[.01_dp,.06_dp,.12_dp,.2_dp,.25_dp,.05_dp,.19_dp,0._dp]
    target=poly(state,variance)
    fit=fit_heston_continuation(state,variance,target)
    if (abs(heston_continuation(87._dp,.17_dp,fit)-poly(87._dp,.17_dp))>3.e-12_dp) error stop 'quadratic fit'

    call make_exercise_schedule([.23_dp,.5_dp,.74_dp],schedule,status)
    if (status/=qf_ok) error stop 'contract schedule'
    model=heston_parameters(.04_dp,1.5_dp,.04_dp,0._dp,-.6_dp)
    fine=heston_bermudan_mc(qf_put,100._dp,101._dp,1._dp,.04_dp,0._dp,model,schedule,4096,16384,32,15)
    constant=lsm_bermudan_price(qf_put,100._dp,101._dp,1._dp,.04_dp,0._dp,.2_dp,schedule,4096,16384,15)
    if (any([fine%estimate%status,constant%status]/=qf_ok)) error stop 'constant limit failure'
    if (fine%estimate%price/=constant%price .or. fine%estimate%standard_error/=constant%standard_error) &
        error stop 'constant limit difference'

    model=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
    european=heston_european_mc(qf_put,100._dp,100._dp,1._dp,.04_dp,0._dp,model,8192,16,7)
    fine=heston_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.04_dp,0._dp,model,pricing_paths=8192,steps=16,seed=7)
    if (fine%estimate%status/=qf_ok .or. fine%estimate%price/=european%price .or. fine%estimate%training_paths/=0) &
        error stop 'expiry-only dispatch'
    fine=heston_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.04_dp,0._dp,model,invalid)
    if (fine%estimate%status/=qf_invalid) error stop 'uninitialized schedule accepted'
    fine=heston_bermudan_mc(qf_call,10._dp,120._dp,1._dp,.04_dp,0._dp,model,schedule,1024,2048,16,7)
    if (fine%estimate%status/=qf_ok .or. fine%estimate%sparse_dates/=3 .or. fine%estimate%early_exercise_fraction/=0) &
        error stop 'sparse schedule fit'

    call make_exercise_schedule([0._dp],schedule,status)
    fine=heston_bermudan_mc(qf_put,60._dp,100._dp,1._dp,.10_dp,0._dp,model,schedule,4096,8192,32,6)
    if (fine%estimate%status/=qf_ok .or. fine%estimate%price/=40 .or. fine%estimate%pricing_paths/=0) &
        error stop 'today exercise'
    fine=heston_bermudan_mc(qf_put,120._dp,100._dp,1._dp,.04_dp,0._dp,model,schedule,4096,8192,32,8)
    repeat=heston_bermudan_mc(qf_put,120._dp,100._dp,1._dp,.04_dp,0._dp,model,schedule,8192,8192,32,8)
    if (any([fine%estimate%status,repeat%estimate%status]/=qf_ok)) error stop 'held-out stream check'
    if (fine%estimate%price/=repeat%estimate%price .or. fine%estimate%standard_error/=repeat%estimate%standard_error) &
        error stop 'training path count changed held-out draws'

    call make_exercise_schedule([.23_dp,.5_dp,.74_dp],schedule,status)
    maxgap=0
    do i=1,3
        select case (i)
        case (1)
            side=qf_put
            t=1
            r=.055_dp
            q=.005_dp
            model=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
        case (2)
            side=qf_call
            t=.9_dp
            r=.03_dp
            q=.095_dp
            model=heston_parameters(.045_dp,1.7_dp,.06_dp,.42_dp,-.45_dp)
        case (3)
            side=qf_put
            t=.8_dp
            r=.065_dp
            q=.015_dp
            model=heston_parameters(.02_dp,1._dp,.055_dp,.6_dp,.40_dp)
        end select
        coarse=heston_bermudan_mc(side,100._dp,100._dp,t,r,q,model,schedule,12288,32768,24,12+i)
        fine=heston_bermudan_mc(side,100._dp,100._dp,t,r,q,model,schedule,24576,98304,64,32+i)
        fd=heston_fd_price(side,100._dp,100._dp,t,r,q,model,spot_steps=280,variance_steps=90,time_steps=440,exercise=schedule)
        if (any([coarse%estimate%status,fine%estimate%status,fd%status]/=qf_ok)) error stop 'stochastic comparison'
        if (fine%estimate%early_exercise_fraction<=.01_dp .or. fine%estimate%early_exercise_fraction>=.95_dp) &
            error stop 'did not learn finite exercise boundary'
        gap=fine%estimate%price-fd%price
        if (gap>4*fine%estimate%standard_error .or. -gap>4*fine%estimate%standard_error+.085_dp) &
            error stop 'grid comparison'
        maxgap=max(maxgap,abs(gap))
        print '(a,i1,5f12.6)', 'Bermudan MC FD comparison ',i,fd%price,coarse%estimate%price,coarse%estimate%standard_error, &
            fine%estimate%price,fine%estimate%standard_error
    end do
    print '(a,f12.7)', 'Heston Bermudan MC max fine-grid gap: ',maxgap
contains
    pure elemental real(dp) function poly(s,v) result(y)
        real(dp), intent(in) :: s,v
        real(dp) :: x
        x=s/100
        y=1+2*x+3*v+4*x*x-5*x*v+6*v*v
    end function poly
end program test_heston_lsm

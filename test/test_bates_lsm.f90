program test_bates_lsm
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_heston_lsm, only: heston_bermudan_mc
    use qf_bates_lsm, only: bates_jumps,heston_parameters,heston_lsm_result,bates_bermudan_mc
    use qf_heston_mc, only: heston_mc_result,bates_european_mc
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_heston_fd, only: heston_fd_result,bates_fd_price
    implicit none
    type(bates_jumps) :: j
    type(heston_parameters) :: model
    type(exercise_schedule) :: schedule,empty,invalid
    type(heston_lsm_result) :: mc,base,repeat
    type(heston_mc_result) :: euro
    type(heston_fd_result) :: fd,fd_coarse
    real(dp) :: s,k,r,q,t,ref,exercised,gap
    integer :: status,side,i
    call make_exercise_schedule([.23_dp,.50_dp,.74_dp],schedule,status)
    if (status/=qf_ok) error stop 'schedule fixture'
    call make_exercise_schedule([real(dp)::],empty,status)
    if (status/=qf_ok) error stop 'empty schedule'
    model=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
    j=bates_jumps(0._dp,-.14_dp,.23_dp)
    base=heston_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,schedule,4096,8192,24,17)
    mc=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,j,schedule,4096,8192,24,17)
    call equal(base,mc)
    j=bates_jumps(.8_dp,0._dp,0._dp)
    mc=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,j,schedule,4096,8192,24,17)
    call equal(base,mc)

    j=bates_jumps(.8_dp,-.14_dp,.23_dp)
    euro=bates_european_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,j,8192,24,17)
    mc=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,j,empty,4096,8192,24,17)
    if (mc%estimate%status/=qf_ok .or. euro%status/=qf_ok) error stop 'European status'
    if (mc%estimate%price/=euro%price .or. mc%estimate%standard_error/=euro%standard_error .or. &
        mc%simulation_steps/=euro%steps .or. mc%estimate%training_paths/=0) error stop 'European reduction'
    repeat=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,j,pricing_paths=8192,steps=24,seed=17)
    call equal(mc,repeat)
    mc=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,j,invalid)
    if (mc%estimate%status/=qf_invalid) error stop 'uninitialized schedule'
    mc=bates_bermudan_mc(qf_put,100._dp,100._dp,.23_dp,.06_dp,.005_dp,model,j,schedule)
    if (mc%estimate%status/=qf_invalid) error stop 'decision at or beyond expiry'
    j%intensity=-1
    mc=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.005_dp,model,j,schedule)
    if (mc%estimate%status/=qf_invalid) error stop 'invalid jump law'

    ! No diffusion, fixed negative log jump: independent two Poisson sums.
    ! Terminal positions are determined by the count in each interval.
    model=heston_parameters(0._dp,1.2_dp,0._dp,.6_dp,-.55_dp)
    j=bates_jumps(1.2_dp,-.28_dp,0._dp)
    call make_exercise_schedule([.50_dp],schedule,status)
    s=100
    k=100
    t=1
    r=.09_dp
    q=.01_dp
    call pure_jump_put(s,k,r,q,j,t,.5_dp,ref,exercised)
    mc=bates_bermudan_mc(qf_put,s,k,t,r,q,model,j,schedule,32768,131072,64,22)
    if (mc%estimate%status/=qf_ok .or. mc%simulation_steps/=2) error stop 'pure jump status'
    if (mc%estimate%reduced_rank_dates/=1) error stop 'deterministic variance must reduce regression rank'
    if (abs(mc%estimate%price-ref)>4*mc%estimate%standard_error+.01_dp) error stop 'exact one-date pure-jump witness'
    if (abs(mc%estimate%early_exercise_fraction-exercised)>.015_dp .or. exercised<.01_dp) error stop 'exercise on count'
    print '(a,5f12.7)', 'Pure-jump count oracle: ',ref,mc%estimate%price,mc%estimate%standard_error, &
        exercised,mc%estimate%early_exercise_fraction

    ! Today only and out of the money: the policy cannot change when
    ! fit sample size changes, so held-out paths must match exactly.
    call make_exercise_schedule([0._dp],schedule,status)
    mc=bates_bermudan_mc(qf_put,105._dp,k,t,r,q,model,j,schedule,4096,16384,16,5)
    repeat=bates_bermudan_mc(qf_put,105._dp,k,t,r,q,model,j,schedule,8192,16384,16,5)
    if (mc%estimate%status/=qf_ok .or. repeat%estimate%status/=qf_ok .or. &
        mc%estimate%price/=repeat%estimate%price .or. mc%estimate%standard_error/=repeat%estimate%standard_error) &
        error stop 'held-out stream changed with training count'

    call make_exercise_schedule([.23_dp,.50_dp,.74_dp],schedule,status)
    do i=1,3
        t=1
        s=100
        k=100
        select case(i)
        case(1)
            side=qf_put
            r=.065_dp
            q=.005_dp
            model=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
            j=bates_jumps(.8_dp,-.14_dp,.23_dp)
        case(2)
            side=qf_call
            r=.025_dp
            q=.12_dp
            model=heston_parameters(.045_dp,1.7_dp,.06_dp,.42_dp,-.45_dp)
            j=bates_jumps(1.5_dp,.08_dp,.20_dp)
        case default
            side=qf_put
            r=.07_dp
            q=.01_dp
            model=heston_parameters(.02_dp,1._dp,.055_dp,.6_dp,.40_dp)
            j=bates_jumps(2._dp,-.10_dp,.18_dp)
        end select
        mc=bates_bermudan_mc(side,s,k,t,r,q,model,j,schedule,32768,131072,64,49+i)
        fd=bates_fd_price(side,s,k,t,r,q,model,j,spot_steps=240,variance_steps=72,time_steps=380,exercise=schedule)
        fd_coarse=bates_fd_price(side,s,k,t,r,q,model,j,spot_steps=160,variance_steps=52,time_steps=250,exercise=schedule)
        if (any([mc%estimate%status,fd%status,fd_coarse%status]/=qf_ok)) error stop 'Bates grid statuses'
        if (mc%estimate%early_exercise_fraction<=.01_dp .or. mc%estimate%early_exercise_fraction>=.95_dp) &
            error stop 'nontrivial exercise boundary'
        gap=mc%estimate%price-fd%price
        if (abs(gap)>4*mc%estimate%standard_error+2*abs(fd%price-fd_coarse%price)+.09_dp) &
            error stop 'Bates grid comparison'
        print '(a,i1,5f13.7)', 'Bates grid case ',i,fd_coarse%price,fd%price,mc%estimate%price, &
            mc%estimate%standard_error,mc%estimate%early_exercise_fraction
    end do
contains
    pure subroutine pure_jump_put(s,k,r,q,j,t,e,value,fraction)
        real(dp), intent(in) :: s,k,r,q,t,e
        type(bates_jumps), intent(in) :: j
        real(dp), intent(out) :: value,fraction
        real(dp) :: drift,s1,cont,intrinsic,mass1,mass2
        integer :: n,m
        drift=r-q-j%intensity*(exp(j%log_mean)-1)
        value=0
        fraction=0
        mass1=exp(-j%intensity*e)
        do n=0,32
            s1=s*exp(e*drift+n*j%log_mean)
            intrinsic=max(0._dp,k-s1)
            cont=0
            mass2=exp(-j%intensity*(t-e))
            do m=0,32
                cont=cont+mass2*max(0._dp,k-s1*exp((t-e)*drift+m*j%log_mean))
                mass2=mass2*j%intensity*(t-e)/(m+1)
            end do
            cont=cont*exp(-r*(t-e))
            value=value+mass1*max(cont,intrinsic)
            if (intrinsic>cont) fraction=fraction+mass1
            mass1=mass1*j%intensity*e/(n+1)
        end do
        value=value*exp(-r*e)
    end subroutine pure_jump_put

    subroutine equal(a,b)
        type(heston_lsm_result), intent(in) :: a,b
        if (a%estimate%status/=qf_ok .or. b%estimate%status/=qf_ok) error stop 'equal statuses'
        if (a%simulation_steps/=b%simulation_steps .or. a%estimate%price/=b%estimate%price .or. &
            a%estimate%standard_error/=b%estimate%standard_error .or. &
            a%estimate%early_exercise_fraction/=b%estimate%early_exercise_fraction .or. &
            a%estimate%training_paths/=b%estimate%training_paths .or. &
            a%estimate%pricing_paths/=b%estimate%pricing_paths .or. &
            a%estimate%positive_payoff_paths/=b%estimate%positive_payoff_paths .or. &
            a%estimate%reduced_rank_dates/=b%estimate%reduced_rank_dates .or. &
            a%estimate%sparse_dates/=b%estimate%sparse_dates) error stop 'equal results'
    end subroutine equal
end program test_bates_lsm

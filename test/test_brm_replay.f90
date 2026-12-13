program test_brm_replay
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_outside_bounds
    use qf_bachelier, only: normal_result,normal_price
    use qf_brm_replay
    implicit none
    integer, parameter :: n=14
    integer :: side(n),j
    real(dp) :: k(n),bid(n),ask(n),f,t,df,x
    type(normal_result) :: g(n)
    type(brm_holdout_result) :: r,r0
    type(brm_holdout_row) :: rows(n)
    f=72.30_dp-72.65_dp
    t=20._dp/365
    df=exp(-.04_dp*21/365)
    do j=1,n,2
        k(j:j+1)=-.95_dp+.2_dp*((j-1)/2)
        side(j:j+1)=[1,-1]
    end do
    g=normal_price(side,f,k,t,df,1.8_dp)
    bid=max(0._dp,g%price-.006_dp)
    ask=g%price+.006_dp
    call replay_brm_strikes(side,f,k,t,df,bid,ask,2,r,rows)
    if (r%status/=qf_ok .or. r%training_strikes/=3 .or. r%test_strikes/=4) error stop 'cutoff ties'
    if (.not. all(rows(5:10)%training) .or. any(rows(1:4)%training)) error stop 'both sides grouped'
    if (r%inside/=8 .or. r%max_miss/=0) error stop 'well-specified held-out prices'
    r0=r
    bid(1)=bid(1)+.15_dp
    ask(1)=ask(1)+.15_dp
    call replay_brm_strikes(side,f,k,t,df,bid,ask,2,r,rows)
    if (r%fit%vol/=r0%fit%vol .or. r%fit%lo/=r0%fit%lo .or. r%fit%hi/=r0%fit%hi) error stop 'test leakage'
    if (rows(1)%envelope/=brm_no_vols .or. rows(1)%coverage/=brm_below .or. r%inside/=7) error stop 'miss side'
    if (r%max_miss<.12_dp .or. r%possible/=7) error stop 'distance outside held-out market'
    x=rows(1)%price
    ask(1)=x+.0001_dp
    bid(1)=x-.0001_dp
    call replay_brm_strikes(side,f,k,t,df,bid,ask,2,r,rows)
    if (rows(1)%envelope/=brm_some_vols .or. rows(1)%coverage/=brm_inside) error stop 'point only'
    ask(7)=ask(7)+.15_dp
    bid(7)=bid(7)+.15_dp
    call replay_brm_strikes(side,f,k,t,df,bid,ask,2,r,rows)
    if (r%status/=qf_outside_bounds .or. .not. ieee_is_nan(r%max_miss)) error stop 'no score for inconsistent fit'
    if (any(rows%coverage/=brm_not_scored)) error stop 'conflict scored'
    call replay_brm_strikes(side,f,k,t,df,bid,ask,7,r,rows)
    if (r%status/=qf_invalid) error stop 'no held-out strikes'
    print *, 'BRM replay: tied cutoffs, no test leakage, range coverage, and fit conflicts passed.'
end program

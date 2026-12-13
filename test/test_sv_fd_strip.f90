program test_sv_fd_strip
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_heston, only: heston_parameters,bates_jumps,heston_result,heston_price
    use qf_bates, only: bates_price
    use qf_heston_fd, only: heston_fd_result,heston_fd_price,heston_fd_price_strip,sv_greeks_ok,sv_greeks_exercise_boundary
    use qf_bates_fd, only: bates_fd_price,bates_fd_price_strip
    use qf_discount, only: forward_path
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_variance_clock, only: variance_path
    implicit none
    real(dp), parameter :: s=100._dp,t=.5_dp,r=.05_dp,q=.02_dp,near_t=.25_dp
    type(heston_parameters), parameter :: model=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.5_dp)
    type(heston_parameters), parameter :: zero=heston_parameters(0._dp,0._dp,0._dp,.48_dp,-.65_dp)
    type(bates_jumps), parameter :: jumps=bates_jumps(.55_dp,-.12_dp,.23_dp), none=bates_jumps(0._dp,0._dp,0._dp)
    ! Unsorted choices, duplicate ATM and one very deep ITM/OTM query.
    real(dp), parameter :: k(*)=[100._dp,84._dp,144._dp,95.1_dp,100._dp,120._dp,73._dp]
    type(heston_fd_result) :: a(size(k)),b(size(k)),row,invalid(5),single(1),expiry(3),empty(0),boundary_test(3)
    type(heston_result) :: analytic
    type(forward_path) :: rates,yields
    type(variance_path) :: clock
    type(exercise_schedule) :: exercise
    integer :: side,i,status
    real(dp) :: nan

    do side=qf_put,qf_call,2
        call heston_fd_price_strip(side,s,k,t,r,q,model,a,.false.,192,64,200)
        call heston_fd_price_strip(side,s,[k(2)],t,r,q,model,single,.false.,192,64,200)
        row=heston_fd_price(side,s,k(2),t,r,q,model,.false.,192,64,200)
        if (row%price /= single(1)%price .or. row%delta /= single(1)%delta .or. row%gamma /= single(1)%gamma) &
            error stop 'Single-strike stability'
        call bates_fd_price_strip(side,s,k,t,r,q,model,none,b,.false.,192,64,200)
        if (any(a%price/=b%price) .or. any(a%greeks_status/=b%greeks_status)) error stop 'Bates zero-jump strip'
        if (a(1)%price/=a(5)%price .or. a(1)%delta/=a(5)%delta) error stop 'Duplicate strike'
        do i=1,size(k)
            analytic=heston_price(side,s,k(i),t,r,q,model)
            if (analytic%status /= qf_ok) error stop 'Analytic Heston'
            call near(a(i),analytic%price,.009_dp)
        end do
        call bates_fd_price_strip(side,s,k,near_t,r,q,model,jumps,b,.false.,224,72,220)
        do i=1,size(k)
            analytic=bates_price(side,s,k(i),near_t,r,q,model,jumps)
            if (analytic%status /= qf_ok) error stop 'Analytic Bates'
            call near(b(i),analytic%price,.012_dp)
        end do
        call bates_fd_price_strip(side,s,k,near_t,r,q,model,jumps,b,.true.,192,64,200)
        do i=1,size(k)
            row=bates_fd_price(side,s,k(i),near_t,r,q,model,jumps,.true.,192,64,200)
            call near(b(i),row%price,.010_dp)
            if (row%greeks_status/=sv_greeks_ok .or. b(i)%greeks_status/=sv_greeks_ok) cycle
            if (abs(row%delta-b(i)%delta)>.004_dp .or. abs(row%gamma-b(i)%gamma)>.003_dp) &
                error stop 'Bates strip Greeks'
        end do
    end do

    call heston_fd_price_strip(qf_put,92._dp,[100._dp,92._dp/0.85_dp,92._dp/0.82_dp],t,.07_dp,.01_dp,constant, &
                               boundary_test,.true.,128,40,140)
    if (boundary_test(1)%greeks_status/=sv_greeks_ok .or. boundary_test(1)%gamma<=0) error stop 'Put continuation'
    if (boundary_test(2)%greeks_status/=sv_greeks_exercise_boundary) error stop 'Boundary flag not preserved'
    if (boundary_test(3)%delta/=-1 .or. boundary_test(3)%gamma/=0) error stop 'Exact payoff derivatives'

    rates=forward_path([t/2,t],[-.05_dp,.15_dp])
    yields=forward_path([t/2,t],[.05_dp,-.01_dp])
    clock=variance_path([t/2,t],[.5_dp,1.5_dp])
    call make_exercise_schedule([0._dp,t/2],exercise,status)
    if (status/=qf_ok) error stop 'Exercise fixture'
    call heston_fd_price_strip(qf_put,s,k,t,r,q,model,a,spot_steps=160,variance_steps=56,time_steps=160, &
                               rate_path=rates,yield_path=yields,exercise=exercise,variance_clock=clock)
    do i=1,size(k)
        row=heston_fd_price(qf_put,s,k(i),t,r,q,model,spot_steps=160,variance_steps=56,time_steps=160, &
                            rate_path=rates,yield_path=yields,exercise=exercise,variance_clock=clock)
        call near(a(i),row%price,.006_dp)
    end do

    nan=ieee_value(0._dp,ieee_quiet_nan)
    call heston_fd_price_strip(qf_call,s,[k(1),nan,-1._dp,1.e-6_dp,87._dp],t,r,q,model,invalid)
    if (any(invalid%status/=[qf_ok,qf_invalid,qf_invalid,qf_invalid,qf_ok])) error stop 'Mixed invalid strikes'
    if (.not. all(ieee_is_nan(invalid(2:4)%price))) error stop 'Invalid strike should not have a price'
    call heston_fd_price_strip(qf_call,s,k,t,r,q,model,invalid)
    if (any(invalid%status/=qf_invalid)) error stop 'Shape mismatch'
    call heston_fd_price_strip(qf_call,s,k(:0),t,r,q,model,empty)
    call heston_fd_price_strip(qf_put,s,[100._dp,110._dp,1.e-6_dp],0._dp,r,q,model,expiry)
    if (any(expiry%status/=qf_expired) .or. any(expiry%price/=[0._dp,10._dp,0._dp])) error stop 'Expiring strikes'
    if (.not. ieee_is_nan(expiry(1)%delta) .or. expiry(2)%delta/=-1 .or. expiry(3)%delta/=0) error stop 'Expiry Greeks'
    call heston_fd_price_strip(qf_put,s,k,t,r,q,zero,a,.true.)
    do i=1,size(k)
        row=heston_fd_price(qf_put,s,k(i),t,r,q,zero,.true.)
        call near(a(i),row%price,0._dp)
        if (a(i)%time_steps/=0) error stop 'Deterministic paths should not solve a grid'
    end do
    print '(a)','Shared Heston and Bates grids: analytic limits, scalar checks, curves, Greeks and invalid strikes passed.'
contains
    subroutine near(row,target,tol)
        type(heston_fd_result), intent(in) :: row
        real(dp), intent(in) :: target,tol
        if (row%status/=qf_ok) error stop 'Strip price failed'
        if (abs(row%price-target)>tol) then
            print *, 'Strip / reference / tolerance: ',row%price,target,tol
            error stop 'Strip price tolerance'
        end if
    end subroutine near
end program test_sv_fd_strip

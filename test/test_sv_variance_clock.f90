program test_sv_variance_clock
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston, only: heston_price,heston_result
    use qf_bates, only: bates_price
    use qf_heston_fd, only: heston_fd_price
    use qf_bates_fd, only: bates_fd_price,bates_jumps,heston_parameters,heston_fd_result, &
        exercise_schedule,make_business_day_exercise,make_exercise_schedule,cash_dividends,make_cash_dividends, &
        variance_path,make_day_variance_clock
    use qf_fd, only: finite_difference_price,fd_result
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_variance_clock, only: variance_years
    implicit none
    type(heston_parameters), parameter :: h=heston_parameters(.045_dp,1.4_dp,.038_dp,.44_dp,-.61_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1.4_dp,.04_dp,0._dp,0._dp)
    type(heston_parameters), parameter :: absorbed=heston_parameters(0._dp,0._dp,0._dp,.44_dp,-.61_dp)
    type(bates_jumps), parameter :: jump=bates_jumps(.65_dp,-.13_dp,.22_dp)
    type(bates_jumps), parameter :: nojump=bates_jumps(0._dp,-.13_dp,.22_dp)
    type(variance_path) :: pattern, flipped, half, identity, bad, weekend
    type(heston_result) :: exact
    type(heston_fd_result) :: base,probe,other,c,p,matrix(2,2,2)
    type(cash_dividends) :: cash
    type(exercise_schedule) :: dates,one
    type(fd_result) :: old
    real(dp), parameter :: r=.035_dp,q=.012_dp
    real(dp) :: eff,t
    integer :: status,first,last,i

    ! Different clock timings, same integrated clock and calendar carry.
    pattern=variance_path([.25_dp,.75_dp,1._dp],[1.6_dp,.4_dp,1.6_dp])
    flipped=variance_path([.25_dp,.75_dp,1._dp],[.4_dp,1.6_dp,.4_dp])
    identity=variance_path([.25_dp,1._dp],[1._dp,1._dp])
    half=variance_path(pattern%ends,.5_dp*pattern%weights)
    base=heston_fd_price(qf_call,100._dp,102._dp,1._dp,r,q,h,spot_steps=256,variance_steps=84,time_steps=240)
    exact=heston_price(qf_call,100._dp,102._dp,1._dp,r,q,h)
    probe=heston_fd_price(qf_call,100._dp,102._dp,1._dp,r,q,h,spot_steps=256,variance_steps=84,time_steps=240, &
                          variance_clock=pattern)
    other=heston_fd_price(qf_call,100._dp,102._dp,1._dp,r,q,h,spot_steps=256,variance_steps=84,time_steps=240, &
                          variance_clock=flipped)
    if (any([base%status,exact%status,probe%status,other%status]/=qf_ok)) error stop 'Heston clock availability'
    if (max(abs(probe%price-exact%price),abs(other%price-exact%price)) > .012_dp) error stop 'Heston clock time change'
    if (abs(probe%price-other%price) > .005_dp) error stop 'Equal total Heston clock must agree'
    probe=heston_fd_price(qf_call,100._dp,102._dp,1._dp,r,q,h,spot_steps=256,variance_steps=84,time_steps=240, &
                          variance_clock=identity)
    if (probe%status/=qf_ok .or. probe%price/=base%price .or. probe%time_steps/=base%time_steps) &
        error stop 'Unit clock must preserve native Heston price'

    ! Non-unit integrated clock: Fourier reparameterization preserves
    ! calendar discount, carry AND integrated Poisson intensity.
    eff=variance_years(half)
    exact=bates_price(qf_put,100._dp,102._dp,eff,r/eff,q/eff,h, &
                       bates_jumps(jump%intensity/eff,jump%log_mean,jump%log_stddev))
    p=bates_fd_price(qf_put,100._dp,102._dp,1._dp,r,q,h,jump,spot_steps=256,variance_steps=80,time_steps=220, &
                     variance_clock=half)
    c=bates_fd_price(qf_call,100._dp,102._dp,1._dp,r,q,h,jump,spot_steps=256,variance_steps=80,time_steps=220, &
                     variance_clock=half)
    if (any([p%status,c%status,exact%status]/=qf_ok)) error stop 'Bates clock availability'
    if (abs(p%price-exact%price) > .012_dp) error stop 'Bates jump arrivals or time-change mismatch'
    if (abs(c%price-p%price-(100*exp(-q)-102*exp(-r))) > .005_dp) error stop 'Bates clock calendar parity'

    base=bates_fd_price(qf_put,100._dp,102._dp,1._dp,r,q,absorbed,jump,spot_steps=176,variance_steps=12,time_steps=180)
    probe=bates_fd_price(qf_put,100._dp,102._dp,1._dp,r,q,absorbed,jump,spot_steps=176,variance_steps=12,time_steps=180, &
                          variance_clock=half)
    if (base%status/=qf_ok .or. probe%status/=qf_ok .or. base%price/=probe%price) error stop 'Pure jump clock invariance'

    ! Coincident clock, exercise, and cash nodes; verify known 1D reduction.
    call make_cash_dividends([.25_dp,.6_dp],[4._dp,3._dp],cash,status)
    if (status/=qf_ok) error stop 'cash'
    call make_exercise_schedule([.25_dp,.6_dp,.8_dp],one,status)
    if (status/=qf_ok) error stop 'exercise schedule'
    probe=heston_fd_price(qf_put,95._dp,100._dp,1._dp,r,q,constant,spot_steps=224,variance_steps=64,time_steps=240, &
                          dividends=cash,exercise=one,variance_clock=pattern)
    old=finite_difference_price(qf_put,95._dp,100._dp,1._dp,r,q,.2_dp,576,768,dividends=cash, &
                                 exercise=one,variance_clock=pattern,concentrated=.true.)
    if (probe%status/=qf_ok .or. old%status/=qf_ok .or. abs(probe%price-old%price) > .014_dp) &
        error stop 'Clock and cash/exercise coincidence versus 1D'

    first=iso_day('2025-01-02')
    last=iso_day('2025-01-31')
    t=actual_365_fixed(first,last)
    call make_cash_dividends([3.75_dp/365],[15._dp],cash,status)
    if (status/=qf_ok) error stop 'Weekend cash event'
    call make_business_day_exercise(first,last,[integer::],dates,status)
    if (status/=qf_ok) error stop 'Weekday dates'
    call make_day_variance_clock(first,last,[integer::],.25_dp,weekend,status,keep_total=.true.)
    if (status/=qf_ok .or. abs(variance_years(weekend)-t)>1.e-14_dp) error stop 'Weekend clock normalization'
    do i=1,2
        if (i==1) then
            call four(nojump,matrix(:,:,i))
        else
            call four(jump,matrix(:,:,i))
        end if
        if (any(matrix(:,:,i)%status/=qf_ok)) error stop 'Clock factorial availability'
        if (any(matrix(1,:,i)%price < matrix(2,:,i)%price-.004_dp)) error stop 'Weekday exercise upper bound'
        if (maxval(abs(matrix(:,1,i)%price-matrix(:,2,i)%price)) < .001_dp) error stop 'Weekend clock did not change price'
    end do

    bad=variance_path([.5_dp,.9_dp],[1._dp,1._dp])
    probe=heston_fd_price(qf_call,100._dp,102._dp,1._dp,r,q,h,variance_clock=bad)
    if (probe%status/=qf_invalid .or. .not. ieee_is_nan(probe%price)) error stop 'Invalid clock coverage accepted'
    print '(a)', 'Stochastic volatility clocks: total-time and jump-clock invariance, cash and exercise checks passed.'
contains
    pure subroutine four(j,f)
        type(bates_jumps), intent(in) :: j
        type(heston_fd_result), intent(out) :: f(2,2)
        f(1,1)=bates_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,h,j,.true.,192,56,160,dividends=cash)
        f(2,1)=bates_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,h,j,spot_steps=192,variance_steps=56,time_steps=160, &
                              dividends=cash,exercise=dates)
        f(1,2)=bates_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,h,j,.true.,192,56,160,dividends=cash,variance_clock=weekend)
        f(2,2)=bates_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,h,j,spot_steps=192,variance_steps=56,time_steps=160, &
                              dividends=cash,exercise=dates,variance_clock=weekend)
    end subroutine four
end program test_sv_variance_clock

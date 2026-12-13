program test_sv_cash_strip
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_put,qf_call
    use qf_heston, only: heston_parameters
    use qf_heston_fd, only: heston_fd_price,heston_fd_price_strip,heston_fd_result,sv_greeks_ok
    use qf_bates_fd, only: bates_fd_price,bates_fd_price_strip,bates_jumps
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_discount, only: forward_path
    use qf_variance_clock, only: variance_path
    use qf_fd, only: finite_difference_price,fd_result
    implicit none
    real(dp), parameter :: s=100._dp,t=.25_dp,ex=1._dp/365,r=.04_dp,q=.015_dp
    real(dp), parameter :: strikes(*)=[91.75_dp,103.6_dp,97.2_dp,82._dp,123._dp,91.75_dp,100._dp]
    type(heston_parameters), parameter :: p=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.5_dp)
    type(heston_parameters), parameter :: zero=heston_parameters(0._dp,0._dp,0._dp,0._dp,0._dp)
    type(bates_jumps), parameter :: jumps=bates_jumps(.55_dp,-.12_dp,.23_dp), none=bates_jumps(0._dp,0._dp,0._dp)
    type(cash_dividends) :: cash,empty,pure_cash
    type(exercise_schedule) :: decision
    type(forward_path) :: rates,yields
    type(variance_path) :: clock
    type(heston_fd_result) :: batch(size(strikes)),alt(size(strikes)),row,part(3),large(66)
    type(fd_result) :: fd
    real(dp) :: many(66),ep,eg,expected
    integer :: status,i,side

    call make_cash_dividends([ex,.15_dp],[6._dp,2._dp],cash,status)
    if (status/=qf_ok) error stop 'Cash setup'
    ep=0
    eg=0
    do side=qf_put,qf_call,2
        call heston_fd_price_strip(side,s,strikes,t,r,q,p,batch,.true.,288,72,240,dividends=cash)
        call bates_fd_price_strip(side,s,strikes,t,r,q,p,none,alt,.true.,288,72,240,dividends=cash)
        if (any(batch%price/=alt%price)) error stop 'Zero jump cash strip changed'
        if (batch(1)%price/=batch(6)%price) error stop 'Duplicate strike changed'
        if (any(batch%spot_min/=batch(1)%spot_min) .or. any(batch%spot_max/=batch(1)%spot_max)) &
            error stop 'Physical spot grids differ in a cash strip'
        do i=1,size(strikes)
            row=heston_fd_price(side,s,strikes(i),t,r,q,p,.true.,288,72,240,dividends=cash)
            call compare(batch(i),row,.016_dp)
        end do

        call bates_fd_price_strip(side,s,strikes,t,r,q,p,jumps,batch,.true.,288,72,240,jump_order=16,dividends=cash)
        do i=1,size(strikes)
            row=bates_fd_price(side,s,strikes(i),t,r,q,p,jumps,.true.,288,72,240,jump_order=16,dividends=cash)
            call compare(batch(i),row,.020_dp)
        end do
    end do
    ! Independent 1D FD comparator in the constant-variance limit.
    call heston_fd_price_strip(qf_call,s,strikes,t,r,q,constant,batch,.true.,320,64,300,dividends=cash)
    fd=finite_difference_price(qf_call,s,strikes(3),t,r,q,.2_dp,800,900,.true.,dividends=cash,concentrated=.true.)
    if (fd%status/=qf_ok .or. batch(3)%status/=qf_ok) error stop '1D cash strip witness'
    if (abs(batch(3)%price-fd%price)>.014_dp) error stop '1D cash strip witness price'

    call make_exercise_schedule([ex],decision,status)
    if (status/=qf_ok) error stop 'Coincident exercise setup'
    rates=forward_path([ex,t],[.05_dp,.03_dp])
    yields=forward_path([ex,t],[.01_dp,.02_dp])
    clock=variance_path([ex,t],[.5_dp,1.05_dp])
    call heston_fd_price_strip(qf_call,s,strikes,t,r,q,p,batch,spot_steps=256,variance_steps=64,time_steps=220, &
             dividends=cash,exercise=decision,exercise_before_cash=.true.,rate_path=rates,yield_path=yields,variance_clock=clock)
    call heston_fd_price_strip(qf_call,s,strikes,t,r,q,p,alt,spot_steps=256,variance_steps=64,time_steps=220, &
             dividends=cash,exercise=decision,rate_path=rates,yield_path=yields,variance_clock=clock)
    if (any(batch%status/=qf_ok) .or. any(alt%status/=qf_ok)) error stop 'Dated cash exercise strips'
    if (batch(4)%price-alt(4)%price<4) error stop 'Pre-dividend exercise ignored'
    row=heston_fd_price(qf_call,s,strikes(3),t,r,q,p,spot_steps=256,variance_steps=64,time_steps=220, &
             dividends=cash,exercise=decision,exercise_before_cash=.true.,rate_path=rates,yield_path=yields,variance_clock=clock)
    call compare(batch(3),row,.020_dp)

    ! Analytical pure-jump pre- and post-dividend witness, same one as the scalar tests.
    call make_cash_dividends([.25_dp],[8._dp],pure_cash,status)
    call make_exercise_schedule([.25_dp],decision,status)
    call bates_fd_price_strip(qf_call,s,[90._dp,100._dp,110._dp],.5_dp,r,0._dp,zero, &
               bates_jumps(.9_dp,log(.75_dp),0._dp),part,spot_steps=480,variance_steps=12,time_steps=400, &
               dividends=pure_cash,exercise=decision,exercise_before_cash=.true.)
    if (part(2)%status/=qf_ok .or. abs(part(2)%price-5.414920737624788_dp)>.016_dp) error stop 'Pure-jump pre-dividend'
    call bates_fd_price_strip(qf_call,s,[90._dp,100._dp,110._dp],.5_dp,r,0._dp,zero, &
               bates_jumps(.9_dp,log(.75_dp),0._dp),part,spot_steps=480,variance_steps=12,time_steps=400, &
               dividends=pure_cash,exercise=decision)
    if (part(2)%status/=qf_ok .or. abs(part(2)%price-3.512482217061263_dp)>.016_dp) error stop 'Pure-jump post-dividend'

    call heston_fd_price_strip(qf_call,s,[90._dp,100._dp,110._dp],.5_dp,r,0._dp,zero,part, &
                               dividends=pure_cash,exercise=decision,exercise_before_cash=.true.)
    expected=100-90*exp(-r*.25_dp)
    if (any(part%status/=qf_ok) .or. any(part%time_steps/=0) .or. abs(part(1)%price-expected)>1.e-11_dp) &
        error stop 'Deterministic cash strip shortcut'
    call heston_fd_price_strip(qf_put,s,[strikes(1),-1._dp,strikes(4)],t,r,q,p,part,dividends=cash)
    if (any(part%status/=[qf_ok,qf_invalid,qf_ok])) error stop 'Invalid strike was not isolated'

    call make_cash_dividends([ex],[0._dp],empty,status)
    call heston_fd_price_strip(qf_call,s,strikes,t,r,q,p,batch,.true.,dividends=empty)
    call heston_fd_price_strip(qf_call,s,strikes,t,r,q,p,alt,.true.)
    if (any(batch%price/=alt%price)) error stop 'Zero dividend changed homogeneous strip'
    ! Cross tile boundary even with a short final tile.
    many=91.75_dp
    many(1)=82._dp
    many(63)=123._dp
    call heston_fd_price_strip(qf_call,s,many,t,r,q,p,large,.true.,64,18,40,dividends=cash)
    if (any(large%status/=qf_ok)) error stop 'Tiled cash strip failure'
    if (large(2)%price/=large(66)%price) error stop 'Tile boundary changed shared mesh'
    print '(a,2g14.6)', 'Cash strip max absolute comparison price and smooth gamma differences: ',ep,eg
contains
    subroutine compare(g,f,tol)
        type(heston_fd_result), intent(in) :: g,f
        real(dp), intent(in) :: tol
        if (g%status/=qf_ok .or. f%status/=qf_ok) error stop 'Cash strip pricing status'
        ep=max(ep,abs(g%price-f%price))
        if (abs(g%price-f%price)>tol) then
            print *, 'Cash strip versus scalar: ',g%price,f%price,tol
            error stop 'Cash strip price'
        end if
        if (g%greeks_status/=sv_greeks_ok .or. f%greeks_status/=sv_greeks_ok) return
        eg=max(eg,abs(g%gamma-f%gamma))
        if (abs(g%delta-f%delta)>.01_dp .or. abs(g%gamma-f%gamma)>.025_dp) error stop 'Cash strip Greeks'
    end subroutine compare
end program test_sv_cash_strip

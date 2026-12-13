program escrowed_dividend
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_finite
    use qf_equity, only: dp,qf_ok
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,make_cash_dividends, &
        exercise_schedule,make_exercise_schedule,fd_status_name
    use qf_fd_iv, only: fd_implied_vol,fd_iv_result,fd_iv_status_name
    implicit none
    character(4096) :: name
    type(cash_dividends) :: cash
    type(exercise_schedule), allocatable :: schedule
    type(fd_result) :: value, spot_jump
    type(fd_iv_result) :: iv,spot_iv
    real(dp), allocatable :: dates(:),amounts(:),decisions(:)
    real(dp) :: s,k,t,r,q,sigma,quote,h,vol,nan,spot_vol
    character(32) :: iv_status,spot_iv_status
    integer :: i,j,m,u,st,side,style,space,steps,nc,ne
    logical, allocatable :: american
    logical :: ok
    if (command_argument_count()/=1) error stop 'Usage: escrowed_dividend PANEL_FILE'
    call get_command_argument(1,name,status=st)
    if (st/=0) error stop 'Invalid panel filename'
    open(newunit=u,file=trim(name),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open escrowed dividend panel'
    read(u,*,iostat=st) m,space,steps
    if (st/=0) error stop 'Expected N_CASES SPACE_STEPS TIME_STEPS'
    if (m<1 .or. m>1024) error stop 'Invalid case count'
    print '(a)', 'case,escrowed_price,spot_jump_price,escrowed_delta,escrowed_gamma,escrowed_iv,'// &
        'spot_jump_iv,price_status,iv_status,spot_jump_iv_status'
    nan=ieee_value(0._dp,ieee_quiet_nan)
    ok=.true.
    do i=1,m
        read(u,*,iostat=st) side,style,s,k,t,r,q,sigma,nc,ne,quote
        if (st/=0) error stop 'Expected SIDE STYLE SPOT STRIKE YEARS R Q SIGMA CASH_COUNT EXERCISE_COUNT QUOTE'
        if (.not. ieee_is_finite(quote)) error stop 'Nonfinite market quote'
        if (style<0 .or. style>2 .or. (style/=2 .and. ne/=0)) error stop 'Invalid style or exercise count'
        if (nc<0 .or. nc>256 .or. ne<0 .or. ne>4096) error stop 'Invalid schedule count'
        allocate(dates(nc),amounts(nc),decisions(ne))
        do j=1,nc
            read(u,*,iostat=st) dates(j),amounts(j)
            if (st/=0) error stop 'Expected CASH_TIME AMOUNT'
        end do
        do j=1,ne
            read(u,*,iostat=st) h
            if (st/=0) error stop 'Expected EXERCISE_TIME'
            decisions(j)=h
        end do
        call make_cash_dividends(dates,amounts,cash,st)
        if (st/=qf_ok) error stop 'Invalid cash schedule'
        if (style==2) then
            allocate(schedule)
            call make_exercise_schedule(decisions,schedule,st)
            if (st/=qf_ok) error stop 'Invalid exercise schedule'
        else
            allocate(american)
            american=style==1
        end if
        value=finite_difference_price(side,s,k,t,r,q,sigma,space,steps,american=american,dividends=cash, &
            exercise=schedule,concentrated=.true.,escrowed=.true.)
        spot_jump=finite_difference_price(side,s,k,t,r,q,sigma,space,steps,american=american,dividends=cash, &
            exercise=schedule,concentrated=.true.,exercise_before_cash=.true.)
        vol=nan
        spot_vol=nan
        iv_status='not_requested'
        spot_iv_status='not_requested'
        if (quote>=0) then
            iv=fd_implied_vol(side,s,k,t,r,q,quote,space,steps,american=american,dividends=cash, &
                exercise=schedule,concentrated=.true.,escrowed=.true.)
            vol=iv%vol
            iv_status=fd_iv_status_name(iv%status)
            spot_iv=fd_implied_vol(side,s,k,t,r,q,quote,space,steps,american=american,dividends=cash, &
                exercise=schedule,concentrated=.true.,exercise_before_cash=.true.)
            spot_vol=spot_iv%vol
            spot_iv_status=fd_iv_status_name(spot_iv%status)
        end if
        print '(i0,6(a,es23.15e3),6a)',i,',',value%price,',',spot_jump%price,',',value%delta,',',value%gamma, &
            ',',vol,',',spot_vol,',',fd_status_name(value%status),',',trim(iv_status),',',trim(spot_iv_status)
        ok=ok.and.value%status==qf_ok
        if (allocated(american)) deallocate(american)
        if (allocated(schedule)) deallocate(schedule)
        deallocate(dates,amounts,decisions)
    end do
    close(u)
    if (.not. ok) stop 2
end program

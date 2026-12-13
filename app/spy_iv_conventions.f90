! Replay a locally prepared panel. Raw vendor data is not distributed.
program spy_iv_conventions
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_fd, only: cash_dividends,make_cash_dividends,fd_max_space,fd_max_time
    use qf_exercise, only: exercise_schedule,make_business_day_exercise
    use qf_variance_clock, only: variance_path,make_day_variance_clock,variance_years
    use qf_fd_quotes, only: fd_bid_ask_result,fd_bid_ask_iv,bid_ask_status_name
    use qf_fd_iv, only: fd_iv_status_name
    use qf_chain_text, only: csv_real
    implicit none
    character(80) :: source,arg
    character(10) :: trade,maturity,ex
    character(1) :: side_field
    character(4096) :: path
    character(24), parameter :: labels(5)=[character(24):: 'continuous', 'daily_today', 'daily_after_cutoff', &
        'daily_weighted', 'daily_same_total']
    integer :: u,rc,asof,expiry,ex_day,nx,nt,side,mode,holidays(1),n
    type(cash_dividends) :: dividends
    type(exercise_schedule) :: today,after
    type(variance_path) :: weighted,normalized
    type(fd_bid_ask_result) :: result(5)
    real(dp) :: s,k,r,t,bid,ask,cash,cash_time,clock_hour,ratio(5)
    if (command_argument_count()/=3) error stop 'Usage: spy_iv_conventions PANEL.csv SPACE_STEPS TIME_STEPS'
    call get_command_argument(1,path,status=rc)
    if (rc/=0) error stop 'bad panel path'
    call get_command_argument(2,arg,status=rc)
    if (rc/=0) error stop 'bad spatial grid'
    read(arg,*,iostat=rc) nx
    if (rc/=0) error stop 'bad spatial grid'
    call get_command_argument(3,arg,status=rc)
    if (rc/=0) error stop 'bad temporal grid'
    read(arg,*,iostat=rc) nt
    if (rc/=0) error stop 'bad temporal grid'
    if (nx<16 .or. nx>fd_max_space .or. mod(nx,2)/=0 .or. nt<1 .or. nt>fd_max_time) error stop 'bad grid'
    holidays=[iso_day('2022-12-26')]
    open(newunit=u,file=path,status='old',action='read')
    read(u,*)
    print '(a)', 'source,valuation,expiry,side,strike,mode,variance_ratio,bid_status,ask_status,band_status,bid_iv,ask_iv'
    n=0
    do
        read(u,*,iostat=rc) source,trade,maturity,side_field,s,k,bid,ask,r,ex,cash
        if (rc==iostat_end) exit
        if (rc/=0) error stop 'bad replay row'
        asof=iso_day(trade); expiry=iso_day(maturity)
        if (asof<1 .or. expiry<=asof) error stop 'bad replay dates'
        if (side_field/='C' .and. side_field/='P') error stop 'bad replay side'
        side=merge(qf_call,qf_put,side_field=='C')
        t=actual_365_fixed(asof,expiry)
        clock_hour=16
        if (source=='cboe1545') clock_hour=15.75_dp
        if (ex=='-') then
            call make_cash_dividends([real(dp)::],[real(dp)::],dividends,rc)
        else
            ex_day=iso_day(ex)
            if (ex_day<=asof .or. ex_day>expiry) error stop 'bad replay ex-date'
            ! Ex-dividend cash at the open, before any closing decision.
            cash_time=actual_365_fixed(asof,ex_day)-(clock_hour-9.5_dp)/(24*365)
            call make_cash_dividends([cash_time],[cash],dividends,rc)
        end if
        if (rc/=qf_ok) error stop 'invalid replay dividend'
        call make_business_day_exercise(asof,expiry,holidays,today,rc,include_valuation=.true.)
        if (rc/=qf_ok) error stop 'invalid replay calendar'
        call make_business_day_exercise(asof,expiry,holidays,after,rc,include_valuation=.false.)
        if (rc/=qf_ok) error stop 'invalid replay calendar after cutoff'
        call make_day_variance_clock(asof,expiry,holidays,.25_dp,weighted,rc,clock_hour=clock_hour)
        if (rc/=qf_ok) error stop 'invalid replay variance clock'
        call make_day_variance_clock(asof,expiry,holidays,.25_dp,normalized,rc,keep_total=.true.,clock_hour=clock_hour)
        if (rc/=qf_ok) error stop 'invalid normalized variance clock'
        result(1)=fd_bid_ask_iv(side,s,k,t,r,0._dp,bid,ask,nx,nt,dividends=dividends,concentrated=.true.)
        result(2)=fd_bid_ask_iv(side,s,k,t,r,0._dp,bid,ask,nx,nt,dividends=dividends,concentrated=.true.,exercise=today)
        result(3)=fd_bid_ask_iv(side,s,k,t,r,0._dp,bid,ask,nx,nt,dividends=dividends,concentrated=.true.,exercise=after)
        result(4)=fd_bid_ask_iv(side,s,k,t,r,0._dp,bid,ask,nx,nt,dividends=dividends,concentrated=.true., &
            exercise=today,variance_clock=weighted)
        result(5)=fd_bid_ask_iv(side,s,k,t,r,0._dp,bid,ask,nx,nt,dividends=dividends,concentrated=.true., &
            exercise=today,variance_clock=normalized)
        ratio=1
        ratio(4)=variance_years(weighted)/t
        ratio(5)=variance_years(normalized)/t
        do mode=1,5
            associate(a=>result(mode))
                print '(a)',trim(source)//','//trade//','//maturity//','//side_field//','//csv_real(k)//','// &
                    trim(labels(mode))//','//csv_real(ratio(mode))//','//fd_iv_status_name(a%bid%status)//','// &
                    fd_iv_status_name(a%ask%status)//','//bid_ask_status_name(a%status)//','// &
                    csv_real(a%bid%vol)//','//csv_real(a%ask%vol)
            end associate
        end do
        n=n+1
    end do
    close(u)
    if (n==0) error stop 'empty replay panel'
end program spy_iv_conventions

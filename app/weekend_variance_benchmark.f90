program weekend_variance_benchmark
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_variance_clock, only: variance_years
    use qf_exercise, only: exercise_event_grid
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,make_cash_dividends, &
        exercise_schedule,make_business_day_exercise,variance_path,make_day_variance_clock
    implicit none
    integer :: u,rc,start,last,d,side,include_today,n,j,status,nd,c,regime,nc
    integer :: closed(1)
    real(dp), parameter :: closed_weights(3)=[1._dp,.25_dp,.10_dp]
    real(dp) :: s,k,t,r,q,v,cash,spread,gap(2),berm(2),amer(2),times(1),amounts(1)
    real(dp), allocatable :: tau(:)
    character(64) :: id
    character(10) :: start_date,end_date,ex_date,holiday
    character(1) :: cp
    type(fd_result) :: a,b
    type(exercise_schedule) :: exercise
    type(variance_path) :: clock
    character(16) :: convention
    type(cash_dividends) :: dividends
    character(*), parameter :: fixture='fixtures/daily_exercise_cases.csv'
    if (command_argument_count()/=0) then
        error stop 'Usage: weekend_variance_benchmark (uses the included synthetic cases)'
    end if
    open(newunit=u,file=fixture,status='old',action='read')
    read(u,*)
    print '(a)', 'id,closed_weight,convention,variance_fraction,early_dates,american,bermudan,gap,'// &
        'coarse_gap,gap_grid_shift,scenario_spread,gap_fraction_of_spread'
    n=0
    do
        read(u,*,iostat=rc) id,cp,start_date,end_date,s,k,r,q,v,ex_date,cash,holiday,include_today,spread
        if (rc==iostat_end) exit
        if (rc/=0) error stop 'invalid benchmark row'
        if ((cp/='P' .and. cp/='C') .or. spread<=0) error stop 'invalid benchmark side or spread'
        side=merge(qf_call,qf_put,cp=='C')
        start=iso_day(start_date)
        last=iso_day(end_date)
        t=actual_365_fixed(start,last)
        nd=0
        if (holiday/='none') then
            nd=1
            closed(1)=iso_day(holiday)
        end if
        nc=nd
        call make_business_day_exercise(start,last,closed(:nc),exercise,status,include_today==1)
        if (status/=qf_ok) error stop 'invalid benchmark calendar'
        call exercise_event_grid(exercise,t,tau,status)
        if (status/=qf_ok) error stop 'invalid exercise times'
        nd=0
        if (ex_date/='none') then
            d=iso_day(ex_date)
            if (d<=start .or. d>=last) error stop 'invalid benchmark ex-date'
            nd=1
            ! Valuation, expiry and exercise at 16:00; cash drops at 09:30.
            times(1)=actual_365_fixed(start,d)-6.5_dp/(24*365)
            amounts(1)=cash
        end if
        call make_cash_dividends(times(:nd),amounts(:nd),dividends,status)
        if (status/=qf_ok) error stop 'invalid benchmark cash schedule'
        do c=1,size(closed_weights)
            do regime=1,2
                if (c==1 .and. regime==2) cycle
                convention='same_weekday_vol'
                if (regime==2) convention='same_total_var'
                call make_day_variance_clock(start,last,closed(:nc),closed_weights(c),clock,status,keep_total=regime==2)
                if (status/=qf_ok) error stop 'invalid variance path'
                do j=1,2
                    a=finite_difference_price(side,s,k,t,r,q,v,1024*j,1536*j,dividends=dividends, &
                        concentrated=.true.,exercise=exercise,american=.true.,variance_clock=clock)
                    b=finite_difference_price(side,s,k,t,r,q,v,1024*j,1536*j,dividends=dividends, &
                        concentrated=.true.,exercise=exercise,variance_clock=clock)
                    if (a%status/=qf_ok .or. b%status/=qf_ok) error stop 'benchmark solve failed'
                    amer(j)=a%price; berm(j)=b%price
                    gap(j)=amer(j)-berm(j)
                    if (gap(j)<-1.e-10_dp) error stop 'exercise ordering violated'
                end do
                print '(a,",",f4.2,",",a,",",es17.9,",",i0,7(",",es17.9))', &
                    trim(id),closed_weights(c),trim(convention),variance_years(clock)/t,size(tau), &
                    amer(2),berm(2),gap(2),gap(1),abs(gap(2)-gap(1)),spread,gap(2)/spread
            end do
        end do
        n=n+1
    end do
    close(u)
    if (n<1) error stop 'empty daily exercise fixture'
end program weekend_variance_benchmark

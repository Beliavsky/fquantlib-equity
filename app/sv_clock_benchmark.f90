program sv_clock_benchmark
    use qf_equity, only: dp,qf_call,qf_ok
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_bates_fd, only: bates_fd_price,bates_jumps,heston_parameters,heston_fd_result, &
        exercise_schedule,make_business_day_exercise,cash_dividends,make_cash_dividends, &
        variance_path,make_day_variance_clock
    use qf_variance_clock, only: variance_years
    implicit none
    type(heston_parameters), parameter :: model=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(bates_jumps), parameter :: jumps(2)=[bates_jumps(0._dp,0._dp,0._dp),bates_jumps(.65_dp,-.13_dp,.22_dp)]
    character(6), parameter :: names(2)=['Heston','Bates ']
    type(cash_dividends) :: cash
    type(exercise_schedule) :: weekdays
    type(variance_path) :: muted,uniform
    real(dp) :: t
    integer :: day0,expiry,st,k,i,j,nx,nv,nt
    character(16) :: arg
    type(heston_fd_result) :: f
    nx=320
    nv=80
    nt=240
    if (command_argument_count()>1) error stop 'Usage: sv_clock_benchmark [--fine]'
    if (command_argument_count()==1) then
        call get_command_argument(1,arg)
        if (arg/='--fine') error stop 'Usage: sv_clock_benchmark [--fine]'
        nx=480
        nv=120
        nt=360
    end if
    day0=iso_day('2025-01-02')
    expiry=iso_day('2025-01-31')
    t=actual_365_fixed(day0,expiry)
    call make_cash_dividends([3.75_dp/365],[15._dp],cash,st)
    if (st/=qf_ok) error stop 'dividend schedule'
    call make_business_day_exercise(day0,expiry,[integer ::],weekdays,st)
    if (st/=qf_ok) error stop 'weekday schedule'
    call make_day_variance_clock(day0,expiry,[integer ::],.25_dp,muted,st,keep_total=.true.)
    if (st/=qf_ok) error stop 'variance clock'
    call make_day_variance_clock(day0,expiry,[integer ::],1._dp,uniform,st)
    if (st/=qf_ok) error stop 'uniform clock'
    print '(a)', 'model,exercise,clock,price,variance_years'
    do k=1,2
        do j=1,2
            do i=1,2
                if (j==1) then
                    f=evaluate(i==2,jumps(k),uniform)
                else
                    f=evaluate(i==2,jumps(k),muted)
                end if
                if (f%status/=qf_ok) error stop 'benchmark price unavailable'
                print '(a,a,a,a,a,a,es18.10,a,es18.10)',trim(names(k)),',', &
                    trim(merge('weekday   ','continuous',i==2)),',',trim(merge('slow_weekend','uniform     ',j==2)), &
                    ',',f%price,',',merge(variance_years(muted),variance_years(uniform),j==2)
            end do
        end do
    end do
contains
    pure function evaluate(scheduled,jump,clock) result(out)
        logical, intent(in) :: scheduled
        type(bates_jumps), intent(in) :: jump
        type(variance_path), intent(in) :: clock
        type(heston_fd_result) :: out
        if (scheduled) then
            out=bates_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,model,jump, &
                 spot_steps=nx,variance_steps=nv,time_steps=nt,dividends=cash,exercise=weekdays,variance_clock=clock)
        else
            out=bates_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,model,jump, &
                 american=.true.,spot_steps=nx,variance_steps=nv,time_steps=nt,dividends=cash,variance_clock=clock)
        end if
    end function evaluate
end program sv_clock_benchmark

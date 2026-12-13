program bermudan_lsm
    use, intrinsic :: iso_fortran_env, only: error_unit
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,status_name
    use qf_exercise, only: exercise_schedule,make_exercise_schedule,max_exercise_dates
    use qf_cash, only: cash_dividends,make_cash_dividends,max_cash_events
    use qf_longstaff_schwartz, only: lsm_result,lsm_bermudan_price
    implicit none
    character(128) :: arg
    real(dp) :: market(6),times(max_exercise_dates),cash_times(max_cash_events),cash_amounts(max_cash_events)
    integer :: side,i,ios,n,ncash,sep,status,training,pricing,seed
    logical :: before
    type(exercise_schedule) :: schedule
    type(cash_dividends) :: dividends
    type(lsm_result) :: value

    if (command_argument_count()<7) call usage()
    call get_command_argument(1,arg,status=ios)
    if (ios/=0) call usage()
    select case (trim(arg))
    case ('C','c')
        side=qf_call
    case ('P','p')
        side=qf_put
    case default
        call usage()
    end select
    do i=1,6
        call get_command_argument(i+1,arg,status=ios)
        if (ios/=0) call usage()
        if (.not. numeric_arg(arg)) call usage()
        read(arg,*,iostat=ios) market(i)
        if (ios/=0) call usage()
    end do
    n=0
    ncash=0
    before=.false.
    training=32768
    pricing=131072
    seed=42
    do i=8,command_argument_count()
        call get_command_argument(i,arg,status=ios)
        if (ios/=0) call usage()
        if (index(arg,'--train=')==1) then
            if (.not. numeric_arg(arg(9:))) call usage()
            read(arg(9:),*,iostat=ios) training
        else if (index(arg,'--price=')==1) then
            if (.not. numeric_arg(arg(9:))) call usage()
            read(arg(9:),*,iostat=ios) pricing
        else if (index(arg,'--seed=')==1) then
            if (.not. numeric_arg(arg(8:))) call usage()
            read(arg(8:),*,iostat=ios) seed
        else if (index(arg,'--cash=')==1) then
            if (ncash==max_cash_events) call usage()
            sep=index(arg,':')
            if (sep<=8 .or. sep>=len_trim(arg)) call usage()
            if (.not. (numeric_arg(arg(8:sep-1)) .and. numeric_arg(arg(sep+1:)))) call usage()
            ncash=ncash+1
            read(arg(8:sep-1),*,iostat=ios) cash_times(ncash)
            if (ios/=0) call usage()
            read(arg(sep+1:),*,iostat=ios) cash_amounts(ncash)
        else if (arg=='--exercise-before-cash') then
            before=.true.
        else if (arg=='--exercise-after-cash') then
            before=.false.
        else
            if (n==max_exercise_dates .or. .not. numeric_arg(arg)) call usage()
            n=n+1
            read(arg,*,iostat=ios) times(n)
        end if
        if (ios/=0) call usage()
    end do
    call make_exercise_schedule(times(:n),schedule,status)
    if (status/=qf_ok) error stop 'invalid exercise schedule'
    call make_cash_dividends(cash_times(:ncash),cash_amounts(:ncash),dividends,status)
    if (status/=qf_ok) error stop 'invalid cash dividend schedule'
    value=lsm_bermudan_price(side,market(1),market(2),market(3),market(4),market(5),market(6),schedule,training,pricing,seed, &
        dividends=dividends,exercise_before_cash=before)
    if (value%status/=qf_ok) then
        write(error_unit,'(a)') trim(status_name(value%status))
        error stop 'Bermudan Monte Carlo pricing failed'
    end if
    print '(a)', 'price,standard_error,ci95_lower,ci95_upper,early_exercise_fraction,training_paths,pricing_paths,'// &
        'positive_payoff_paths,sparse_dates,reduced_rank_dates'
    print '(5(es22.14,:,","),5(i0,:,","))',value%price,value%standard_error,value%ci_lower,value%ci_upper, &
        value%early_exercise_fraction,value%training_paths,value%pricing_paths,value%positive_payoff_paths, &
        value%sparse_dates,value%reduced_rank_dates
contains
    pure elemental function numeric_arg(arg) result(ok)
        character(*), intent(in) :: arg
        logical :: ok
        ok=len_trim(arg)>0 .and. verify(trim(arg),'0123456789+-.eEdD')==0
    end function numeric_arg

    subroutine usage()
        write(error_unit,'(a)') 'Usage: bermudan_lsm C|P spot strike years rate yield vol [exercise_year ...] '// &
            '[--train=N] [--price=N] [--seed=N]'
        write(error_unit,'(a)') '  [--cash=TIME:AMOUNT ...] [--exercise-before-cash|--exercise-after-cash]'
        error stop 2
    end subroutine usage
end program bermudan_lsm

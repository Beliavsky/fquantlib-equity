program bates_bermudan
    use, intrinsic :: iso_fortran_env, only: error_unit
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,status_name
    use qf_exercise, only: exercise_schedule,make_exercise_schedule,max_exercise_dates
    use qf_cash, only: cash_dividends,make_cash_dividends,max_cash_events
    use qf_bates_lsm, only: heston_lsm_result,bates_bermudan_mc,heston_parameters,bates_jumps
    use qf_bates_lsm, only: bates_jump_intensity
    use qf_mc_curve_cli, only: mc_curve_args,forward_path,read_mc_curve_flag,load_mc_curves
    implicit none
    character(4096) :: arg
    character(128) :: expiry_field
    type(mc_curve_args) :: curve_options
    type(forward_path), allocatable :: rate_path,yield_path
    logical :: handled
    integer :: side,i,ios,training,pricing,steps,seed,n,status,ncash,sep
    real(dp) :: x(13),dates(max_exercise_dates),delta,se,cash_times(max_cash_events),amounts(max_cash_events)
    type(heston_parameters) :: model
    type(bates_jumps) :: jumps
    type(bates_jump_intensity), allocatable :: profile
    real(dp) :: jump_reversion,jump_long_run
    type(exercise_schedule) :: contract
    type(heston_lsm_result) :: a,b
    type(cash_dividends) :: dividends
    logical :: refine,before,stock_control
    if (command_argument_count()<14) call usage()
    call get_command_argument(1,arg,status=ios)
    if (ios/=0) call usage()
    select case (arg)
    case ('C','c')
        side=qf_call
    case ('P','p')
        side=qf_put
    case default
        call usage()
    end select
    do i=1,size(x)
        call get_command_argument(i+1,arg,status=ios)
        if (ios/=0) call usage()
        if (i==3) then
            if (len_trim(arg)>len(expiry_field)) call usage()
            expiry_field=arg(:len(expiry_field))
            cycle
        end if
        if (.not. numeric_arg(arg)) call usage()
        read(arg,*,iostat=ios) x(i)
        if (ios/=0) call usage()
    end do
    training=32768
    pricing=65536
    steps=64
    seed=42
    n=0
    ncash=0
    before=.false.
    refine=.false.
    stock_control=.false.
    do i=15,command_argument_count()
        call get_command_argument(i,arg,status=ios)
        if (ios/=0) call usage()
        call read_mc_curve_flag(arg,curve_options,handled)
        if (handled) cycle
        if (index(arg,'--train=')==1) then
            if (.not. numeric_arg(arg(9:))) call usage()
            read(arg(9:),*,iostat=ios) training
        else if (index(arg,'--price=')==1) then
            if (.not. numeric_arg(arg(9:))) call usage()
            read(arg(9:),*,iostat=ios) pricing
        else if (index(arg,'--steps=')==1) then
            if (.not. numeric_arg(arg(9:))) call usage()
            read(arg(9:),*,iostat=ios) steps
        else if (index(arg,'--seed=')==1) then
            if (.not. numeric_arg(arg(8:))) call usage()
            read(arg(8:),*,iostat=ios) seed
        else if (index(arg,'--jump-intensity=')==1) then
            if (allocated(profile)) call usage()
            sep=index(arg,':')
            if (sep<=18 .or. sep>=len_trim(arg)) call usage()
            if (.not. (numeric_arg(arg(18:sep-1)) .and. numeric_arg(arg(sep+1:)))) call usage()
            read(arg(18:sep-1),*,iostat=ios) jump_reversion
            if (ios/=0) call usage()
            read(arg(sep+1:),*,iostat=ios) jump_long_run
            if (ios/=0) call usage()
            allocate(profile)
            profile=bates_jump_intensity(x(11),jump_reversion,jump_long_run)
        else if (index(arg,'--cash=')==1) then
            if (ncash==max_cash_events) call usage()
            sep=index(arg,':')
            if (sep<=8 .or. sep>=len_trim(arg)) call usage()
            if (.not. (numeric_arg(arg(8:sep-1)) .and. numeric_arg(arg(sep+1:)))) call usage()
            ncash=ncash+1
            read(arg(8:sep-1),*,iostat=ios) cash_times(ncash)
            if (ios/=0) call usage()
            read(arg(sep+1:),*,iostat=ios) amounts(ncash)
        else if (arg=='--exercise-before-cash') then
            before=.true.
        else if (arg=='--exercise-after-cash') then
            before=.false.
        else if (arg=='--stock-control') then
            stock_control=.true.
        else if (arg=='--refine') then
            refine=.true.
        else
            if (n==max_exercise_dates .or. .not. numeric_arg(arg)) call usage()
            n=n+1
            read(arg,*,iostat=ios) dates(n)
        end if
        if (ios/=0) call usage()
    end do
    call make_exercise_schedule(dates(:n),contract,status)
    if (status/=qf_ok) error stop 'invalid exercise schedule'
    call make_cash_dividends(cash_times(:ncash),amounts(:ncash),dividends,status)
    if (status/=qf_ok) error stop 'invalid cash dividend schedule'
    call load_mc_curves(expiry_field,curve_options,x(3),rate_path,yield_path)
    model=heston_parameters(x(6),x(7),x(8),x(9),x(10))
    jumps=bates_jumps(x(11),x(12),x(13))
    a=bates_bermudan_mc(side,x(1),x(2),x(3),x(4),x(5),model,jumps,contract,training,pricing,steps,seed, &
        dividends,before,rate_path,yield_path,stock_control,profile)
    call verify_status(a)
    if (refine) then
        b=bates_bermudan_mc(side,x(1),x(2),x(3),x(4),x(5),model,jumps,contract,training,pricing,2*steps, &
            ieor(seed,1073741824),dividends,before,rate_path,yield_path,stock_control,profile)
        call verify_status(b)
    end if
    write(*,'(a)',advance='no') 'requested_steps,actual_heston_steps,price,standard_error,ci95_lower,ci95_upper,'// &
        'early_exercise_fraction,training_paths,pricing_paths,positive_payoffs,sparse_dates,reduced_rank_dates,'// &
        'change_from_base,conditional_change_se'
    if (stock_control) write(*,'(a)',advance='no') ',raw_price,raw_standard_error,stock_beta,stock_control_used'
    write(*,'()')
    call row(a,steps,0._dp,0._dp)
    if (refine) then
        delta=b%estimate%price-a%estimate%price
        se=norm2([b%estimate%standard_error,a%estimate%standard_error])
        call row(b,2*steps,delta,se)
    end if
contains
    pure elemental logical function numeric_arg(s) result(ok)
        character(*), intent(in) :: s
        ok=len_trim(s)>0 .and. verify(trim(s),'0123456789+-.eEdD')==0
    end function numeric_arg

    subroutine verify_status(out)
        type(heston_lsm_result), intent(in) :: out
        if (out%estimate%status==qf_ok) return
        write(error_unit,'(a)') trim(status_name(out%estimate%status))
        error stop 'Bates Bermudan Monte Carlo failed'
    end subroutine verify_status

    subroutine row(out,nstep,delta,se)
        type(heston_lsm_result), intent(in) :: out
        integer, intent(in) :: nstep
        real(dp), intent(in) :: delta,se
        associate(a=>out%estimate)
            write(*,'(2(i0,","),5(es23.14e3,","),5(i0,","),es23.14e3,",",es23.14e3)',advance='no') &
                nstep,out%simulation_steps,a%price,a%standard_error,a%ci_lower,a%ci_upper,a%early_exercise_fraction, &
                a%training_paths,a%pricing_paths,a%positive_payoff_paths,a%sparse_dates,a%reduced_rank_dates,delta,se
            if (stock_control) then
                write(*,'(3(",",es23.14e3),",",i0)',advance='no') &
                    merge(out%raw_price,a%price,out%stock_control_used), &
                    merge(out%raw_standard_error,a%standard_error,out%stock_control_used),out%stock_beta, &
                    merge(1,0,out%stock_control_used)
            end if
            write(*,'()')
        end associate
    end subroutine row

    subroutine usage()
        write(error_unit,'(a)') 'Usage: bates_bermudan C|P spot strike years|expiry r q v0 kappa theta sigma rho'
        write(error_unit,'(a)') '  lambda log_mean log_sd [exercise ...]'
        write(error_unit,'(a)') '  [--train=N] [--price=N] [--steps=N] [--seed=N] [--refine] [--stock-control]'
        write(error_unit,'(a)') '  [--jump-intensity=MEAN_REVERSION:LONG_RUN] (lambda is initial rate)'
        write(error_unit,'(a)') '  [--cash=TIME:AMOUNT ...] [--exercise-before-cash|--exercise-after-cash]'
        write(error_unit,'(a)') '  [--valuation-date=YYYY-MM-DD] [--curve=FILE] [--dividend-curve=FILE]'
        write(error_unit,'(a)') '  [--extrapolate] [--dividend-extrapolate]'
        error stop 2
    end subroutine usage
end program bates_bermudan

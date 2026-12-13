program sv_bermudan_strip
    use qf_equity, only: dp,qf_call,qf_put,status_name
    use qf_exercise, only: exercise_schedule,make_exercise_schedule,max_exercise_dates
    use qf_cash, only: cash_dividends,make_cash_dividends,max_cash_events
    use qf_heston_lsm, only: heston_lsm_result,heston_bermudan_mc_strip,heston_bermudan_mc_position,sv_mc_position
    use qf_bates_lsm, only: bates_bermudan_mc_strip,bates_bermudan_mc_position,bates_jumps,heston_parameters
    use qf_mc_curve_cli, only: mc_curve_args,forward_path,read_mc_curve_flag,load_mc_curves
    use qf_equity, only: qf_ok
    implicit none
    character(4096) :: arg
    character(128) :: expiry
    character :: right
    integer :: i,j,n,nexercise,ncash,ios,split,nt,np,steps,seed,status
    integer, allocatable :: sides(:)
    real(dp), allocatable :: strikes(:),quantity(:)
    type(sv_mc_position) :: position
    real(dp) :: market(9),bates(3),dates(max_exercise_dates),cash_times(max_cash_events),amounts(max_cash_events)
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(heston_lsm_result), allocatable :: out(:)
    type(exercise_schedule) :: exercise
    type(cash_dividends) :: dividends
    type(mc_curve_args) :: curve_options
    type(forward_path), allocatable :: rate_path,yield_path
    logical :: has_bates,before,control,handled,weighted
    if (command_argument_count()<10) call usage()
    do i=1,size(market)
        call get_command_argument(i,arg,status=ios)
        if (ios/=0) call usage()
        if (i==2) then
            if (len_trim(arg)>len(expiry)) call usage()
            expiry=arg(:len(expiry))
        else
            market(i)=parse_number(arg)
        end if
    end do
    allocate(sides(command_argument_count()-9),strikes(command_argument_count()-9), &
        quantity(command_argument_count()-9))
    quantity=1
    nt=32768
    np=65536
    steps=64
    seed=42
    n=0
    nexercise=0
    ncash=0
    has_bates=.false.
    before=.false.
    control=.false.
    weighted=.false.
    do i=10,command_argument_count()
        call get_command_argument(i,arg,status=ios)
        if (ios/=0) call usage()
        call read_mc_curve_flag(arg,curve_options,handled)
        if (handled) cycle
        if (index(arg,'--contract=')==1) then
            if (arg(13:13)/=':') call usage()
            n=n+1
            select case (arg(12:12))
            case ('C','c')
                sides(n)=qf_call
            case ('P','p')
                sides(n)=qf_put
            case default
                call usage()
            end select
            split=index(arg(14:),':')
            if (split==0) then
                strikes(n)=parse_number(arg(14:))
            else
                split=split+13
                strikes(n)=parse_number(arg(14:split-1))
                quantity(n)=parse_number(arg(split+1:))
                weighted=.true.
            end if
        else if (index(arg,'--exercise=')==1) then
            if (nexercise==max_exercise_dates) call usage()
            nexercise=nexercise+1
            dates(nexercise)=parse_number(arg(12:))
        else if (index(arg,'--cash=')==1) then
            if (ncash==max_cash_events) call usage()
            split=index(arg,':')
            if (split<=8 .or. split>=len_trim(arg)) call usage()
            ncash=ncash+1
            cash_times(ncash)=parse_number(arg(8:split-1))
            amounts(ncash)=parse_number(arg(split+1:))
        else if (index(arg,'--bates=')==1) then
            if (has_bates) call usage()
            do j=1,2
                split=index(arg,':')
                if (split<=9 .or. split>=len_trim(arg)) call usage()
                bates(j)=parse_number(arg(9:split-1))
                arg='--bates='//trim(arg(split+1:))
            end do
            bates(3)=parse_number(arg(9:))
            has_bates=.true.
        else if (index(arg,'--train=')==1) then
            nt=parse_integer(arg(9:))
        else if (index(arg,'--price=')==1) then
            np=parse_integer(arg(9:))
        else if (index(arg,'--steps=')==1) then
            steps=parse_integer(arg(9:))
        else if (index(arg,'--seed=')==1) then
            seed=parse_integer(arg(8:))
        else if (arg=='--exercise-before-cash') then
            before=.true.
        else if (arg=='--exercise-after-cash') then
            before=.false.
        else if (arg=='--stock-control') then
            control=.true.
        else
            call usage()
        end if
    end do
    if (n==0) call usage()
    call load_mc_curves(expiry,curve_options,market(2),rate_path,yield_path)
    call make_exercise_schedule(dates(:nexercise),exercise,status)
    if (status/=qf_ok) error stop 'Invalid exercise schedule'
    call make_cash_dividends(cash_times(:ncash),amounts(:ncash),dividends,status)
    if (status/=qf_ok) error stop 'Invalid cash dividend schedule'
    model=heston_parameters(market(5),market(6),market(7),market(8),market(9))
    if (has_bates) jump=bates_jumps(bates(1),bates(2),bates(3))
    if (weighted) then
        allocate(out(n))
        if (has_bates) then
            call bates_bermudan_mc_position(sides(:n),market(1),strikes(:n),market(2),market(3),market(4),model,jump, &
                quantity(:n),out,position,exercise,nt,np,steps,seed,dividends,before,rate_path,yield_path,control)
        else
            call heston_bermudan_mc_position(sides(:n),market(1),strikes(:n),market(2),market(3),market(4),model, &
                quantity(:n),out,position,exercise,nt,np,steps,seed,dividends,before,rate_path,yield_path,control)
        end if
    else if (has_bates) then
        out=bates_bermudan_mc_strip(sides(:n),market(1),strikes(:n),market(2),market(3),market(4),model,jump, &
            exercise,nt,np,steps,seed,dividends,before,rate_path,yield_path,control)
    else
        out=heston_bermudan_mc_strip(sides(:n),market(1),strikes(:n),market(2),market(3),market(4),model, &
            exercise,nt,np,steps,seed,dividends,before,rate_path,yield_path,control)
    end if
    write(*,'(a)',advance='no') 'side,strike,status,price,standard_error,ci95_lower,ci95_upper,early_exercise_fraction,'// &
        'training_paths,pricing_paths,positive_payoffs,sparse_dates,reduced_rank_dates,actual_heston_steps,'// &
        'raw_price,raw_standard_error,stock_beta,stock_control_used'
    if (weighted) write(*,'(a)',advance='no') ',quantity'
    write(*,'()')
    do i=1,n
        right=merge('C','P',sides(i)==qf_call)
        associate(row=>out(i),a=>out(i)%estimate)
            write(*,'(a,",",es23.14e3,",",a,5(",",es23.14e3),6(",",i0),3(",",es23.14e3),",",i0)',advance='no') &
                right,strikes(i),trim(status_name(a%status)),a%price,a%standard_error,a%ci_lower,a%ci_upper, &
                a%early_exercise_fraction,a%training_paths,a%pricing_paths,a%positive_payoff_paths, &
                a%sparse_dates,a%reduced_rank_dates,row%simulation_steps, &
                merge(row%raw_price,a%price,row%stock_control_used), &
                merge(row%raw_standard_error,a%standard_error,row%stock_control_used),row%stock_beta, &
                merge(1,0,row%stock_control_used)
            if (weighted) write(*,'(",",es23.14e3)',advance='no') quantity(i)
            write(*,'()')
        end associate
    end do
    if (weighted) then
        if (position%status==qf_ok) then
            write(*,'(a,a,4(",",es23.14e3),a,i0,a,3(",",es23.14e3),",",i0,",")') &
                'TOTAL,,',trim(status_name(position%status)),position%price,position%standard_error, &
                position%ci_lower,position%ci_upper,',,,',position%pricing_paths,',,,,', &
                position%raw_price,position%raw_standard_error,position%stock_beta,merge(1,0,position%stock_beta/=0)
        else
            write(*,'(a,a,a)') 'TOTAL,,',trim(status_name(position%status)),repeat(',',16)
        end if
    end if
contains
    function parse_number(field) result(value)
        character(*), intent(in) :: field
        real(dp) :: value
        integer :: stat
        if (len_trim(field)==0 .or. verify(trim(field),'0123456789+-.eEdD')/=0) call usage()
        read(field,*,iostat=stat) value
        if (stat/=0) call usage()
    end function parse_number

    function parse_integer(field) result(value)
        character(*), intent(in) :: field
        integer :: value,stat
        if (len_trim(field)==0 .or. verify(trim(field),'0123456789+-')/=0) call usage()
        read(field,*,iostat=stat) value
        if (stat/=0) call usage()
    end function parse_integer

    subroutine usage()
        error stop 'Usage: sv_bermudan_strip spot years|expiry r q v0 kappa theta sigma rho --contract=C:100[:QTY] [options]'
    end subroutine usage
end program sv_bermudan_strip

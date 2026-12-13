program sv_bermudan_calendar
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,status_name
    use qf_mc_curve_cli, only: mc_curve_args,forward_path,read_mc_curve_flag,load_mc_curves,parse_mc_maturity
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_cash, only: max_cash_events
    use qf_sv_mc_calendar
    implicit none
    type(mc_curve_args) :: options
    type(forward_path), allocatable :: rate_path,yield_path
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(calendar_mc_result) :: out
    character(4096) :: arg,fields(4)
    character(128), allocatable :: expiry(:),exercise_field(:)
    type(exercise_schedule), allocatable :: schedules(:)
    type(cash_dividends) :: dividends
    character(128) :: dividend_field(max_cash_events)
    real(dp) :: cash_time(max_cash_events),amount(max_cash_events)
    integer, allocatable :: exercise_leg(:)
    real(dp), allocatable :: exercise_time(:)
    integer, allocatable :: side(:)
    real(dp), allocatable :: strike(:),term(:),quantity(:)
    real(dp) :: market(8),bates(3),latest
    integer :: i,j,n,cap,stat,np,nt,ns,seed,nd,ncash
    logical :: handled,has_bates,exercise_pre,expiry_pre
    if (command_argument_count()<9) call usage()
    do i=1,size(market)
        call get_command_argument(i,arg,status=stat)
        if (stat/=0) call usage()
        market(i)=number(arg)
    end do
    cap=min(max_calendar_contracts,command_argument_count()-8)
    allocate(expiry(cap),side(cap),strike(cap),term(cap),quantity(cap))
    allocate(exercise_field(command_argument_count()-8),exercise_leg(command_argument_count()-8))
    np=65536
    nt=32768
    ns=64
    seed=42
    n=0
    nd=0
    ncash=0
    has_bates=.false.
    exercise_pre=.false.
    expiry_pre=.false.
    do i=9,command_argument_count()
        call get_command_argument(i,arg,status=stat)
        if (stat/=0) call usage()
        call read_mc_curve_flag(arg,options,handled)
        if (handled) cycle
        if (index(arg,'--leg=')==1) then
            if (n==cap) call usage()
            call split(arg(7:),fields)
            n=n+1
            select case (fields(1))
            case ('C','c')
                side(n)=qf_call
            case ('P','p')
                side(n)=qf_put
            case default
                call usage()
            end select
            strike(n)=number(fields(2))
            if (len_trim(fields(3))>len(expiry)) call usage()
            expiry(n)=trim(fields(3))
            quantity(n)=number(fields(4))
        else if (index(arg,'--exercise=')==1) then
            call split(arg(12:),fields(:2))
            if (len_trim(fields(2))>len(exercise_field)) call usage()
            nd=nd+1
            exercise_leg(nd)=integer_arg(fields(1))
            exercise_field(nd)=trim(fields(2))
        else if (index(arg,'--cash=')==1) then
            if (ncash==max_cash_events) call usage()
            call split(arg(8:),fields(:2))
            if (len_trim(fields(1))>len(dividend_field)) call usage()
            ncash=ncash+1
            dividend_field(ncash)=trim(fields(1))
            amount(ncash)=number(fields(2))
        else if (arg=='--exercise-before-cash') then
            exercise_pre=.true.
        else if (arg=='--exercise-after-cash') then
            exercise_pre=.false.
        else if (arg=='--expiry-before-cash') then
            expiry_pre=.true.
        else if (arg=='--expiry-after-cash') then
            expiry_pre=.false.
        else if (index(arg,'--train=')==1) then
            nt=integer_arg(arg(9:))
        else if (index(arg,'--bates=')==1) then
            if (has_bates) call usage()
            call split(arg(9:),fields(:3))
            do j=1,3
                bates(j)=number(fields(j))
            end do
            has_bates=.true.
        else if (index(arg,'--paths=')==1) then
            np=integer_arg(arg(9:))
        else if (index(arg,'--steps=')==1) then
            ns=integer_arg(arg(9:))
        else if (index(arg,'--seed=')==1) then
            seed=integer_arg(arg(8:))
        else
            call usage()
        end if
    end do
    if (n==0) call usage()
    do i=1,n
        call parse_mc_maturity(expiry(i),options,term(i))
    end do
    if (any(exercise_leg(:nd)<1) .or. any(exercise_leg(:nd)>n)) error stop 'Exercise flag names a nonexistent leg'
    allocate(schedules(n),exercise_time(nd))
    do i=1,nd
        call parse_mc_maturity(exercise_field(i),options,exercise_time(i))
    end do
    do i=1,n
        call make_exercise_schedule(pack(exercise_time,exercise_leg(:nd)==i),schedules(i),stat)
        if (stat/=qf_ok) error stop 'Invalid exercise schedule: use increasing dates within each leg'
    end do
    do i=1,ncash
        call parse_mc_maturity(dividend_field(i),options,cash_time(i))
    end do
    call make_cash_dividends(cash_time(:ncash),amount(:ncash),dividends,stat)
    if (stat/=qf_ok) error stop 'Invalid cash dividend schedule'
    j=maxloc(term(:n),dim=1)
    call load_mc_curves(expiry(j),options,latest,rate_path,yield_path)
    model=heston_parameters(market(4),market(5),market(6),market(7),market(8))
    if (has_bates) then
        jump=bates_jumps(bates(1),bates(2),bates(3))
        out=bates_bermudan_mc_calendar(side(:n),market(1),strike(:n),term(:n),market(2),market(3),model,jump, &
            quantity(:n),schedules,nt,np,ns,seed,rate_path,yield_path,dividends,exercise_pre,expiry_pre)
    else
        out=heston_bermudan_mc_calendar(side(:n),market(1),strike(:n),term(:n),market(2),market(3),model, &
            quantity(:n),schedules,nt,np,ns,seed,rate_path,yield_path,dividends,exercise_pre,expiry_pre)
    end if
    if (out%position%status/=qf_ok) error stop 'Calendar Monte Carlo: '//trim(status_name(out%position%status))
    print '(a)', 'right,strike,expiry,quantity,price,standard_error,ci95_lower,ci95_upper,early_fraction,'// &
        'training_paths,pricing_paths,actual_steps'
    do i=1,n
        associate(v=>out%legs(i))
            write(*,'(a,",",es23.14e3,",",a,6(",",es23.14e3),3(",",i0))') &
                merge('C','P',side(i)==qf_call),strike(i),trim(expiry(i)),quantity(i),v%price,v%standard_error, &
                v%ci_lower,v%ci_upper,v%early_exercise_fraction,out%training_paths,out%pricing_paths,out%simulation_steps
        end associate
    end do
    associate(v=>out%position)
        write(*,'(a,4(",",es23.14e3),",",3(",",i0))') 'TOTAL,,,',v%price,v%standard_error,v%ci_lower,v%ci_upper, &
            out%training_paths,out%pricing_paths,out%simulation_steps
    end associate
contains
    subroutine split(s,a)
        character(*), intent(in) :: s
        character(*), intent(out) :: a(:)
        integer :: i,left,right
        left=1
        do i=1,size(a)-1
            right=index(s(left:),':')
            if (right<=1) call usage()
            right=left+right-1
            a(i)=s(left:right-1)
            left=right+1
        end do
        if (left>len_trim(s) .or. index(s(left:),':')/=0) call usage()
        a(size(a))=s(left:)
    end subroutine split

    function number(s) result(x)
        character(*), intent(in) :: s
        real(dp) :: x
        integer :: ios
        if (len_trim(s)==0 .or. verify(trim(s),'0123456789+-.eEdD')/=0) call usage()
        read(s,*,iostat=ios) x
        if (ios/=0) call usage()
    end function number

    function integer_arg(s) result(x)
        character(*), intent(in) :: s
        integer :: x,ios
        if (len_trim(s)==0 .or. verify(trim(s),'0123456789+-')/=0) call usage()
        read(s,*,iostat=ios) x
        if (ios/=0) call usage()
    end function integer_arg

    subroutine usage()
        error stop 'Usage: sv_bermudan_calendar spot r q v0 kappa theta sigma rho --leg=C:100:EXPIRY:QTY [options]'
    end subroutine usage
end program sv_bermudan_calendar

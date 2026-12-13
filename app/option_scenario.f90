program option_scenario
    use iso_fortran_env, only: error_unit,iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_cash, only: max_cash_events
    use qf_dates, only: iso_day
    use qf_chain_text, only: read_record,split_fields,parse_real,valid_id,csv_real
    use qf_fd, only: fd_status_name
    use qf_dated_cash, only: dated_cash_on_valuation,dated_cash_on_expiry
    use qf_scenario_pnl, only: scenario_leg,market_shock,scenario_report,scenario_pnl
    implicit none

    integer, parameter :: leg_limit=2048, shock_limit=512
    character(2049) :: positions,scenarios,dividends,arg
    character(64) :: f(7),leg_ids(leg_limit),shock_ids(shock_limit)
    type(scenario_leg) :: legs(leg_limit)
    type(market_shock) :: shocks(shock_limit)
    type(scenario_report) :: report
    real(dp) :: spot,r,q,cash(max_cash_events),base_amt,value,v
    integer :: argc,valuation,ex_dates(max_cash_events),nx,nt,n,m,d,u,i,j

    argc = command_argument_count()
    if (argc /= 6 .and. argc /= 7 .and. argc /= 9) then
        write(error_unit,'(a)') &
            'Usage: option_scenario POSITIONS.csv SHOCKS.csv YYYY-MM-DD SPOT RATE YIELD [DIVIDENDS.csv|- [NX NT]]'
        stop 2
    end if
    positions = argument(1)
    scenarios = argument(2)
    valuation = iso_day(argument(3))
    if (valuation == 0) call fail('Invalid valuation date')
    arg = argument(4)
    spot = number(arg,'spot')
    arg = argument(5)
    r = number(arg,'rate')
    arg = argument(6)
    q = number(arg,'yield')
    dividends = '-'
    if (argc >= 7) dividends = argument(7)
    nx = 200
    nt = 200
    if (argc == 9) then
        nx = grid_arg(8)
        nt = grid_arg(9)
    end if

    call begin_csv(positions,'id,side,exercise,strike,expiry,volatility,quantity,multiplier',u)
    n = 0
    block
        character(64) :: lf(8)
        do
            if (.not. next_row(u,positions,lf)) exit
            if (n == leg_limit) call fail('Too many position rows')
            if (.not. valid_id(lf(1)) .or. lf(1) == 'TOTAL' .or. any(leg_ids(:n) == lf(1))) &
                call fail('Invalid, reserved or duplicate leg ID: '//trim(lf(1)))
            n = n+1
            leg_ids(n) = lf(1)
            select case(lf(2))
            case('C','c')
                legs(n)%side = qf_call
            case('P','p')
                legs(n)%side = qf_put
            case default
                call fail('Expected C or P on leg '//trim(lf(1)))
            end select
            select case(lf(3))
            case('A','a')
                legs(n)%american = .true.
            case('E','e')
                legs(n)%american = .false.
            case default
                call fail('Expected E or A on leg '//trim(lf(1)))
            end select
            legs(n)%strike = number(lf(4),'strike for '//trim(lf(1)))
            legs(n)%expiry = iso_day(lf(5))
            legs(n)%volatility = number(lf(6),'volatility for '//trim(lf(1)))
            legs(n)%quantity = number(lf(7),'quantity for '//trim(lf(1)))
            legs(n)%multiplier = number(lf(8),'multiplier for '//trim(lf(1)))
        end do
    end block
    close(u)
    if (n == 0) call fail('Position file has no legs')

    call begin_csv(scenarios,'id,spot_pct,vol_points',u)
    m = 1
    shock_ids(1) = 'BASE'
    shocks(1) = market_shock(0._dp,0._dp)
    do
        if (.not. next_row(u,scenarios,f(:3))) exit
        if (m == shock_limit) call fail('Too many shock rows')
        if (.not. valid_id(f(1)) .or. any(shock_ids(:m) == f(1))) &
            call fail('Invalid, reserved or duplicate shock ID: '//trim(f(1)))
        m = m+1
        shock_ids(m) = f(1)
        shocks(m) = market_shock(number(f(2),'spot_pct for '//trim(f(1))),number(f(3),'vol_points for '//trim(f(1))))
    end do
    close(u)

    d = 0
    if (dividends /= '-') then
        call begin_csv(dividends,'ex_date,amount',u)
        do
            if (.not. next_row(u,dividends,f(:2))) exit
            if (d == max_cash_events) call fail('Too many cash dividends')
            d = d+1
            ex_dates(d) = iso_day(f(1))
            if (ex_dates(d) == 0) call fail('Invalid ex-date: '//trim(f(1)))
            cash(d) = number(f(2),'dividend on '//trim(f(1)))
        end do
        close(u)
    end if

    report = scenario_pnl(valuation,spot,r,q,legs(:n),shocks(:m),nx,nt,ex_dates(:d),cash(:d))
    if (report%status /= qf_ok) then
        arg = 'Cannot reprice'
        if (report%bad_scenario > 0) arg = trim(arg)//' scenario '//trim(shock_ids(report%bad_scenario))
        if (report%bad_leg > 0) arg = trim(arg)//' leg '//trim(leg_ids(report%bad_leg))
        select case (report%status)
        case(dated_cash_on_valuation)
            call fail(trim(arg)//': dividend on valuation date')
        case(dated_cash_on_expiry)
            call fail(trim(arg)//': dividend on leg expiry')
        case default
            call fail(trim(arg)//': '//fd_status_name(report%status))
        end select
    end if

    write(*,'(a)') 'scenario,id,spot_pct,vol_points,base_unit_price,scenario_unit_price,base_value,scenario_value,pnl'
    do j = 1,m
        do i = 1,n
            v = legs(i)%quantity*legs(i)%multiplier
            base_amt = v*report%base_price(i)
            value = v*report%price(i,j)
            write(*,'(a)') prefix(j,leg_ids(i))//csv_real(report%base_price(i))//','//csv_real(report%price(i,j))// &
                ','//csv_real(base_amt)//','//csv_real(value)//','//csv_real(report%leg_pnl(i,j))
        end do
        write(*,'(a)') prefix(j,'TOTAL')//',,'//csv_real(report%base_value)//','// &
            csv_real(report%total_value(j))//','//csv_real(report%total_pnl(j))
    end do
contains
    function argument(index) result(value)
        integer, intent(in) :: index
        character(:), allocatable :: value
        integer :: size_arg,stat
        call get_command_argument(index,length=size_arg,status=stat)
        if (stat /= 0 .or. size_arg < 1 .or. size_arg > len(arg)) call fail('Missing or oversized argument')
        allocate(character(size_arg) :: value)
        call get_command_argument(index,value,status=stat)
        if (stat /= 0) call fail('Cannot read argument')
    end function argument

    function number(field,label) result(v)
        character(*), intent(in) :: field,label
        real(dp) :: v
        logical :: valid
        call parse_real(field,v,valid)
        if (.not. valid) call fail('Invalid number: '//label)
    end function number

    integer function grid_arg(index) result(k)
        integer, intent(in) :: index
        character(:), allocatable :: field
        integer :: stat
        field = argument(index)
        if (len(field) > 5 .or. verify(field,'0123456789') /= 0) call fail('Expected integer grid step count')
        read(field,*,iostat=stat) k
        if (stat /= 0) call fail('Invalid grid step count')
    end function grid_arg

    subroutine begin_csv(path,header,unit)
        character(*), intent(in) :: path,header
        integer, intent(out) :: unit
        character(2049) :: line
        integer :: stat
        open(newunit=unit,file=path,status='old',action='read',iostat=stat)
        if (stat /= 0) call fail('Cannot open '//trim(path))
        call read_record(unit,line,stat)
        if (stat /= 0 .or. line /= header) call fail('Expected header '//header//' in '//trim(path))
    end subroutine begin_csv

    logical function next_row(unit,path,fields) result(found)
        integer, intent(in) :: unit
        character(*), intent(in) :: path
        character(*), intent(out) :: fields(:)
        character(2049) :: line
        integer :: stat
        logical :: valid
        found = .false.
        do
            call read_record(unit,line,stat)
            if (stat == iostat_end) return
            if (stat /= 0) call fail('Cannot read record in '//trim(path))
            if (len_trim(line) > 0) exit
        end do
        call split_fields(trim(line),fields,valid)
        if (.not. valid) call fail('Wrong field count or oversized field in '//trim(path))
        found = .true.
    end function next_row

    pure function prefix(index,id) result(field)
        integer, intent(in) :: index
        character(*), intent(in) :: id
        character(:), allocatable :: field
        field = trim(shock_ids(index))//','//trim(id)//','//csv_real(shocks(index)%spot_pct)//','// &
            csv_real(shocks(index)%vol_points)//','
    end function prefix

    subroutine fail(message)
        character(*), intent(in) :: message
        write(error_unit,'(a)') message
        stop 2
    end subroutine fail
end program option_scenario

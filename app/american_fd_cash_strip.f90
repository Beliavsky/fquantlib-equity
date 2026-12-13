program american_fd_cash_strip
    use iso_fortran_env, only: error_unit,iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_fd, only: fd_result,fd_status_name,cash_dividends,make_cash_dividends,fd_max_space,fd_max_time
    use qf_fd_strip, only: finite_difference_strip,fd_damped_cn,fd_trbdf2
    use qf_cash, only: max_cash_events
    use qf_chain_text, only: read_record,split_fields,parse_real,valid_id,csv_real
    implicit none
    type :: contract
        character(256) :: id
        integer :: side
        real(dp) :: strike,vol
    end type
    character(18) :: input_header
    character(4097) :: record
    character(256) :: fields(4),arg
    character(:), allocatable :: path,cash_path,option
    character(32) :: row_label
    integer :: u,rc,length,i,row,n,d,grid(2),fields_needed,scheme,anchor_count
    logical :: ok,per_row,scheme_seen,mesh_seen
    real(dp) :: x(5),times(max_cash_events),amounts(max_cash_events),anchors(16)
    type(cash_dividends) :: dividends
    type(contract), allocatable :: items(:),grown(:)
    type(fd_result), allocatable :: results(:)

    if (command_argument_count()<9 .or. command_argument_count()>11) then
        call fail('Usage: american_fd_cash_strip SPOT YEARS RATE DIV_YIELD VOL|row NX NT CASH.csv STRIKES.csv'// &
            ' [--scheme=cn|trbdf2] [--mesh-strikes=K1,K2,...]')
    end if
    scheme=fd_damped_cn
    anchor_count=0
    scheme_seen=.false.
    mesh_seen=.false.
    do i=10,command_argument_count()
        call get_command_argument(i,length=length,status=rc)
        if (rc/=0 .or. length<1 .or. length>4096) call fail('Cannot read option')
        allocate(character(length)::option)
        call get_command_argument(i,option,status=rc)
        if (rc/=0) call fail('Cannot read option')
        if (index(option,'--mesh-strikes=')==1) then
            if (mesh_seen) call fail('Repeated --mesh-strikes option')
            mesh_seen=.true.
            call parse_anchors(option(16:))
        else
            if (scheme_seen) call fail('Repeated scheme or unknown option')
            scheme_seen=.true.
            select case(trim(option))
            case('--scheme=cn')
            case('--scheme=trbdf2')
                scheme=fd_trbdf2
            case default
                call fail('Expected --scheme=cn|trbdf2 or --mesh-strikes=K1,K2,...')
            end select
        end if
        deallocate(option)
    end do
    do i=1,4
        call get_command_argument(i,arg,status=rc)
        if (rc/=0) call fail('Cannot read numeric market argument')
        call parse_real(arg,x(i),ok)
        if (.not. ok) call fail('Invalid numeric market argument: '//trim(arg))
    end do
    call get_command_argument(5,arg,status=rc)
    if (rc/=0) call fail('Cannot read volatility argument')
    per_row=trim(arg)=='row'
    if (per_row) then
        fields_needed=4
        input_header='id,side,strike,vol'
    else
        fields_needed=3
        input_header='id,side,strike'
        call parse_real(arg,x(5),ok)
        if (.not. ok) call fail('Invalid volatility argument')
    end if
    do i=1,2
        call get_command_argument(5+i,arg,status=rc)
        if (rc/=0) call fail('Cannot read grid size')
        if (len_trim(arg)==0 .or. verify(trim(arg),'0123456789')/=0) call fail('Invalid grid size')
        read(arg,*,iostat=rc) grid(i)
        if (rc/=0) call fail('Invalid grid size')
    end do
    if (grid(1)<16 .or. grid(1)>fd_max_space .or. mod(grid(1),2)/=0 .or. &
        grid(2)<1 .or. grid(2)>fd_max_time) call fail('Grid outside supported range')
    call get_command_argument(8,length=length,status=rc)
    if (rc/=0 .or. length<1) call fail('Missing cash schedule CSV path')
    allocate(character(length)::cash_path)
    call get_command_argument(8,cash_path,status=rc)
    if (rc/=0) call fail('Cannot read cash schedule CSV path')
    open(newunit=u,file=cash_path,status='old',action='read',iostat=rc)
    if (rc/=0) call fail('Cannot open '//cash_path)
    call read_record(u,record,rc)
    if (rc/=0 .or. trim(record)/='years,cash') call fail('Expected cash CSV header: years,cash')
    d=0
    do
        call read_record(u,record,rc)
        if (rc==iostat_end) exit
        if (rc/=0) call fail('Could not read cash row')
        if (len_trim(record)==0) cycle
        if (d==max_cash_events) call fail('Too many cash events')
        call split_fields(trim(record),fields(:2),ok)
        if (.not. ok) call fail('Expected two cash fields')
        d=d+1
        call parse_real(fields(1),times(d),ok)
        if (.not. ok) call fail('Invalid dividend time')
        call parse_real(fields(2),amounts(d),ok)
        if (.not. ok) call fail('Invalid dividend cash amount')
    end do
    close(u)
    call make_cash_dividends(times(:d),amounts(:d),dividends,rc)
    if (rc/=qf_ok) call fail('Invalid dividend schedule')
    if (any(times(:d)>=x(2))) call fail('Dividend at or after expiry')
    call get_command_argument(9,length=length,status=rc)
    if (rc/=0 .or. length<1) call fail('Missing strikes CSV path')
    allocate(character(length)::path)
    call get_command_argument(9,path,status=rc)
    if (rc/=0) call fail('Cannot read strikes CSV path')
    open(newunit=u,file=path,status='old',action='read',iostat=rc)
    if (rc/=0) call fail('Cannot open '//path)
    call read_record(u,record,rc)
    if (rc/=0 .or. trim(record)/=input_header) call fail('Expected CSV header: '//trim(input_header))
    allocate(items(64))
    row=1
    n=0
    do
        call read_record(u,record,rc)
        if (rc==iostat_end) exit
        row=row+1
        write(row_label,'(i0)') row
        if (rc/=0) call fail(path//':'//trim(row_label)//': unreadable CSV row')
        if (len_trim(record)==0) cycle
        call split_fields(trim(record),fields(:fields_needed),ok)
        if (.not. ok) call fail(path//':'//trim(row_label)//': unexpected number of CSV fields')
        if (.not. valid_id(fields(1))) call fail(path//':'//trim(row_label)//': invalid id')
        if (n==size(items)) then
            if (n>huge(n)/2) call fail('Input strip too large')
            allocate(grown(2*n),stat=rc)
            if (rc/=0) call fail('Not enough memory for input strip')
            grown(:n)=items
            call move_alloc(grown,items)
        end if
        n=n+1
        items(n)%id=fields(1)
        select case (trim(fields(2)))
        case ('C','c')
            items(n)%side=qf_call
        case ('P','p')
            items(n)%side=qf_put
        case default
            items(n)%side=0
        end select
        call parse_real(fields(3),items(n)%strike,ok)
        if (.not. ok) then
            items(n)%strike=0
            items(n)%side=0
        end if
        if (per_row) then
            call parse_real(fields(4),items(n)%vol,ok)
            if (.not. ok) then
                items(n)%vol=0
                items(n)%side=0
            end if
        else
            items(n)%vol=x(5)
        end if
    end do
    close(u)
    results=finite_difference_strip(items(:n)%side,x(1),items(:n)%strike,x(2),x(3),x(4),items(:n)%vol,grid(1),grid(2), &
        dividends=dividends,time_scheme=scheme,mesh_strikes=anchors(:anchor_count))
    print '(a)','id,status,price,delta,gamma'
    do i=1,n
        associate(value=>results(i))
            print '(a)',trim(items(i)%id)//','//fd_status_name(value%status)//','//csv_real(value%price)//','// &
                csv_real(value%delta)//','//csv_real(value%gamma)
        end associate
    end do
contains
    subroutine parse_anchors(list)
        character(*), intent(in) :: list
        integer :: start,j,last
        logical :: parsed
        start=1
        last=len_trim(list)
        do j=1,last+1
            if (j<=last) then
                if (list(j:j)/=',') cycle
            end if
            if (j==start .or. anchor_count==size(anchors)) call fail('Expected 1 to 16 comma-separated mesh strikes')
            anchor_count=anchor_count+1
            call parse_real(list(start:j-1),anchors(anchor_count),parsed)
            if (.not. parsed) call fail('Invalid mesh strike')
            if (anchors(anchor_count)<1.e-100_dp .or. anchors(anchor_count)>1.e100_dp) call fail('Invalid mesh strike')
            start=j+1
        end do
    end subroutine parse_anchors

    subroutine fail(message)
        character(*), intent(in) :: message
        write(error_unit,'(a)') message
        stop 2
    end subroutine
end program american_fd_cash_strip

program american_qdfp_strip
    use iso_fortran_env, only: error_unit,iostat_end
    use qf_equity, only: dp,qf_call,qf_put
    use qf_qdfp, only: qdfp_result,qdfp_strip,qdfp_status_name,qdfp_branch_name
    use qf_chain_text, only: read_record,split_fields,parse_real,valid_id,csv_real
    implicit none
    type :: contract
        character(256) :: id
        integer :: side
        real(dp) :: strike
    end type
    character(*), parameter :: input_header='id,side,strike'
    character(4097) :: record
    character(256) :: fields(3),arg
    character(:), allocatable :: path
    character(32) :: row_label
    integer :: u,rc,length,i,row,n
    logical :: ok
    real(dp) :: x(5)
    type(contract), allocatable :: items(:),grown(:)
    type(qdfp_result), allocatable :: results(:)

    if (command_argument_count()/=6) call fail('Usage: american_qdfp_strip SPOT YEARS RATE DIVIDEND_YIELD VOL STRIKES.csv')
    do i=1,5
        call get_command_argument(i,arg,status=rc)
        if (rc/=0) call fail('Cannot read numeric market argument')
        call parse_real(arg,x(i),ok)
        if (.not. ok) call fail('Invalid numeric market argument: '//trim(arg))
    end do
    call get_command_argument(6,length=length,status=rc)
    if (rc/=0 .or. length<1) call fail('Missing CSV path')
    allocate(character(length)::path)
    call get_command_argument(6,path,status=rc)
    if (rc/=0) call fail('Cannot read CSV path')
    open(newunit=u,file=path,status='old',action='read',iostat=rc)
    if (rc/=0) call fail('Cannot open '//path)
    call read_record(u,record,rc)
    if (rc/=0 .or. trim(record)/=input_header) call fail('Expected CSV header: '//input_header)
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
        call split_fields(trim(record),fields,ok)
        if (.not. ok) call fail(path//':'//trim(row_label)//': expected three CSV fields')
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
    end do
    close(u)
    results=qdfp_strip(items(:n)%side,x(1),items(:n)%strike,x(2),x(3),x(4),x(5))

    print '(a)','id,status,price,branch,exercise_boundary'
    do i=1,n
        associate(value=>results(i))
            print '(a)',trim(items(i)%id)//','//trim(qdfp_status_name(value%status))//','//csv_real(value%price)//','// &
                trim(qdfp_branch_name(value%branch))//','//csv_real(value%exercise_boundary)
        end associate
    end do
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write(error_unit,'(a)') message
        stop 2
    end subroutine
end program american_qdfp_strip

program american_baw
    use iso_fortran_env, only: error_unit,iostat_end
    use qf_equity, only: dp,qf_call,qf_put
    use qf_baw, only: baw_result,baw_price,baw_status_name,baw_branch_name
    use qf_chain_text, only: read_record,split_fields,parse_real,valid_id,csv_real
    implicit none
    character(*), parameter :: input_header='id,side,spot,strike,years,rate,dividend_yield,vol'
    character(4097) :: record
    character(256) :: fields(8)
    character(:), allocatable :: path
    character(32) :: row_label,iterations
    integer :: unit,rc,length,side,j,row
    logical :: ok
    real(dp) :: x(6)
    type(baw_result) :: result

    if (command_argument_count() /= 1) call fail('Usage: american_baw INPUT.csv')
    call get_command_argument(1,length=length,status=rc)
    if (rc /= 0 .or. length == 0) call fail('Missing input CSV path')
    allocate(character(length) :: path)
    call get_command_argument(1,path,status=rc)
    if (rc /= 0) call fail('Could not read input CSV path')
    open(newunit=unit,file=path,status='old',action='read',iostat=rc)
    if (rc /= 0) call fail('Cannot open '//path)
    call read_record(unit,record,rc)
    if (rc /= 0 .or. trim(record) /= input_header) call fail('Expected CSV header: '//input_header)
    print '(a)','id,status,price,branch,critical_spot,iterations'
    row = 1
    do
        call read_record(unit,record,rc)
        if (rc == iostat_end) exit
        row = row+1
        write(row_label,'(i0)') row
        if (rc /= 0) call fail(path//':'//trim(row_label)//': unreadable CSV row')
        if (len_trim(record) == 0) cycle
        call split_fields(trim(record),fields,ok)
        if (.not. ok) call fail(path//':'//trim(row_label)//': expected eight CSV fields')
        if (.not. valid_id(fields(1))) call fail(path//':'//trim(row_label)//': invalid id')
        select case(trim(fields(2)))
        case('C','c')
            side = qf_call
        case('P','p')
            side = qf_put
        case default
            side = 0
        end select
        do j = 1,size(x)
            call parse_real(fields(j+2),x(j),ok)
            if (.not. ok) exit
        end do
        if (.not. ok .or. side == 0) then
            print '(a)',trim(fields(1))//',invalid,,,,'
            cycle
        end if
        result = baw_price(side,x(1),x(2),x(3),x(4),x(5),x(6))
        write(iterations,'(i0)') result%iterations
        print '(a)',trim(fields(1))//','//baw_status_name(result%status)//','//csv_real(result%price)//','// &
            baw_branch_name(result%branch)//','//csv_real(result%critical_spot)//','//trim(iterations)
    end do
    close(unit)
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write(error_unit,'(a)') message
        stop 2
    end subroutine fail
end program american_baw

program tail_probability
    use qf_equity, only: dp,qf_ok,status_name
    use qf_tail_bounds, only: tail_quote,tail_bounds_result,risk_neutral_tail_bounds,tail_max_quotes
    implicit none
    type(tail_bounds_result) :: bounds
    type(tail_quote), allocatable :: quotes(:)
    real(dp), allocatable :: cuts(:)
    character(4096) :: path, line
    integer :: unit, st, nq, nc, i
    real(dp) :: forward, discount
    logical :: ok

    if (command_argument_count() /= 1) error stop 'Usage: tail_probability PANEL_FILE'
    call get_command_argument(1,path,status=st)
    if (st /= 0) error stop 'Invalid panel filename'
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=st)
    if (st /= 0) error stop 'Cannot open tail probability panel'
    call read_line()
    forward = -1
    discount = -1
    nq = -1
    nc = -1
    read(line,*,iostat=st) forward,discount,nq,nc
    if (st /= 0) error stop 'Expected FORWARD DISCOUNT QUOTE_COUNT THRESHOLD_COUNT'
    if (nq < 0 .or. nq > tail_max_quotes .or. nc < 1 .or. nc > 256) error stop 'Invalid panel counts'
    allocate(quotes(nq),cuts(nc))
    quotes = tail_quote(0,-1._dp,-1._dp,-1._dp)
    cuts = -1
    do i = 1,nq
        call read_line()
        read(line,*,iostat=st) quotes(i)%side,quotes(i)%strike,quotes(i)%bid,quotes(i)%ask
        if (st /= 0) error stop 'Expected SIDE STRIKE BID ASK'
    end do
    do i = 1,nc
        call read_line()
        read(line,*,iostat=st) cuts(i)
        if (st /= 0) error stop 'Expected one threshold per row'
    end do
    do
        read(unit,'(a)',iostat=st) line
        if (is_iostat_end(st)) exit
        if (st /= 0) error stop 'Could not read tail probability panel'
        if (len_trim(line) > 0) error stop 'Unexpected trailing input'
    end do
    close(unit)

    print '(a)', 'threshold,lower_probability,upper_probability,width,status'
    ok = .true.
    do i = 1,nc
        bounds = risk_neutral_tail_bounds(forward,discount,cuts(i),quotes)
        print '(es24.16e3,3(a,es24.16e3),a,a)',cuts(i),',',bounds%lower,',',bounds%upper,',', &
            bounds%width,',',trim(status_name(bounds%status))
        ok = ok .and. bounds%status == qf_ok
    end do
    if (.not. ok) stop 2
contains
    subroutine read_line()
        read(unit,'(a)',iostat=st) line
        if (st /= 0) error stop 'Incomplete tail probability panel'
        ! Fortran list-directed input otherwise accepts skipped and repeated fields.
        if (scan(line,'/!,*;') /= 0) error stop 'Expected whitespace-separated numbers'
    end subroutine
end program

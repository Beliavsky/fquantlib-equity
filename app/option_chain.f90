program option_chain
    use iso_fortran_env, only: error_unit, iostat_end
    use qf_equity
    implicit none
    type(iv_result) :: iv
    type(lirs_iv_result) :: accelerated
    type(bsm_result) :: g
    character(4096) :: line, filename
    character(256) :: fields(7), msg
    real(dp) :: v(6)
    integer :: u, ios, side, row, j, arg_status
    logical :: ok, use_lirs
    if (command_argument_count() < 1 .or. command_argument_count() > 2) then
        write(error_unit,'(a)') 'Usage: option_chain INPUT.csv [--lirs]'
        stop 2
    end if
    call get_command_argument(1,filename,status=arg_status)
    if (arg_status /= 0) error stop 'could not read input path'
    use_lirs=command_argument_count()==2
    if (use_lirs) then
        call get_command_argument(2,msg,status=arg_status)
        if (arg_status/=0.or.trim(msg)/='--lirs') error stop 'expected --lirs'
    end if
    open(newunit=u,file=trim(filename),status='old',action='read',iostat=ios,iomsg=msg)
    if (ios /= 0) then
        write(error_unit,'(a)') trim(msg)
        stop 2
    end if
    read(u,'(a)',iostat=ios) line
    if (ios /= 0) error stop 'missing CSV header'
    if (trim(line) /= 'side,spot,strike,years,rate,dividend_yield,price') error stop 'unexpected CSV header'
    print '(a)', 'line,status,implied_vol,delta,vega,reprice_error,vol_uncertainty'
    row = 1
    do
        read(u,'(a)',iostat=ios) line
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'failed to read CSV input'
        row = row+1
        if (len_trim(line) == 0) cycle
        call split_line(trim(line),fields,ok)
        if (ok) then
            select case (fields(1))
            case ('C','c')
                side = qf_call
            case ('P','p')
                side = qf_put
            case default
                ok = .false.
            end select
        end if
        if (ok) then
            do j = 1,6
                if (verify(trim(fields(j+1)),'0123456789+-eEdD.') /= 0) then
                    ok = .false.
                    exit
                end if
                read(fields(j+1),*,iostat=ios) v(j)
                if (ios /= 0) then
                    ok = .false.
                    exit
                end if
            end do
        end if
        if (.not. ok) then
            print '(i0,a)', row,',bad_csv,,,,,'
            cycle
        end if
        if (use_lirs) then
            accelerated=bsm_implied_vol_lirs(side,v(1),v(2),v(3),v(4),v(5),v(6))
            iv=accelerated%iv
            g=bsm_price_greeks(side,v(1),v(2),v(3),v(4),v(5),iv%vol)
        else
            call bsm_chain(side,v(1),v(2),v(3),v(4),v(5),v(6),iv,g)
        end if
        print '(i0,a,a,5(a,es24.16e3))',row,',',status_name(iv%status), &
            ',',iv%vol,',',g%delta,',',g%vega,',',iv%price_error,',',iv%vol_uncertainty
    end do
    close(u)
contains
    pure subroutine split_line(record,parts,valid)
        character(*), intent(in) :: record
        character(*), intent(out) :: parts(:)
        logical, intent(out) :: valid
        integer :: i, first, last, comma
        valid = .false.
        first = 1
        do i = 1,size(parts)
            if (first > len(record)) return
            comma = index(record(first:),',')
            if (i == size(parts)) then
                if (comma /= 0) return
                last = len(record)
            else
                if (comma == 0) return
                last = first+comma-2
            end if
            if (last < first .or. last-first+1 > len(parts)) return
            parts(i) = adjustl(record(first:last))
            if (len_trim(parts(i)) == 0) return
            first = last+2
        end do
        valid = .true.
    end subroutine split_line
end program option_chain

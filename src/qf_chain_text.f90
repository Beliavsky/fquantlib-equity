! Text helpers for the unquoted chain CSV input.
module qf_chain_text
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use iso_fortran_env, only: iostat_eor
    use qf_equity, only: dp
    implicit none
    private
    public :: read_record, split_fields, parse_real, valid_id, csv_real, record_too_long
    integer, parameter :: record_too_long = 1
    character(*), parameter :: digits = '0123456789'
contains
    subroutine read_record(unit,record,status)
        integer, intent(in) :: unit
        character(*), intent(out) :: record
        integer, intent(out) :: status
        integer :: n
        ! The caller supplies one extra character beyond the record limit.
        ! Nonadvancing input detects lines that would otherwise be truncated.
        read(unit,'(a)',advance='no',size=n,iostat=status) record
        select case(status)
        case(iostat_eor)
            status = 0
            if (n > 0) then
                if (record(n:n) == achar(13)) record(n:n) = ' '
            end if
        case(0)
            read(unit,'()',iostat=status)
            if (status == 0) status = record_too_long
        end select
    end subroutine read_record

    pure subroutine split_fields(record,fields,ok)
        character(*), intent(in) :: record
        character(*), intent(out) :: fields(:)
        logical, intent(out) :: ok
        integer :: i, first, last, comma
        ok = .false.
        first = 1
        do i = 1,size(fields)
            if (first > len(record)) return
            comma = index(record(first:),',')
            if (i == size(fields)) then
                if (comma /= 0) return
                last = len(record)
            else
                if (comma == 0) return
                last = first+comma-2
            end if
            if (last-first+1 > len(fields)) return
            fields(i) = adjustl(record(first:last))
            first = last+2
        end do
        ok = .true.
    end subroutine split_fields

    pure elemental logical function valid_id(field) result(ok)
        character(*), intent(in) :: field
        character(*), parameter :: alphabet = &
            'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-'
        ok = len_trim(field) > 0 .and. verify(trim(field),alphabet) == 0
    end function valid_id

    pure subroutine parse_real(field,val,ok)
        character(*), intent(in) :: field
        real(dp), intent(out) :: val
        logical, intent(out) :: ok
        integer :: i,n,nd,nleft,first,exponent,esign,d,ios,order
        logical :: dot
        val = 0
        ok = .false.
        n = len_trim(field)
        if (n == 0) return
        i = 1
        if (scan(field(i:i),'+-') /= 0) i = i+1
        nd = 0
        nleft = 0
        first = 0
        dot = .false.
        do while (i <= n)
            d = index(digits,field(i:i))-1
            if (d >= 0) then
                nd = nd+1
                if (.not. dot) nleft = nleft+1
                if (first == 0 .and. d > 0) first = nd
            else if (field(i:i) == '.' .and. .not. dot) then
                dot = .true.
            else
                exit
            end if
            i = i+1
        end do
        if (nd == 0) return
        exponent = 0
        esign = 1
        if (i <= n) then
            if (scan(field(i:i),'EeDd') == 0) return
            i = i+1
            if (i > n) return
            if (field(i:i) == '-') esign = -1
            if (scan(field(i:i),'+-') /= 0) i = i+1
            if (i > n) return
            do while (i <= n)
                d = index(digits,field(i:i))-1
                if (d < 0) return
                ! Saturate hostile exponents before doing integer arithmetic.
                exponent = min(10000,10*exponent+d)
                i = i+1
            end do
        end if
        if (first == 0) then
            ok = .true.
            return
        end if
        ! Keep decimal reads safe even if the compiler traps under/overflow.
        order = esign*exponent+nleft-first
        if (abs(order) > 250) return
        read(field,*,iostat=ios) val
        ok = ios == 0
    end subroutine parse_real

    pure function csv_real(val) result(field)
        real(dp), intent(in) :: val
        character(:), allocatable :: field
        character(24) :: buffer
        field = ''
        if (.not. ieee_is_finite(val)) return
        write(buffer,'(es24.16e3)') val
        field = trim(adjustl(buffer))
    end function csv_real
end module qf_chain_text

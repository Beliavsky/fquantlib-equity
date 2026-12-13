module qf_dates
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp
    implicit none
    private
    integer, parameter, public :: invalid_date = 0
    integer, parameter :: last_day = 3652059
    character(*), parameter :: digits = '0123456789'
    public :: iso_day,valid_day,actual_365_fixed
contains
    pure elemental integer function iso_day(text) result(day)
        character(*), intent(in) :: text
        integer, parameter :: month_lengths(12) = [31,28,31,30,31,30,31,31,30,31,30,31]
        integer, parameter :: month_offsets(12) = [0,31,59,90,120,151,181,212,243,273,304,334]
        integer :: y,m,d,yy,last
        logical :: leap
        day = invalid_date
        if (len_trim(text) /= 10) return
        if (text(5:5) /= '-' .or. text(8:8) /= '-') return
        y = decimal(text(:4))
        m = decimal(text(6:7))
        d = decimal(text(9:10))
        if (y < 1 .or. m < 1 .or. m > 12 .or. d < 1) return
        leap = mod(y,4) == 0 .and. (mod(y,100) /= 0 .or. mod(y,400) == 0)
        last = month_lengths(m)
        if (leap .and. m == 2) last = last+1
        if (d > last) return
        yy = y-1
        day = 365*yy + yy/4 - yy/100 + yy/400 + month_offsets(m) + d
        if (leap .and. m > 2) day = day+1
    end function iso_day

    pure elemental integer function decimal(text) result(n)
        character(*), intent(in) :: text
        integer :: i,j
        n = 0
        do i = 1,len(text)
            j = index(digits,text(i:i))-1
            if (j < 0) then
                n = -1
                return
            end if
            n = 10*n+j
        end do
    end function decimal

    pure elemental logical function valid_day(day)
        integer, intent(in) :: day
        valid_day = day >= 1 .and. day <= last_day
    end function valid_day

    pure elemental real(dp) function actual_365_fixed(start_day,end_day) result(t)
        integer, intent(in) :: start_day,end_day
        t = ieee_value(0._dp,ieee_quiet_nan)
        if (.not. valid_day(start_day) .or. .not. valid_day(end_day)) return
        t = real(end_day-start_day,dp)/365._dp
    end function actual_365_fixed
end module qf_dates

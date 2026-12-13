module qf_variance_clock
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_dates, only: valid_day,actual_365_fixed
    implicit none
    private
    integer, parameter :: max_knots=8192
    type, public :: variance_path
        real(dp), allocatable :: ends(:),weights(:)
    end type variance_path
    public :: valid_variance_path,make_day_variance_clock,variance_years
contains
    pure function valid_variance_path(path,t) result(ok)
        type(variance_path), intent(in) :: path
        real(dp), intent(in) :: t
        logical :: ok
        integer :: n
        ok=.false.
        if (.not. allocated(path%ends) .or. .not. allocated(path%weights)) return
        n=size(path%ends)
        if (n/=size(path%weights) .or. n>max_knots) return
        if (t==0) then
            ok=n==0
            return
        end if
        if (n==0) return
        if (.not. all(ieee_is_finite(path%ends)) .or. .not. all(ieee_is_finite(path%weights))) return
        if (path%ends(n)/=t .or. path%ends(1)<=0) return
        if (any(path%ends(2:)<=path%ends(:n-1))) return
        if (any(path%weights<1.e-6_dp) .or. any(path%weights>1.e6_dp)) return
        ok=.true.
    end function

    pure real(dp) function variance_years(path) result(years)
        type(variance_path), intent(in) :: path
        real(dp) :: left
        integer :: i
        years=0
        if (.not. allocated(path%ends) .or. .not. allocated(path%weights)) return
        if (size(path%ends)/=size(path%weights)) return
        left=0
        do i=1,size(path%ends)
            years=years+path%weights(i)*(path%ends(i)-left)
            left=path%ends(i)
        end do
    end function

    ! Civil-day variance weights, with knots at midnight and the same clock
    ! hour for valuation and expiry. Only the variance clock is modified.
    pure subroutine make_day_variance_clock(valuation,expiry,closed,closed_weight,path,status,keep_total,clock_hour)
        integer, intent(in) :: valuation,expiry,closed(:)
        real(dp), intent(in) :: closed_weight
        type(variance_path), intent(out) :: path
        integer, intent(out) :: status
        logical, intent(in), optional :: keep_total
        real(dp), intent(in), optional :: clock_hour
        integer :: day,n
        real(dp) :: ends(max_knots),weights(max_knots),w,stop,t,h,total
        status=qf_invalid
        if (.not. valid_day(valuation) .or. .not. valid_day(expiry) .or. expiry<valuation) return
        if (.not. all(valid_day(closed))) return
        if (.not. ieee_is_finite(closed_weight)) return
        if (closed_weight<1.e-6_dp .or. closed_weight>1) return
        h=16
        if (present(clock_hour)) h=clock_hour
        if (.not. ieee_is_finite(h)) return
        if (h<0 .or. h>=24) return
        t=actual_365_fixed(valuation,expiry)
        n=0
        if (t>0) then
            do day=valuation,expiry
                stop=min(t,(real(day-valuation+1,dp)-h/24)/365)
                w=1
                if (mod(day-1,7)>=5 .or. any(closed==day)) w=closed_weight
                if (n>0) then
                    if (w==weights(n)) then
                        ends(n)=stop
                        if (stop==t) exit
                        cycle
                    end if
                end if
                if (n==max_knots) return
                n=n+1
                ends(n)=stop
                weights(n)=w
                if (stop==t) exit
            end do
        end if
        path%ends=ends(:n)
        path%weights=weights(:n)
        if (present(keep_total) .and. n>0) then
            if (keep_total) then
                total=variance_years(path)
                path%weights=path%weights*(t/total)
            end if
        end if
        if (valid_variance_path(path,t)) status=qf_ok
    end subroutine
end module qf_variance_clock

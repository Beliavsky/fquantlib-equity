module qf_exercise
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_dates, only: valid_day,actual_365_fixed
    implicit none
    private
    integer, parameter, public :: max_exercise_dates=4096
    type, public :: exercise_schedule
        private
        real(dp), allocatable :: times(:)
    end type
    public :: make_exercise_schedule,make_business_day_exercise,exercise_event_grid
contains
    pure subroutine make_exercise_schedule(times,schedule,status)
        real(dp), intent(in) :: times(:)
        type(exercise_schedule), intent(out) :: schedule
        integer, intent(out) :: status
        integer :: n
        n=size(times)
        status=qf_invalid
        if (n>max_exercise_dates) return
        if (.not. all(ieee_is_finite(times))) return
        if (any(times<0) .or. any(times>1.e6_dp)) return
        if (any(times(2:)<=times(:n-1))) return
        schedule%times=times
        status=qf_ok
    end subroutine

    ! Fixed time of day: valuation, decisions and expiry share the same
    ! clock time. The caller supplies any holiday or other closed dates.
    pure subroutine make_business_day_exercise(valuation,expiry,closed,schedule,status,include_valuation)
        integer, intent(in) :: valuation,expiry,closed(:)
        type(exercise_schedule), intent(out) :: schedule
        integer, intent(out) :: status
        logical, intent(in), optional :: include_valuation
        real(dp) :: times(max_exercise_dates)
        integer :: day,first,n
        status=qf_invalid
        if (.not. valid_day(valuation) .or. .not. valid_day(expiry) .or. expiry<valuation) return
        if (.not. all(valid_day(closed))) return
        first=valuation+1
        if (present(include_valuation)) then
            if (include_valuation) first=valuation
        end if
        n=0
        do day=first,expiry-1
            ! Gregorian ordinal 1 is Monday.
            if (mod(day-1,7)>=5 .or. any(closed==day)) cycle
            if (n==max_exercise_dates) return
            n=n+1
            times(n)=actual_365_fixed(valuation,day)
        end do
        call make_exercise_schedule(times(:n),schedule,status)
    end subroutine

    pure subroutine exercise_event_grid(schedule,t,tau,status,forward_times)
        type(exercise_schedule), intent(in) :: schedule
        real(dp), intent(in) :: t
        real(dp), allocatable, intent(out) :: tau(:)
        real(dp), allocatable, intent(out), optional :: forward_times(:)
        integer, intent(out) :: status
        real(dp) :: gap
        integer :: n
        status=qf_invalid
        if (.not. allocated(schedule%times)) return
        if (any(schedule%times>=t)) return
        tau=t-schedule%times
        n=size(tau)
        gap=16*epsilon(t)*t
        if (n>0) then
            if (tau(n)<=gap .or. any(tau(:n-1)-tau(2:)<=gap)) return
        end if
        if (present(forward_times)) forward_times=schedule%times
        status=qf_ok
    end subroutine
end module qf_exercise

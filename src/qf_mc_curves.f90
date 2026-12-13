! Deterministic carry and payoff discounting on the Monte Carlo event grid.
module qf_mc_curves
    use qf_equity, only: dp
    use qf_discount, only: forward_path
    use qf_fd_schedule, only: valid_forward_path
    implicit none
    private
    public :: prepare_mc_curve,integrate_mc_curve
contains
    pure subroutine prepare_mc_curve(path,t,flat,active,base,ok)
        type(forward_path), intent(in), optional :: path
        real(dp), intent(in) :: t,flat
        type(forward_path), allocatable, intent(out) :: active
        real(dp), intent(out) :: base
        logical, intent(out) :: ok
        base=flat
        ok=.false.
        if (present(path)) then
            if (.not. valid_forward_path(path,t)) return
            if (size(path%rates)>0) then
                if (maxval(abs(path%rates))>.5_dp) return
                base=path%rates(1)
                if (any(path%rates/=base)) active=path
            end if
        end if
        ok=abs(base)<=1.e6_dp
        if (.not. ok) return
        if (.not. allocated(active)) ok=abs(base*t)<=30
    end subroutine prepare_mc_curve

    ! All query times are sorted and fall within the validated path.
    pure subroutine integrate_mc_curve(times,flat,path,area)
        real(dp), intent(in) :: times(:),flat
        type(forward_path), allocatable, intent(in) :: path
        real(dp), intent(out) :: area(size(times))
        real(dp) :: left,total
        integer :: i,j
        if (.not. allocated(path)) then
            area=times*flat
            return
        end if
        left=0
        total=0
        j=1
        do i=1,size(times)
            do while (times(i)>path%ends(j))
                total=total+path%rates(j)*(path%ends(j)-left)
                left=path%ends(j)
                j=j+1
            end do
            area(i)=total+path%rates(j)*(times(i)-left)
        end do
    end subroutine integrate_mc_curve
end module qf_mc_curves

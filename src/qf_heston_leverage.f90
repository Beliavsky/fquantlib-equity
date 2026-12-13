! Caller-supplied Heston stochastic local volatility leverage.
module qf_heston_leverage
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp
    implicit none
    private
    type, public :: heston_leverage_surface
        private
        real(dp), allocatable :: times(:), spots(:), values(:,:)
    end type
    public :: make_heston_leverage, valid_heston_leverage, heston_leverage_value, max_heston_leverage, unit_heston_leverage
contains
    ! values(i,j) = L(times(i), spots(j)).
    pure function make_heston_leverage(times,spots,values) result(out)
        real(dp), intent(in) :: times(:),spots(:),values(:,:)
        type(heston_leverage_surface) :: out
        integer :: nt,ns
        nt=size(times)
        ns=size(spots)
        if (nt<1.or.ns<1.or.nt>1000.or.ns>3000) return
        if (size(values,1)/=nt.or.size(values,2)/=ns) return
        if (.not.all(ieee_is_finite(times)).or..not.all(ieee_is_finite(spots)).or..not.all(ieee_is_finite(values))) return
        if (any(times<0).or.any(times>10).or.any(spots<1.e-60_dp).or.any(spots>1.e60_dp)) return
        if (any(values<.01_dp).or.any(values>3._dp)) return
        if (any(times(2:)<=times(:nt-1)).or.any(spots(2:)<=spots(:ns-1))) return
        out%times=times
        out%spots=spots
        out%values=values
    end function

    pure elemental function valid_heston_leverage(surface) result(valid)
        type(heston_leverage_surface), intent(in) :: surface
        logical :: valid
        valid=allocated(surface%values)
    end function

    pure elemental function unit_heston_leverage(surface) result(unit)
        type(heston_leverage_surface), intent(in) :: surface
        logical :: unit
        unit=.false.
        if (allocated(surface%values)) unit=all(surface%values==1._dp)
    end function

    pure elemental function max_heston_leverage(surface) result(value)
        type(heston_leverage_surface), intent(in) :: surface
        real(dp) :: value
        value=ieee_value(0._dp,ieee_quiet_nan)
        if (allocated(surface%values)) value=maxval(surface%values)
    end function

    pure elemental function heston_leverage_value(surface,time,spot) result(value)
        type(heston_leverage_surface), intent(in) :: surface
        real(dp), intent(in) :: time,spot
        real(dp) :: value,t,s
        integer :: i,i2,j,j2
        value=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.valid_heston_leverage(surface)) return
        if (.not.ieee_is_finite(time).or..not.ieee_is_finite(spot)) return
        call bracket(surface%times,time,i,i2,t)
        call bracket(surface%spots,spot,j,j2,s)
        value=(1-s)*((1-t)*surface%values(i,j)+t*surface%values(i2,j)) &
                  +s*((1-t)*surface%values(i,j2)+t*surface%values(i2,j2))
    end function

    pure subroutine bracket(grid,x,i,j,w)
        real(dp), intent(in) :: grid(:),x
        integer, intent(out) :: i,j
        real(dp), intent(out) :: w
        integer :: k
        i=1
        j=size(grid)
        w=0
        if (x<=grid(1)) then
            j=1
        else if (x>=grid(j)) then
            i=j
        else
            do while (j-i>1)
                k=(i+j)/2
                if(x<grid(k))then
                    j=k
                else
                    i=k
                end if
            end do
            w=(x-grid(i))/(grid(j)-grid(i))
        end if
    end subroutine
end module qf_heston_leverage

! Bates jump factor adapted from QuantLib v1.41 batesprocess.cpp.
! Copyright (C) 2008 Klaus Spanderen. See licenses/quantlib-bates-mc.txt.
module qf_bates_mc_jumps
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp
    use qf_heston, only: bates_jumps
    use qf_mc_random, only: counter_uniform,counter_normal
    implicit none
    private
    public :: bates_log_jump,prepare_jumps,prepare_jump_mass,draw_log_jump
    type, public :: jump_law
        real(dp) :: rate_time,initial_mass,compensation,log_mean,log_stddev
        logical :: active
    end type jump_law
contains
    pure elemental subroutine prepare_jumps(t,jumps,law,ok)
        real(dp), intent(in) :: t
        type(bates_jumps), intent(in) :: jumps
        type(jump_law), intent(out) :: law
        logical, intent(out) :: ok

        ok=.false.
        law=jump_law(0._dp,1._dp,0._dp,0._dp,0._dp,.false.)
        if (.not. all(ieee_is_finite([t,jumps%intensity,jumps%log_mean,jumps%log_stddev]))) return
        if (t<0 .or. t>100 .or. jumps%intensity<0 .or. jumps%intensity>100) return
        call prepare_jump_mass(jumps%intensity*t,jumps,law,ok)
    end subroutine prepare_jumps

    pure elemental subroutine prepare_jump_mass(a,jumps,law,ok)
        real(dp), intent(in) :: a
        type(bates_jumps), intent(in) :: jumps
        type(jump_law), intent(out) :: law
        logical, intent(out) :: ok
        real(dp) :: eta,e1
        integer :: i
        ok=.false.
        law=jump_law(0._dp,1._dp,0._dp,0._dp,0._dp,.false.)
        if (.not. all(ieee_is_finite([a,jumps%log_mean,jumps%log_stddev]))) return
        if (a<0 .or. a>80) return
        if (abs(jumps%log_mean)>2 .or. jumps%log_stddev<0 .or. jumps%log_stddev>2) return
        eta=jumps%log_mean+.5_dp*jumps%log_stddev**2
        if (a*exp(eta)>300) return
        ok=.true.
        if (a==0 .or. (jumps%log_mean==0 .and. jumps%log_stddev==0)) return
        if (abs(eta)<=.125_dp) then
            e1=1
            do i=16,2,-1
                e1=1+eta*e1/i
            end do
            e1=eta*e1
        else
            e1=exp(eta)-1
        end if
        law=jump_law(a,exp(-a),a*e1,jumps%log_mean,jumps%log_stddev,.true.)
    end subroutine prepare_jump_mass

    ! Invert the Poisson CDF by recurrence. The private call site supplies
    ! a midpoint of a 32-bit bin, safely away from both endpoints.
    pure elemental integer function poisson_count(law,u) result(n)
        type(jump_law), intent(in) :: law
        real(dp), intent(in) :: u
        real(dp) :: mass,cdf
        mass=law%initial_mass
        cdf=mass
        n=0
        do while (u>cdf .and. n<512)
            n=n+1
            mass=mass*(law%rate_time/n)
            cdf=cdf+mass
        end do
        if (u>cdf) n=-1
    end function poisson_count

    pure elemental function conditional_log_jump(law,count,z) result(x)
        type(jump_law), intent(in) :: law
        integer, intent(in) :: count
        real(dp), intent(in) :: z
        real(dp) :: x
        x=count*law%log_mean+sqrt(real(count,dp))*law%log_stddev*z-law%compensation
    end function conditional_log_jump

    pure elemental subroutine draw_log_jump(law,index,domain,key,x,ok)
        type(jump_law), intent(in) :: law
        integer(int64), intent(in) :: index,domain,key
        real(dp), intent(out) :: x
        logical, intent(out) :: ok
        integer :: count
        real(dp) :: z
        x=0
        ok=.true.
        if (.not. law%active) return
        count=poisson_count(law,counter_uniform(index,domain,key))
        ok=count>=0
        if (.not. ok) return
        z=0
        if (count>0 .and. law%log_stddev>0) z=counter_normal(index,domain+1,key)
        x=conditional_log_jump(law,count,z)
    end subroutine draw_log_jump

    ! Log spot multiplier conditional on an externally supplied count and
    ! aggregate normal. Even count zero includes the risk-neutral drift.
    pure elemental function bates_log_jump(t,jumps,count,z) result(x)
        real(dp), intent(in) :: t,z
        type(bates_jumps), intent(in) :: jumps
        integer, intent(in) :: count
        real(dp) :: x
        type(jump_law) :: law
        logical :: ok
        x=ieee_value(0._dp,ieee_quiet_nan)
        call prepare_jumps(t,jumps,law,ok)
        if (.not. ok .or. count<0 .or. .not. ieee_is_finite(z)) return
        if (abs(z)>12) return
        if (count>0 .and. law%rate_time==0 .and. (t==0 .or. jumps%intensity==0)) return
        x=conditional_log_jump(law,count,z)
    end function bates_log_jump
end module qf_bates_mc_jumps

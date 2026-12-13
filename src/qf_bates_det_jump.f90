! QuantLib v1.41 BatesDetJumpEngine/BatesDoubleExpDetJumpEngine.
! Reorganized as an effective Poisson intensity; no ratios involving lambda(0).
! See licenses/quantlib-bates.txt for upstream notices.
module qf_bates_det_jump
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp
    use qf_heston, only: heston_parameters,heston_result,bates_jumps,bates_double_exp_jumps, &
        bates_price,bates_price_strip,bates_double_exp_price,bates_double_exp_price_strip
    implicit none
    private
    type, public :: bates_jump_intensity
        real(dp) :: initial,mean_reversion,long_run
    end type
    public :: bates_mean_intensity,bates_cumulative_intensity,bates_interval_intensity
    public :: bates_det_jump_price,bates_det_jump_price_strip
    public :: bates_double_exp_det_jump_price,bates_double_exp_det_jump_price_strip
contains
    pure elemental function bates_mean_intensity(t,profile) result(rate)
        real(dp), intent(in) :: t
        type(bates_jump_intensity), intent(in) :: profile
        real(dp) :: rate,x,initial_weight,long_run_weight
        rate=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([t,profile%initial,profile%mean_reversion,profile%long_run]))) return
        if (t<0.or.t>100) return
        if (min(profile%initial,profile%mean_reversion,profile%long_run)<0) return
        if (max(profile%initial,profile%long_run)>100.or.profile%mean_reversion>1.e6_dp) return
        rate=profile%initial
        if (t==0.or.profile%mean_reversion==0.or.profile%initial==profile%long_run) return
        x=profile%mean_reversion*t
        if (x<=.01_dp) then
            ! Evaluate the small long-run weight directly even if 1-x/2 rounds to one.
            long_run_weight=x*(.5_dp+x*(-1._dp/6+x*(1._dp/24+x*(-1._dp/120+ &
                                             x*(1._dp/720+x*(-1._dp/5040+x/40320))))))
            initial_weight=1-long_run_weight
        else
            ! Keep the initial weight when the long-run weight rounds to one.
            initial_weight=(1-exp(-x))/x
            long_run_weight=1-initial_weight
        end if
        rate=initial_weight*profile%initial+long_run_weight*profile%long_run
    end function

    pure elemental function bates_cumulative_intensity(t,profile) result(mass)
        real(dp), intent(in) :: t
        type(bates_jump_intensity), intent(in) :: profile
        real(dp) :: mass,rate
        rate=bates_mean_intensity(t,profile)
        mass=rate
        if (ieee_is_finite(rate)) mass=t*rate
    end function

    ! Integrated expected count over [first,last], not a difference of large masses.
    pure elemental function bates_interval_intensity(first,last,profile) result(mass)
        real(dp), intent(in) :: first,last
        type(bates_jump_intensity), intent(in) :: profile
        type(bates_jump_intensity) :: shifted
        real(dp) :: mass,x,decayed,complement
        integer :: i
        mass=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([first,last]))) return
        if (first<0.or.last<first.or.last>100) return
        if (.not.ieee_is_finite(bates_mean_intensity(0._dp,profile))) return
        shifted=profile
        if (first>0.and.profile%mean_reversion>0.and.profile%initial/=profile%long_run) then
            x=profile%mean_reversion*first
            decayed=exp(-x)
            if (x<=.125_dp) then
                complement=1
                do i=16,2,-1
                    complement=1-x*complement/i
                end do
                complement=x*complement
            else
                complement=1-decayed
            end if
            shifted%initial=min(max(profile%initial,profile%long_run), &
                               decayed*profile%initial+complement*profile%long_run)
        end if
        mass=bates_cumulative_intensity(last-first,shifted)
    end function

    pure elemental function bates_det_jump_price(side,s,k,t,r,q,h,intensity,log_mean,log_sd,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,log_mean,log_sd
        type(heston_parameters), intent(in) :: h
        type(bates_jump_intensity), intent(in) :: intensity
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        out=bates_price(side,s,k,t,r,q,h,bates_jumps(bates_mean_intensity(t,intensity),log_mean,log_sd),tolerance)
    end function

    pure subroutine bates_det_jump_price_strip(side,s,k,t,r,q,h,intensity,log_mean,log_sd,out, &
                                               evaluations,fallbacks,tolerance,fast_quadrature)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q,log_mean,log_sd
        type(heston_parameters), intent(in) :: h
        type(bates_jump_intensity), intent(in) :: intensity
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        call bates_price_strip(side,s,k,t,r,q,h,bates_jumps(bates_mean_intensity(t,intensity),log_mean,log_sd), &
                               out,evaluations,fallbacks,tolerance,fast_quadrature)
    end subroutine

    pure elemental function bates_double_exp_det_jump_price(side,s,k,t,r,q,h,intensity,up,down,p,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,up,down,p
        type(heston_parameters), intent(in) :: h
        type(bates_jump_intensity), intent(in) :: intensity
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        out=bates_double_exp_price(side,s,k,t,r,q,h, &
                                   bates_double_exp_jumps(bates_mean_intensity(t,intensity),up,down,p),tolerance)
    end function

    pure subroutine bates_double_exp_det_jump_price_strip(side,s,k,t,r,q,h,intensity,up,down,p,out, &
                                                          evaluations,fallbacks,tolerance,fast_quadrature)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q,up,down,p
        type(heston_parameters), intent(in) :: h
        type(bates_jump_intensity), intent(in) :: intensity
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        call bates_double_exp_price_strip(side,s,k,t,r,q,h, &
            bates_double_exp_jumps(bates_mean_intensity(t,intensity),up,down,p), &
            out,evaluations,fallbacks,tolerance,fast_quadrature)
    end subroutine
end module

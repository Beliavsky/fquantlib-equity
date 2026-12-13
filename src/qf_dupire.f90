! Standalone local-volatility queries. Strike wings are explicitly opt-in.
module qf_dupire
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_ssvi, only: essvi_fit_result,essvi_variance_derivatives,ssvi_status_name
    implicit none
    private

    integer, parameter, public :: dupire_outside_domain=65,dupire_time_knot=66, &
        dupire_weak_density=67,dupire_negative_calendar=68,dupire_bad_stencil=69
    real(dp), parameter, public :: dupire_density_floor=1.e-8_dp
    type, public :: dupire_result
        real(dp) :: volatility,local_variance,total_variance,calendar_derivative,density_factor
        integer :: status,time_side
    end type dupire_result
    abstract interface
        pure function strike_variance_fn(time,strike) result(value)
            import dp
            real(dp), intent(in) :: time,strike
            real(dp) :: value
        end function strike_variance_fn
        pure function forward_fn(time) result(value)
            import dp
            real(dp), intent(in) :: time
            real(dp) :: value
        end function forward_fn
    end interface
    public :: dupire_from_derivatives,dupire_from_strike_variance,essvi_local_vol,dupire_status_name
    public :: strike_variance_fn,forward_fn,essvi_wing_local_vol
contains
    pure elemental function unavailable(status) result(out)
        integer, intent(in) :: status
        type(dupire_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=dupire_result(nan,nan,nan,nan,nan,status,0)
    end function unavailable

    pure elemental function dupire_from_derivatives(k,w,wt,wk,wkk) result(out)
        real(dp), intent(in) :: k,w,wt,wk,wkk
        type(dupire_result) :: out
        real(dp) :: g
        out=unavailable(qf_invalid)
        if (.not. all(ieee_is_finite([k,w,wt,wk,wkk]))) return
        if (abs(k)>5 .or. w<1.e-12_dp .or. w>1024 .or. max(abs(wt),abs(wk),abs(wkk))>1.e20_dp) return
        g=(1-k*wk/(2*w))**2-.25_dp*(.25_dp+1/w)*wk**2+.5_dp*wkk
        out%total_variance=w
        out%calendar_derivative=wt
        out%density_factor=g
        if (g<=dupire_density_floor) then
            out%status=dupire_weak_density
            return
        end if
        if (wt<0) then
            out%status=dupire_negative_calendar
            return
        end if
        out%local_variance=wt/g
        out%volatility=sqrt(out%local_variance)
        out%status=qf_ok
    end function dupire_from_derivatives

    pure function dupire_from_strike_variance(total_variance,forward,t,strike,t_min,t_max,k_min,k_max) result(out)
        ! Central differences with time shifts at fixed k=log(strike/F(t)).
        procedure(strike_variance_fn) :: total_variance
        procedure(forward_fn) :: forward
        real(dp), intent(in) :: t,strike,t_min,t_max,k_min,k_max
        type(dupire_result) :: out
        real(dp) :: f,fm,fp,k,ht,hk,w,wt,wk,wkk,y(5),scaled_strike

        out=unavailable(qf_invalid)
        if (.not. all(ieee_is_finite([t,strike,t_min,t_max,k_min,k_max]))) return
        if (t_min<0 .or. t_max>1.e6_dp .or. t_max<=t_min .or. k_min< -5 .or. k_max>5 .or. k_max<=k_min) return
        if (strike<1.e-100_dp .or. strike>1.e100_dp) return
        out%status=dupire_outside_domain
        if (t<t_min .or. t>t_max) return
        f=forward(t)
        out%status=dupire_bad_stencil
        if (.not. valid_forward(f)) return
        k=log(strike/f)
        if (k<k_min .or. k>k_max) then
            out%status=dupire_outside_domain
            return
        end if
        ht=min(1.e-4_dp*max(1._dp,t),.5_dp*(t-t_min),.5_dp*(t_max-t))
        hk=min(2.e-4_dp,.5_dp*(k-k_min),.5_dp*(k_max-k))
        if (ht<max(1.e-7_dp,128*spacing(t)) .or. hk<1.e-7_dp) return
        fm=forward(t-ht)
        fp=forward(t+ht)
        if (.not. valid_forward(fm) .or. .not. valid_forward(fp)) return
        scaled_strike=strike/f
        y(1)=total_variance(t,strike)
        y(2)=total_variance(t-ht,scaled_strike*fm)
        y(3)=total_variance(t+ht,scaled_strike*fp)
        y(4)=total_variance(t,strike*exp(-hk))
        y(5)=total_variance(t,strike*exp(hk))
        if (.not. all(ieee_is_finite(y))) return
        if (any(y<1.e-12_dp) .or. any(y>1024)) return
        w=y(1)
        wt=(y(3)-y(2))/(2*ht)
        wk=(y(5)-y(4))/(2*hk)
        wkk=((y(5)-w)-(w-y(4)))/hk**2
        out=dupire_from_derivatives(k,w,wt,wk,wkk)
    end function dupire_from_strike_variance

    pure elemental logical function valid_forward(f) result(ok)
        real(dp), intent(in) :: f
        ok=.false.
        if (.not. ieee_is_finite(f)) return
        ok=f>=1.e-100_dp .and. f<=1.e100_dp
    end function valid_forward

    pure function essvi_local_vol(fit,times,k_lows,k_highs,t,k,knot_side,short_end_clock) result(out)
        type(essvi_fit_result), intent(in) :: fit
        real(dp), intent(in) :: times(:),k_lows(:),k_highs(:),t,k
        integer, optional, intent(in) :: knot_side
        real(dp), optional, intent(in) :: short_end_clock
        type(dupire_result) :: out
        integer :: n,j,left,at_node,side,actual_side,stat
        real(dp) :: dt,w,wt,wk,wkk,alpha

        out=unavailable(fit%status)
        if (fit%status/=qf_ok) return
        out%status=qf_invalid
        n=size(times)
        if (n<2 .or. size(k_lows)/=n .or. size(k_highs)/=n) return
        if (.not. allocated(fit%theta) .or. .not. allocated(fit%rho)) return
        if (size(fit%theta)/=n .or. size(fit%rho)/=n) return
        if (.not. all(ieee_is_finite(times)) .or. .not. all(ieee_is_finite(k_lows)) .or. &
            .not. all(ieee_is_finite(k_highs)) .or. .not. all(ieee_is_finite([t,k]))) return
        if (any(times<=0) .or. any(times>1.e6_dp) .or. any(times(2:)-times(:n-1)<1.e-10_dp)) return
        if (any(k_lows< -5) .or. any(k_highs>5) .or. any(k_lows>=k_highs)) return
        side=0
        if (present(knot_side)) side=knot_side
        if (side< -1 .or. side>1) return
        out%status=dupire_outside_domain
        if (t<0 .or. t>times(n)) return
        if (present(short_end_clock)) then
            out%status=qf_invalid
            if (.not. ieee_is_finite(short_end_clock)) return
            if (abs(short_end_clock)>=1 .or. times(1)<1.e-10_dp) return
            out%status=dupire_outside_domain
            if (t<times(1) .or. (t==times(1) .and. side==-1)) then
                if (k<k_lows(1) .or. k>k_highs(1)) return
                dt=times(2)-times(1)
                call essvi_variance_derivatives(fit,1,0._dp,k,dt,w,wt,wk,wkk,stat)
                if (stat/=qf_ok) then
                    out%status=stat
                    return
                end if
                out=short_end_local_vol(t,times(1),k,w,wk,wkk,short_end_clock)
                if (t==times(1)) out%time_side=-1
                if (t==0) out%time_side=1
                return
            end if
        end if
        if (t<times(1)) return

        left=0
        at_node=0
        actual_side=0
        do j=1,n
            if (t==times(j)) then
                at_node=j
                exit
            else if (t<times(j)) then
                left=j-1
                exit
            end if
        end do
        if (at_node>0) then
            if (side==0) then
                if (at_node==1) then
                    side=1
                else if (at_node==n) then
                    side=-1
                else
                    out%status=dupire_time_knot
                    return
                end if
            end if
            actual_side=side
            left=at_node+min(0,side)
        end if
        if (left<1 .or. left>=n) return
        if (k<maxval(k_lows(left:left+1)) .or. k>minval(k_highs(left:left+1))) return
        dt=times(left+1)-times(left)
        alpha=(t-times(left))/dt
        call essvi_variance_derivatives(fit,left,alpha,k,dt,w,wt,wk,wkk,stat)
        if (stat/=qf_ok) then
            out%status=stat
            return
        end if
        out=dupire_from_derivatives(k,w,wt,wk,wkk)
        out%time_side=actual_side
    end function essvi_local_vol

    pure subroutine essvi_wing_local_vol(fit,times,k_lows,k_highs,t,k,wing_limit,out,in_wing,knot_side,short_end_clock)
        ! Extrapolate the SAME analytic smile, not a clamped implied or local vol.
        ! A successful pointwise check is not a global arbitrage certificate.
        type(essvi_fit_result), intent(in) :: fit
        real(dp), intent(in) :: times(:),k_lows(:),k_highs(:),t,k,wing_limit
        type(dupire_result), intent(out) :: out
        logical, intent(out) :: in_wing
        integer, optional, intent(in) :: knot_side
        real(dp), optional, intent(in) :: short_end_clock

        in_wing=.false.
        out=unavailable(qf_invalid)
        if (.not. ieee_is_finite(wing_limit)) return
        if (wing_limit<=0 .or. wing_limit>5) return
        out=essvi_local_vol(fit,times,k_lows,k_highs,t,k,knot_side,short_end_clock)
        if (out%status/=dupire_outside_domain) return
        if (abs(k)>wing_limit) return
        out=essvi_local_vol(fit,times,spread(-wing_limit,1,size(times)),spread(wing_limit,1,size(times)), &
            t,k,knot_side,short_end_clock)
        in_wing=out%status==qf_ok
    end subroutine essvi_wing_local_vol

    pure elemental function short_end_local_vol(t,t1,k,w1,w1k,w1kk,clock) result(out)
        ! Scale the first total-variance smile, not its implied or local volatility.
        ! Cohort et al., section 7.2, corresponds to clock=0.
        real(dp), intent(in) :: t,t1,k,w1,w1k,w1kk,clock
        type(dupire_result) :: out,anchor
        real(dp) :: u,lambda,g
        anchor=dupire_from_derivatives(k,w1,0._dp,w1k,w1kk)
        out=anchor
        if (anchor%status/=qf_ok) return
        u=t/t1
        lambda=u*(1+clock*(1-u))
        ! Factor the powers of lambda analytically, including t=0.
        g=(1-k*w1k/(2*w1))**2 + lambda*(.5_dp*w1kk-.25_dp*w1k**2/w1)-lambda**2*w1k**2/16
        out=unavailable(dupire_weak_density)
        out%total_variance=lambda*w1
        out%calendar_derivative=(w1/t1)*(1+clock*(1-2*u))
        out%density_factor=g
        if (g<=dupire_density_floor) return
        out%local_variance=out%calendar_derivative/g
        out%volatility=sqrt(out%local_variance)
        out%status=qf_ok
    end function short_end_local_vol

    pure function dupire_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(dupire_outside_domain)
            name='outside_local_vol_domain'
        case(dupire_time_knot)
            name='choose_time_derivative_side'
        case(dupire_weak_density)
            name='nonpositive_or_weak_density'
        case(dupire_negative_calendar)
            name='negative_calendar_derivative'
        case(dupire_bad_stencil)
            name='unsupported_local_vol_stencil'
        case default
            name=ssvi_status_name(status)
        end select
    end function dupire_status_name
end module qf_dupire

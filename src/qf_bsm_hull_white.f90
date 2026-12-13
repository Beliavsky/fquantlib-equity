! Integrated variance adjustment adapted from QuantLib 1.41,
! analyticbsmhullwhiteengine.cpp, Copyright (C) 2007 Klaus Spanderen.
! See licenses/quantlib-bsm-hull-white.txt.
module qf_bsm_hull_white
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired,qf_ill_conditioned,black_price
    use qf_discount, only: discount_curve,discount_point,discount_at,curve_valuation_day,curve_valuation_mismatch
    implicit none
    private
    type, public :: bsm_hw_parameters
        real(dp) :: equity_vol,mean_reversion,rate_vol,correlation
    end type
    type, public :: bsm_hw_result
        real(dp) :: price,total_variance,equity_variance,rate_variance,cross_variance,effective_vol,forward
        integer :: status
    end type
    public :: bsm_hw_price,bsm_hw_discount_price,bsm_hw_dated_price,kernel_moments
contains
    pure elemental function bsm_hw_price(side,spot,strike,t,r,q,model) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t,r,q
        type(bsm_hw_parameters), intent(in) :: model
        type(bsm_hw_result) :: out
        out=invalid_result(qf_invalid)
        if (.not. all(ieee_is_finite([t,r,q]))) return
        if (t<0 .or. t>50 .or. max(abs(r),abs(q))>2) return
        out=bsm_hw_discount_price(side,spot,strike,t,exp(-r*t),exp(-q*t),model)
    end function bsm_hw_price

    pure elemental function bsm_hw_discount_price(side,spot,strike,t,rate_discount,dividend_discount,model) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t,rate_discount,dividend_discount
        type(bsm_hw_parameters), intent(in) :: model
        type(bsm_hw_result) :: out
        real(dp) :: x,m1,m2,e,h,rho,v,w
        out=invalid_result(qf_invalid)
        if (side/=qf_call .and. side/=qf_put) return
        if (.not. all(ieee_is_finite([spot,strike,t,rate_discount,dividend_discount,model%equity_vol, &
            model%mean_reversion,model%rate_vol,model%correlation]))) return
        if (min(spot,strike)<1.e-60_dp .or. max(spot,strike)>1.e60_dp .or. t<0 .or. t>50) return
        if (min(rate_discount,dividend_discount)<1.e-60_dp .or. max(rate_discount,dividend_discount)>1.e60_dp) return
        if (min(model%equity_vol,model%mean_reversion,model%rate_vol)<0 .or. model%equity_vol>4 .or. &
            model%mean_reversion>25 .or. model%rate_vol>1 .or. abs(model%correlation)>1) return
        if (t==0) then
            if (rate_discount/=1 .or. dividend_discount/=1) return
            out=bsm_hw_result(max(0._dp,side*(spot-strike)),0._dp,0._dp,0._dp,0._dp,0._dp,spot,qf_expired)
            return
        end if
        out%forward=spot*dividend_discount/rate_discount
        if (out%forward<1.e-100_dp .or. out%forward>1.e100_dp) then
            out%status=qf_ill_conditioned
            return
        end if
        x=model%mean_reversion*t
        call kernel_moments(x,m1,m2)
        e=model%equity_vol
        h=model%rate_vol*t
        rho=model%correlation
        out%equity_variance=t*e**2
        out%rate_variance=t*h**2*m2
        out%cross_variance=2*t*rho*e*h*m1
        ! Use the variance of the centered rate kernel to avoid cancellation
        ! when equity and rates are strongly negatively correlated.
        v=(e+rho*h*m1)**2+h*h*(max(0._dp,m2-m1*m1)+(1-rho*rho)*m1*m1)
        out%total_variance=t*v
        out%effective_vol=sqrt(v)
        w=sqrt(out%total_variance)
        if (w>32) then
            out%status=qf_ill_conditioned
            return
        end if
        out%price=black_price(side,out%forward,strike,rate_discount,w)
        out%status=qf_ok
    end function bsm_hw_discount_price

    pure elemental function bsm_hw_dated_price(side,spot,strike,expiry,rate_curve,dividend_curve,model) result(out)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: spot,strike
        type(discount_curve), intent(in) :: rate_curve,dividend_curve
        type(bsm_hw_parameters), intent(in) :: model
        type(bsm_hw_result) :: out
        type(discount_point) :: rf,dq
        if (curve_valuation_day(rate_curve)/=curve_valuation_day(dividend_curve)) then
            out=invalid_result(curve_valuation_mismatch)
            return
        end if
        rf=discount_at(rate_curve,expiry)
        dq=discount_at(dividend_curve,expiry)
        if (rf%status/=qf_ok) then
            out=invalid_result(rf%status)
        else if (dq%status/=qf_ok) then
            out=invalid_result(dq%status)
        else
            out=bsm_hw_discount_price(side,spot,strike,rf%years,rf%discount,dq%discount,model)
        end if
    end function bsm_hw_dated_price

    pure elemental function invalid_result(status) result(out)
        integer, intent(in) :: status
        type(bsm_hw_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=bsm_hw_result(nan,nan,nan,nan,nan,nan,nan,status)
    end function invalid_result

    pure elemental subroutine kernel_moments(x,first,second)
        ! Moments over u in [0,1] of (1-exp(-x*u))/x.
        real(dp), intent(in) :: x
        real(dp), intent(out) :: first,second
        real(dp) :: c,g,power
        integer :: i
        if (x<.5_dp) then
            c=1._dp/6
            power=4
            first=0
            second=0
            do i=0,14
                first=first+c*(i+3)
                second=second+c*(power-2)
                c=-x*c/(i+4)
                power=2*power
            end do
        else
            g=exp(-x)
            first=(x-1+g)/(x*x)
            second=(x-1.5_dp+2*g-.5_dp*g*g)/(x*x*x)
        end if
    end subroutine kernel_moments
end module qf_bsm_hull_white

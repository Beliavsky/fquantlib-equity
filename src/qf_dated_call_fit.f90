module qf_dated_call_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_discount, only: discount_curve,discount_point,discount_at
    use qf_parity, only: parity_pair,parity_result,fit_dated_parity,parity_status_name
    use qf_call_fit, only: call_fit_result,fit_call_prices,call_fit_infeasible
    use qf_forward_range, only: forward_range_result,fit_forward_range,forward_range_status_name
    implicit none
    private
    type, public :: dated_call_fit
        type(parity_result) :: parity
        real(dp), allocatable :: lower(:),upper(:),mid(:),call_price(:),put_price(:)
        real(dp), allocatable :: normalized_strike(:),parity_spread(:)
        real(dp) :: relaxation,prepaid,parity_midpoint,midpoint_relaxation
        integer :: selection_status
        logical :: forward_adjusted = .false.
        integer :: status,iterations
    end type dated_call_fit
    public :: fit_dated_calls,prepare_dated_calls,call_fit_status_name,forward_selection_name
contains
    pure function fit_dated_calls(spot,expiry,rates,pairs,allow_forward_adjustment) result(out)
        real(dp), intent(in) :: spot
        integer, intent(in) :: expiry
        type(discount_curve), intent(in) :: rates
        type(parity_pair), intent(in) :: pairs(:)
        logical, intent(in), optional :: allow_forward_adjustment
        type(dated_call_fit) :: out,trial
        type(forward_range_result) :: bounds
        type(discount_point) :: rate
        type(parity_result) :: parity
        real(dp) :: candidate,nearest_forward,toward,inside,pv,factor,steps(3)
        integer :: attempt

        out = prepare_dated_calls(spot,expiry,rates,pairs)
        call fit_prepared(out)
        out%midpoint_relaxation = out%relaxation
        out%selection_status = out%status
        if (.not. present(allow_forward_adjustment)) return
        if (.not. allow_forward_adjustment .or. out%status /= call_fit_infeasible) return

        rate = discount_at(rates,expiry)
        bounds = fit_forward_range(rate%discount,pairs)
        out%selection_status = bounds%status
        if (bounds%status /= qf_ok) return
        nearest_forward = min(bounds%upper,max(bounds%lower,out%parity_midpoint))
        out%selection_status = qf_no_convergence
        if (nearest_forward <= 0) return
        inside = bounds%lower+(bounds%upper-bounds%lower)/2
        toward = sign(1._dp,inside-nearest_forward)
        steps = [64*epsilon(1._dp),1.e-12_dp,1.e-10_dp]
        candidate = nearest_forward
        do attempt = 0,size(steps)
            if (attempt > 0) then
                ! LP bounds and the price fit have different numerical
                ! tolerances. Retry just inside the interval on roundoff.
                if (inside == nearest_forward) exit
                candidate = nearest_forward+toward*min(abs(inside-nearest_forward),nearest_forward*steps(attempt))
            end if
            if (candidate < 1.e-100_dp .or. candidate > 1.e100_dp) cycle
            pv = rate%discount*candidate
            factor = pv/spot
            if (factor < 1.e-100_dp .or. factor > 1.e100_dp) cycle
            parity = out%parity
            parity%forward = candidate
            parity%dividend_factor = factor
            parity%zero_yield = -log(factor)/rate%years
            trial = prepare_with_parity(spot,rate,pairs,parity)
            call fit_prepared(trial)
            if (trial%status /= qf_ok) cycle
            trial%parity_midpoint = out%parity_midpoint
            trial%midpoint_relaxation = out%midpoint_relaxation
            trial%forward_adjusted = candidate /= out%parity_midpoint
            out = trial
            return
        end do
    end function fit_dated_calls

    pure subroutine fit_prepared(out)
        type(dated_call_fit), intent(inout) :: out
        type(call_fit_result) :: fit
        real(dp) :: pv
        if (out%status /= qf_ok) return
        pv = out%prepaid
        fit = fit_call_prices(out%normalized_strike,out%lower/pv,out%upper/pv,out%mid/pv)
        out%status = fit%status
        out%iterations = fit%iterations
        if (fit%status == qf_invalid) return
        out%relaxation = pv*fit%relaxation
        if (fit%status /= qf_ok) return
        out%call_price = pv*fit%price
        out%put_price = max(0._dp,out%call_price-out%parity_spread)
    end subroutine fit_prepared

    pure function prepare_dated_calls(spot,expiry,rates,pairs) result(out)
        real(dp), intent(in) :: spot
        integer, intent(in) :: expiry
        type(discount_curve), intent(in) :: rates
        type(parity_pair), intent(in) :: pairs(:)
        type(dated_call_fit) :: out
        type(discount_point) :: rate
        type(parity_result) :: parity
        parity = fit_dated_parity(spot,expiry,rates,pairs)
        rate = discount_at(rates,expiry)
        out = prepare_with_parity(spot,rate,pairs,parity)
    end function prepare_dated_calls

    pure function prepare_with_parity(spot,rate,pairs,parity) result(out)
        real(dp), intent(in) :: spot
        type(discount_point), intent(in) :: rate
        type(parity_pair), intent(in) :: pairs(:)
        type(parity_result), intent(in) :: parity
        type(dated_call_fit) :: out
        real(dp), allocatable :: k(:),parity_spread(:)
        real(dp) :: pv
        out%parity = parity
        out%parity_midpoint = parity%forward
        out%status = parity%status
        out%selection_status = parity%status
        out%iterations = 0
        out%relaxation = ieee_value(0._dp,ieee_quiet_nan)
        out%midpoint_relaxation = out%relaxation
        out%prepaid = out%relaxation
        if (out%status /= qf_ok) return
        out%status = qf_invalid
        pv = spot*out%parity%dividend_factor
        ! Check the working scale before ratios to keep arbitrary bad data
        ! safely away from overflow. Inputs have already been range checked.
        if (pv < 1.e-100_dp .or. pv > 1.e100_dp) return
        if (out%parity%forward < 1.e-100_dp .or. out%parity%forward > 1.e100_dp) return
        k = pairs%strike/out%parity%forward
        parity_spread = pv-rate%discount*pairs%strike  ! C - P
        out%lower = max(pairs%call_bid,pairs%put_bid+parity_spread)
        out%upper = min(pairs%call_ask,pairs%put_ask+parity_spread)
        out%mid = merge(pairs%call_bid+(pairs%call_ask-pairs%call_bid)/2, &
            pairs%put_bid+(pairs%put_ask-pairs%put_bid)/2+parity_spread,k >= 1)
        out%normalized_strike = k
        out%parity_spread = parity_spread
        out%prepaid = pv
        out%status = qf_ok
    end function prepare_with_parity

    pure function forward_selection_name(fit) result(name)
        type(dated_call_fit), intent(in) :: fit
        character(:), allocatable :: name
        if (fit%parity%status /= qf_ok) then
            name = parity_status_name(fit%parity%status)
        else if (fit%selection_status == qf_ok) then
            if (fit%forward_adjusted) then
                name = 'adjusted'
            else
                name = 'midpoint'
            end if
        else if (fit%selection_status == call_fit_infeasible) then
            name = call_fit_status_name(fit%selection_status)
        else
            name = forward_range_status_name(fit%selection_status)
        end if
    end function forward_selection_name

    pure function call_fit_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        if (status == call_fit_infeasible) then
            name = 'strike_fit_infeasible'
        else
            name = parity_status_name(status)
        end if
    end function call_fit_status_name
end module qf_dated_call_fit

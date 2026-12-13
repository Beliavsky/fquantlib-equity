! Shared quote and bracket diagnostics for the flat-carry chain route.
module qf_chain_qdfp
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_at_lower,qf_outside_bounds,qf_ill_conditioned
    use qf_fd_iv, only: fd_iv_result,fd_iv_flat,fd_iv_below_zero
    use qf_fd_quotes, only: fd_bid_ask_result,bid_ask_ok,bid_ask_partial,bid_ask_unavailable, &
                            bid_ask_trial,bid_ask_reversed,bid_ask_invalid
    use qf_qdfp, only: qdfp_price,qdfp_result
    use qf_qdfp_iv, only: qdfp_implied_vol,qdfp_iv_result
    implicit none
    private
    public :: chain_qdfp_quotes
contains
    pure subroutine chain_qdfp_quotes(side,s,k,t,r,q,bid,ask,endpoints,fit,band,brackets,state)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,bid,ask
        logical, intent(in) :: endpoints
        type(fd_iv_result), intent(out) :: fit
        type(fd_bid_ask_result), intent(out) :: band
        type(qdfp_iv_result), intent(out) :: brackets(3)
        character(*), intent(out) :: state
        type(qdfp_result) :: zero
        real(dp) :: half,scale,ptol,nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        fit=fd_iv_result(nan,nan,nan,nan,nan,nan,qf_invalid,0)
        band=fd_bid_ask_result(fit,fit,nan,bid_ask_invalid,0)
        brackets=qdfp_iv_result(nan,nan,nan,nan,nan,nan,qf_invalid,0,0)
        state='unavailable'
        if (.not.all(ieee_is_finite([bid,ask]))) return
        if (bid<0.or.ask<bid) return
        zero=qdfp_price(side,s,k,t,r,q,0._dp)
        if (zero%status/=qf_ok) return
        scale=max(s,k)
        half=(ask-bid)/2
        ptol=1.e-5_dp*scale
        if (half>0) ptol=max(1.e-11_dp*scale,min(ptol,.2_dp*half))
        call endpoint(side,s,k,t,r,q,bid+half,half,zero%price,ptol,.true.,fit,brackets(1))
        if (.not.endpoints) return
        if (bid==ask) then
            band%bid=fit
            band%ask=fit
            brackets(2:3)=brackets(1)
        else
            call endpoint(side,s,k,t,r,q,bid,half,zero%price,ptol,.false.,band%bid,brackets(2))
            call endpoint(side,s,k,t,r,q,ask,half,zero%price,ptol,.false.,band%ask,brackets(3))
            band%evaluations=band%bid%evaluations+band%ask%evaluations
        end if
        band%status=bid_ask_unavailable
        if ((band%bid%status==qf_ok).neqv.(band%ask%status==qf_ok)) band%status=bid_ask_partial
        if (band%bid%status/=qf_ok.or.band%ask%status/=qf_ok) return
        if (bid==ask) then
            state='locked'
        else if (brackets(2)%vol_lo>brackets(3)%vol_hi) then
            band%status=bid_ask_reversed
            state='reversed'
            return
        else if (brackets(2)%vol_hi>brackets(3)%vol_lo) then
            band%status=bid_ask_trial
            state='overlap'
            return
        else
            state='separated'
        end if
        band%status=bid_ask_ok
        band%width=band%ask%vol-band%bid%vol
    end subroutine

    pure elemental subroutine endpoint(side,s,k,t,r,q,target,half,intrinsic_floor,ptol,reprice,fit,box)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,target,half,intrinsic_floor,ptol
        logical, intent(in) :: reprice
        type(fd_iv_result), intent(out) :: fit
        type(qdfp_iv_result), intent(out) :: box
        type(qdfp_result) :: check
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        box=qdfp_implied_vol(side,s,k,t,r,q,target,price_tol=ptol)
        fit=fd_iv_result(nan,nan,nan,nan,intrinsic_floor,nan,box%status,box%positive_vol_evals)
        if (box%status==qf_at_lower) fit%status=fd_iv_flat
        if (box%status==qf_outside_bounds.and.target<intrinsic_floor) fit%status=fd_iv_below_zero
        if (box%status/=qf_ok) return
        if (reprice) then
            check=qdfp_price(side,s,k,t,r,q,box%vol)
            fit%evaluations=fit%evaluations+1
            if (check%status/=qf_ok) then
                fit%status=qf_ill_conditioned
                return
            end if
            fit%price_error=check%price-target
            if (abs(fit%price_error)>ptol) then
                fit%status=qf_ill_conditioned
                return
            end if
        end if
        fit%vol=box%vol
        fit%vega=(box%price_hi-box%price_lo)/(box%vol_hi-box%vol_lo)
        if (reprice) then
            if (fit%vega>0) fit%vol_uncertainty=half/fit%vega
            if (fit%vol_uncertainty>.01_dp) fit%status=qf_ill_conditioned
        end if
    end subroutine
end module

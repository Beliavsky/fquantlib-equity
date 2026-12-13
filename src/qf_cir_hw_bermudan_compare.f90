! Same-curve Bermudan comparison, with one fixed Hull-White calibration at expiry.
module qf_cir_hw_bermudan_compare
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cash, only: cash_dividends,cash_event_grid,merge_cash_decisions
    use qf_exercise, only: exercise_schedule,exercise_event_grid
    use qf_cir_equity, only: cir_bond_discount,cir_equity_result,cir_equity_price
    use qf_cir_hw_compare, only: cir_hw_match
    use qf_bsm_hull_white, only: bsm_hw_parameters
    use qf_bsm_hw_bermudan, only: hw_bermudan_result,bsm_hw_bermudan_strip
    use qf_hw_bermudan_quad, only: hw_exercise_premium,hw_cash_bermudan
    implicit none
    private
    type, public :: cir_hw_bermudan_result
        type(cir_equity_result) :: cir_european,cir_bermudan
        type(hw_bermudan_result) :: hw
        real(dp) :: cir_premium,hw_premium,premium_difference,hw_mc_premium
        logical :: hw_grid_used
    end type
    public :: compare_cir_hw_bermudan_strip
contains
    pure function compare_cir_hw_bermudan_strip(side,spot,strike,q,vol,match,exercise,train,paths,seed, &
                                               spot_steps,rate_steps,time_steps,domain_scale,dividends,before_cash) result(out)
        integer, intent(in) :: side(:),train,paths
        real(dp), intent(in) :: spot,strike(:),q,vol
        type(cir_hw_match), intent(in) :: match
        type(exercise_schedule), intent(in) :: exercise
        integer(int64), intent(in) :: seed
        integer, intent(in), optional :: spot_steps,rate_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: before_cash
        type(cir_hw_bermudan_result) :: out(size(strike))
        type(bsm_hw_parameters) :: model
        type(hw_bermudan_result) :: hv(size(strike))
        real(dp), allocatable :: tau(:),dates(:),discounts(:)
        real(dp), allocatable :: ct(:),amounts(:),nodes(:),jumps(:)
        integer, allocatable :: decisions(:)
        logical :: before
        real(dp) :: nan,t,g,cash_value(2)
        integer :: st,i
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out%cir_european=cir_equity_result(nan,nan,nan,nan,qf_invalid,0,nan)
        out%cir_bermudan=cir_equity_result(nan,nan,nan,nan,qf_invalid,0,nan)
        out%hw=hw_bermudan_result(nan,nan,nan,nan,qf_invalid,0)
        out%cir_premium=nan
        out%hw_premium=nan
        out%premium_difference=nan
        out%hw_mc_premium=nan
        out%hw_grid_used=.false.
        if (match%status/=qf_ok.or.size(strike)/=size(side)) return
        if (size(strike)<1.or.size(strike)>256) return
        if (.not.ieee_is_finite(q)) return
        if (abs(q)>.5_dp) return
        t=match%expiry
        call exercise_event_grid(exercise,t,tau,st,dates)
        if (st/=qf_ok) return
        if (size(dates)>256) return
        discounts=[cir_bond_discount(pack(dates,dates>0),match%cir),match%discount]
        model=bsm_hw_parameters(vol,match%cir%mean_reversion,match%hw_variance_match_vol,match%cir%rho)
        call cash_event_grid(dividends,t,1._dp,tau,amounts,st,ct)
        if (st/=qf_ok) return
        if (size(ct)>0) then
            if (.not.all(ieee_is_finite([spot,vol]))) return
            if (spot<1.e-40_dp.or.spot>1.e40_dp.or.vol<0.or.vol>2) return
            before=.true.
            if (present(before_cash)) before=before_cash
            ! Include expiry as a sentinel for the common event merger.
            dates=[dates,t]
            call merge_cash_decisions(dates,ct,amounts,nodes,jumps,decisions)
            if (size(nodes)>9) return
            discounts=cir_bond_discount(nodes,match%cir)
            do i=1,size(strike)
                if (side(i)/=qf_call.and.side(i)/=qf_put) cycle
                if (.not.ieee_is_finite(strike(i))) cycle
                out(i)%cir_european=cir_equity_price(side(i),spot,strike(i),t,q,vol,match%cir,dividends=dividends, &
                                                    spot_steps=spot_steps,rate_steps=rate_steps,time_steps=time_steps, &
                                                    domain_scale=domain_scale)
                if (out(i)%cir_european%status/=qf_ok) then
                    out(i)%cir_bermudan=out(i)%cir_european
                    cycle
                end if
                if (size(dates)==1) then
                    out(i)%cir_bermudan=out(i)%cir_european
                else
                    out(i)%cir_bermudan=cir_equity_price(side(i),spot,strike(i),t,q,vol,match%cir,exercise=exercise, &
                                                        dividends=dividends,before_cash=before,spot_steps=spot_steps, &
                                                        rate_steps=rate_steps,time_steps=time_steps,domain_scale=domain_scale)
                end if
                if (out(i)%cir_bermudan%status/=qf_ok) cycle
                call hw_cash_bermudan(side(i),spot,strike(i),t,q,model,nodes(:size(nodes)-1),discounts, &
                                      jumps,decisions,before,cash_value)
                if (.not.all(ieee_is_finite(cash_value))) cycle
                out(i)%hw=hw_bermudan_result(cash_value(2),cash_value(1),nan,nan,qf_ok,0)
                out(i)%hw_grid_used=.true.
                out(i)%cir_premium=out(i)%cir_bermudan%price-out(i)%cir_european%price
                out(i)%hw_premium=cash_value(2)-cash_value(1)
                out(i)%premium_difference=out(i)%cir_premium-out(i)%hw_premium
            end do
            return
        end if
        hv=bsm_hw_bermudan_strip(side,spot,strike,t,0._dp,q,model,exercise,train,paths,seed,discounts)
        do i=1,size(strike)
            if (hv(i)%status/=qf_ok) then
                out(i)%hw=hv(i)
                cycle
            end if
            out(i)%hw=hv(i)
            out(i)%hw_mc_premium=hv(i)%price-hv(i)%european
            out(i)%hw_premium=out(i)%hw_mc_premium
            if (size(dates)>=2.and.size(dates)<=8) then
                if (dates(1)==0) then
                    g=hw_exercise_premium(side(i),spot,strike(i),t,q,model,dates,[1._dp,discounts])
                else
                    g=hw_exercise_premium(side(i),spot,strike(i),t,q,model,dates,discounts)
                end if
                if (ieee_is_finite(g)) then
                    out(i)%hw_premium=g
                    out(i)%hw_grid_used=.true.
                end if
            end if
            out(i)%cir_european=cir_equity_price(side(i),spot,strike(i),t,q,vol,match%cir,spot_steps=spot_steps, &
                                                rate_steps=rate_steps,time_steps=time_steps,domain_scale=domain_scale)
            ! With nonnegative CIR rates, no cash dividends and q<=0,
            ! European call continuation dominates immediate exercise.
            ! Do not apply this shortcut to Gaussian Hull-White rates.
            if (size(dates)==0.or.(side(i)==qf_call.and.q<=0)) then
                out(i)%cir_bermudan=out(i)%cir_european
            else
                out(i)%cir_bermudan=cir_equity_price(side(i),spot,strike(i),t,q,vol,match%cir,exercise=exercise, &
                                                    spot_steps=spot_steps,rate_steps=rate_steps,time_steps=time_steps, &
                                                    domain_scale=domain_scale)
            end if
            if (out(i)%cir_european%status/=qf_ok.or.out(i)%cir_bermudan%status/=qf_ok) cycle
            out(i)%cir_premium=out(i)%cir_bermudan%price-out(i)%cir_european%price
            out(i)%premium_difference=out(i)%cir_premium-out(i)%hw_premium
        end do
    end function
end module

module qf_european_curve
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,bsm_result,iv_result,bsm_price_greeks,bsm_implied_vol
    use qf_discount, only: discount_curve,discount_point,discount_at, &
        curve_valuation_day,curve_valuation_mismatch
    implicit none
    private
    type, public :: curve_option_result
        real(dp) :: price,delta,gamma,vega,parallel_rho
        integer :: status
    end type curve_option_result
    public :: european_curve_price,european_curve_iv
    interface european_curve_price
        module procedure price_flat_yield,price_dividend_curve
    end interface
    interface european_curve_iv
        module procedure iv_flat_yield,iv_dividend_curve
    end interface
contains
    pure elemental function price_dividend_curve(side,s,k,expiry,dividend_curve,vol,curve) result(out)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: s,k,vol
        type(discount_curve), intent(in) :: dividend_curve,curve
        type(curve_option_result) :: out
        real(dp) :: r,q,t,nan
        integer :: status
        type(bsm_result) :: g

        call two_curve_inputs(expiry,curve,dividend_curve,r,q,t,status)
        if (status /= qf_ok) then
            nan = ieee_value(0._dp,ieee_quiet_nan)
            out = curve_option_result(nan,nan,nan,nan,nan,status)
            return
        end if
        g = bsm_price_greeks(side,s,k,t,r,q,vol)
        out = curve_option_result(g%price,g%delta,g%gamma,g%vega,g%rho,g%status)
    end function price_dividend_curve

    pure elemental function iv_dividend_curve(side,s,k,expiry,dividend_curve,quote,curve,quote_tol) result(out)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: s,k,quote
        type(discount_curve), intent(in) :: dividend_curve,curve
        real(dp), intent(in), optional :: quote_tol
        type(iv_result) :: out
        real(dp) :: r,q,t,nan
        integer :: status

        call two_curve_inputs(expiry,curve,dividend_curve,r,q,t,status)
        if (status /= qf_ok) then
            nan = ieee_value(0._dp,ieee_quiet_nan)
            out = iv_result(nan,nan,nan,status)
            return
        end if
        out = bsm_implied_vol(side,s,k,t,r,q,quote,quote_tol)
    end function iv_dividend_curve

    pure elemental subroutine two_curve_inputs(expiry,curve,dividend_curve,r,q,t,status)
        integer, intent(in) :: expiry
        type(discount_curve), intent(in) :: curve,dividend_curve
        real(dp), intent(out) :: r,q,t
        integer, intent(out) :: status
        type(discount_point) :: interest,dividend

        r = 0
        q = 0
        t = 0
        interest = discount_at(curve,expiry)
        status = interest%status
        if (status /= qf_ok) return
        dividend = discount_at(dividend_curve,expiry)
        status = dividend%status
        if (status /= qf_ok) return
        if (curve_valuation_day(curve) /= curve_valuation_day(dividend_curve)) then
            status = curve_valuation_mismatch
            return
        end if
        ! Without cash jumps, only the integrated rates to expiry matter.
        t = interest%years
        if (t == 0) return
        r = interest%zero_rate
        q = dividend%zero_rate
    end subroutine two_curve_inputs

    pure elemental function price_flat_yield(side,s,k,expiry,q,vol,curve) result(out)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: s,k,q,vol
        type(discount_curve), intent(in) :: curve
        type(curve_option_result) :: out
        type(discount_point) :: point
        type(bsm_result) :: g
        real(dp) :: nan,r

        point = discount_at(curve,expiry)
        if (point%status /= qf_ok) then
            nan = ieee_value(0._dp,ieee_quiet_nan)
            out = curve_option_result(nan,nan,nan,nan,nan,point%status)
            return
        end if
        ! For a European payoff without cash jumps, integrated rates are
        ! sufficient. Do not expose flat-rate theta as a curve-roll theta.
        r = 0
        if (point%years > 0) r = point%zero_rate
        g = bsm_price_greeks(side,s,k,point%years,r,q,vol)
        out = curve_option_result(g%price,g%delta,g%gamma,g%vega,g%rho,g%status)
    end function price_flat_yield

    pure elemental function iv_flat_yield(side,s,k,expiry,q,quote,curve,quote_tol) result(out)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: s,k,q,quote
        type(discount_curve), intent(in) :: curve
        real(dp), intent(in), optional :: quote_tol
        type(iv_result) :: out
        type(discount_point) :: point
        real(dp) :: nan,r

        point = discount_at(curve,expiry)
        if (point%status /= qf_ok) then
            nan = ieee_value(0._dp,ieee_quiet_nan)
            out = iv_result(nan,nan,nan,point%status)
            return
        end if
        r = 0
        if (point%years > 0) r = point%zero_rate
        out = bsm_implied_vol(side,s,k,point%years,r,q,quote,quote_tol)
    end function iv_flat_yield
end module qf_european_curve

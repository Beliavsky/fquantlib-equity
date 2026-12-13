! Brackets of a single observed strike slice. No interpolation or price fit.
module qf_strike_coverage
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_surface, only: vol_outside_grid
    implicit none
    private
    public :: strike_bracket,find_strike_bracket
    type :: strike_bracket
        real(dp) :: lower,upper,distance_down,distance_up,width,width_over_forward
        integer :: status
    end type strike_bracket
contains
    pure function find_strike_bracket(strikes,forward,log_moneyness) result(bracket)
        real(dp), intent(in) :: strikes(:),forward,log_moneyness
        type(strike_bracket) :: bracket
        real(dp) :: nan,k,left,right,tol,x
        integer :: n,i
        nan = ieee_value(0._dp,ieee_quiet_nan)
        bracket = strike_bracket(nan,nan,nan,nan,nan,nan,qf_invalid)
        n = size(strikes)
        if (n == 0) return
        if (.not. all(ieee_is_finite(strikes))) return
        if (.not. all(ieee_is_finite([forward,log_moneyness]))) return
        if (min(forward,strikes(1)) < 1.e-100_dp .or. max(forward,strikes(n)) > 1.e100_dp) return
        if (any(strikes(2:) <= strikes(:n-1))) return
        left = strikes(1)/forward
        right = strikes(n)/forward
        x = log_moneyness
        tol = 32*epsilon(x)*max(1._dp,abs(log(left)),abs(log(right)))
        bracket%status = vol_outside_grid
        if (x < log(left)-tol .or. x > log(right)+tol) return
        ! Check log range first so arbitrary finite queries cannot overflow exp.
        k = max(strikes(1),min(strikes(n),exp(x)*forward))
        i = max(1,count(strikes <= k))
        if (i < n) then
            if (abs(k-strikes(i+1)) <= tol*strikes(i+1)) i = i+1
        end if
        if (abs(k-strikes(i)) <= tol*strikes(i)) then
            bracket = strike_bracket(strikes(i),strikes(i),0._dp,0._dp,0._dp,0._dp,qf_ok)
            return
        end if
        bracket = strike_bracket(strikes(i),strikes(i+1),k-strikes(i),strikes(i+1)-k, &
            strikes(i+1)-strikes(i),(strikes(i+1)-strikes(i))/forward,qf_ok)
    end function find_strike_bracket
end module qf_strike_coverage

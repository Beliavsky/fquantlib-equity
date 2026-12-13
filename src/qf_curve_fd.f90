module qf_curve_fd
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok
    use qf_exercise, only: exercise_schedule
    use qf_variance_clock, only: variance_path
    use qf_discount, only: discount_curve,discount_point,discount_at,forward_path,discount_forward_path, &
        curve_valuation_day,curve_valuation_mismatch
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends
    use qf_fd_iv, only: fd_implied_vol,fd_iv_result
    implicit none
    private
    public :: curve_fd_price,curve_fd_iv
    interface curve_fd_price
        module procedure flat_yield_fd_price,two_curve_fd_price
    end interface
    interface curve_fd_iv
        module procedure flat_yield_fd_iv,two_curve_fd_iv
    end interface
contains
    pure elemental function flat_yield_fd_price(side,s,k,expiry,q,vol,curve,space_steps,time_steps, &
        american,dividends,domain_sd,concentrated,escrowed) result(out)
        integer, intent(in) :: side,expiry,space_steps,time_steps
        real(dp), intent(in) :: s,k,q,vol
        type(discount_curve), intent(in) :: curve
        logical, intent(in), optional :: american,concentrated,escrowed
        type(cash_dividends), intent(in), optional :: dividends
        real(dp), intent(in), optional :: domain_sd
        type(fd_result) :: out

        out = curve_fd_price_impl(side,s,k,expiry,q,vol,curve,space_steps,time_steps, &
            american,dividends,domain_sd,concentrated,escrowed=escrowed)
    end function flat_yield_fd_price

    pure elemental function flat_yield_fd_iv(side,s,k,expiry,q,quote,curve,space_steps,time_steps, &
        american,dividends,max_vol,quote_tol,domain_sd,concentrated,escrowed) result(out)
        integer, intent(in) :: side,expiry,space_steps,time_steps
        real(dp), intent(in) :: s,k,q,quote
        type(discount_curve), intent(in) :: curve
        logical, intent(in), optional :: american,concentrated,escrowed
        type(cash_dividends), intent(in), optional :: dividends
        real(dp), intent(in), optional :: max_vol,quote_tol,domain_sd
        type(fd_iv_result) :: out

        out = curve_fd_iv_impl(side,s,k,expiry,q,quote,curve,space_steps,time_steps, &
            american,dividends,max_vol,quote_tol,domain_sd,concentrated,escrowed=escrowed)
    end function flat_yield_fd_iv

    pure elemental function two_curve_fd_price(side,s,k,expiry,dividend_curve,vol,curve,space_steps,time_steps, &
        american,dividends,domain_sd,concentrated,escrowed) result(out)
        integer, intent(in) :: side,expiry,space_steps,time_steps
        real(dp), intent(in) :: s,k,vol
        type(discount_curve), intent(in) :: dividend_curve,curve
        logical, intent(in), optional :: american,concentrated,escrowed
        type(cash_dividends), intent(in), optional :: dividends
        real(dp), intent(in), optional :: domain_sd
        type(fd_result) :: out

        out = curve_fd_price_impl(side,s,k,expiry,0._dp,vol,curve,space_steps,time_steps, &
            american,dividends,domain_sd,concentrated,dividend_curve,escrowed=escrowed)
    end function two_curve_fd_price

    pure elemental function two_curve_fd_iv(side,s,k,expiry,dividend_curve,quote,curve,space_steps,time_steps, &
        american,dividends,max_vol,quote_tol,domain_sd,concentrated,escrowed) result(out)
        integer, intent(in) :: side,expiry,space_steps,time_steps
        real(dp), intent(in) :: s,k,quote
        type(discount_curve), intent(in) :: dividend_curve,curve
        logical, intent(in), optional :: american,concentrated,escrowed
        type(cash_dividends), intent(in), optional :: dividends
        real(dp), intent(in), optional :: max_vol,quote_tol,domain_sd
        type(fd_iv_result) :: out

        out = curve_fd_iv_impl(side,s,k,expiry,0._dp,quote,curve,space_steps,time_steps, &
            american,dividends,max_vol,quote_tol,domain_sd,concentrated,dividend_curve,escrowed=escrowed)
    end function two_curve_fd_iv

    pure elemental function curve_fd_price_impl(side,s,k,expiry,q,vol,curve,space_steps,time_steps, &
        american,dividends,domain_sd,concentrated,yield_curve,exercise,variance_clock,escrowed) result(out)
        integer, intent(in) :: side,expiry,space_steps,time_steps
        real(dp), intent(in) :: s,k,q,vol
        type(discount_curve), intent(in) :: curve
        type(discount_curve), intent(in), optional :: yield_curve
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        logical, intent(in), optional :: american,concentrated,escrowed
        type(cash_dividends), intent(in), optional :: dividends
        real(dp), intent(in), optional :: domain_sd
        type(fd_result) :: out
        type(discount_point) :: maturity
        type(forward_path) :: path
        type(forward_path), allocatable :: yield_path
        integer :: status
        real(dp) :: nan,r

        call build_paths(curve,expiry,yield_curve,maturity,path,yield_path,status)
        if (status /= qf_ok) then
            nan = ieee_value(0._dp,ieee_quiet_nan)
            out = fd_result(nan,nan,nan,status,.false.,.false.,0)
            return
        end if
        r = 0
        if (maturity%years > 0) r = maturity%zero_rate
        out = finite_difference_price(side,s,k,maturity%years,r,q,vol,space_steps,time_steps, &
            american,domain_sd,dividends,concentrated,path,yield_path,exercise,variance_clock,escrowed)
    end function curve_fd_price_impl

    pure elemental function curve_fd_iv_impl(side,s,k,expiry,q,quote,curve,space_steps,time_steps, &
        american,dividends,max_vol,quote_tol,domain_sd,concentrated,yield_curve,exercise,variance_clock,escrowed) result(out)
        integer, intent(in) :: side,expiry,space_steps,time_steps
        real(dp), intent(in) :: s,k,q,quote
        type(discount_curve), intent(in) :: curve
        type(discount_curve), intent(in), optional :: yield_curve
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        logical, intent(in), optional :: american,concentrated,escrowed
        type(cash_dividends), intent(in), optional :: dividends
        real(dp), intent(in), optional :: max_vol,quote_tol,domain_sd
        type(fd_iv_result) :: out
        type(discount_point) :: maturity
        type(forward_path) :: path
        type(forward_path), allocatable :: yield_path
        integer :: status
        real(dp) :: nan,r

        call build_paths(curve,expiry,yield_curve,maturity,path,yield_path,status)
        if (status /= qf_ok) then
            nan = ieee_value(0._dp,ieee_quiet_nan)
            out = fd_iv_result(nan,nan,nan,nan,nan,nan,status,0)
            return
        end if
        r = 0
        if (maturity%years > 0) r = maturity%zero_rate
        out = fd_implied_vol(side,s,k,maturity%years,r,q,quote,space_steps,time_steps, &
            american,dividends,max_vol,quote_tol,domain_sd,concentrated,path,yield_path,exercise,variance_clock,escrowed)
    end function curve_fd_iv_impl
    pure subroutine build_paths(curve,expiry,yield_curve,maturity,path,yield_path,status)
        type(discount_curve), intent(in) :: curve
        integer, intent(in) :: expiry
        type(discount_curve), intent(in), optional :: yield_curve
        type(discount_point), intent(out) :: maturity
        type(forward_path), intent(out) :: path
        type(forward_path), allocatable, intent(out) :: yield_path
        integer, intent(out) :: status

        maturity = discount_at(curve,expiry)
        call discount_forward_path(curve,expiry,path,status)
        if (status == qf_ok .and. present(yield_curve)) then
            allocate(yield_path)
            call discount_forward_path(yield_curve,expiry,yield_path,status)
            if (status == qf_ok) then
                if (curve_valuation_day(curve) /= curve_valuation_day(yield_curve)) status = curve_valuation_mismatch
            end if
        end if
    end subroutine build_paths
end module qf_curve_fd

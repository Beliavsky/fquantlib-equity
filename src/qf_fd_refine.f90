module qf_fd_refine
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_ill_conditioned,qf_invalid
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,fd_max_space,fd_max_time
    use qf_fd_iv, only: fd_implied_vol,fd_iv_result
    use qf_exercise, only: exercise_schedule
    use qf_variance_clock, only: variance_path
    use qf_discount, only: forward_path
    implicit none
    private
    integer, parameter, public :: grid_compared = 0, grid_coarse_unavailable = 1, &
        grid_fine_unavailable = 2, grid_both_unavailable = 3, grid_invalid_pair = 4
    type, public :: fd_iv_grid_result
        type(fd_iv_result) :: coarse,fine
        real(dp) :: iv_shift,price_shift
        integer :: status,price_shift_evaluations
    end type fd_iv_grid_result
    public :: fd_iv_grid_check, grid_check_status_name
contains
    pure elemental function fd_iv_grid_check(side,s,k,t,r,q,quote,space_steps,time_steps, &
        american,dividends,max_vol,quote_tol,domain_sd,coarse_fit,concentrated,rate_path,yield_path, &
        exercise,variance_clock) result(out)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,quote
        logical, intent(in), optional :: american,concentrated
        type(cash_dividends), intent(in), optional :: dividends
        real(dp), intent(in), optional :: max_vol,quote_tol,domain_sd
        ! If present, this must be the result for these inputs and this exact base grid.
        type(fd_iv_result), intent(in), optional :: coarse_fit
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        type(fd_iv_grid_result) :: out
        type(fd_result) :: at_coarse_vol
        real(dp) :: nan
        logical :: have_coarse,have_fine

        nan = ieee_value(0._dp,ieee_quiet_nan)
        out%coarse = fd_iv_result(nan,nan,nan,nan,nan,nan,qf_invalid,0)
        out%fine = out%coarse
        out%iv_shift = nan
        out%price_shift = nan
        out%status = grid_invalid_pair
        out%price_shift_evaluations = 0

        ! Check before doubling, including for untrusted or huge step counts.
        if (space_steps < 16 .or. space_steps > fd_max_space/2 .or. mod(space_steps,2) /= 0) return
        if (time_steps < 1 .or. time_steps > fd_max_time/2) return

        if (present(coarse_fit)) then
            out%coarse = coarse_fit
        else
            out%coarse = fd_implied_vol(side,s,k,t,r,q,quote,space_steps,time_steps, &
                american,dividends,max_vol,quote_tol,domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock)
        end if
        out%fine = fd_implied_vol(side,s,k,t,r,q,quote,2*space_steps,2*time_steps, &
            american,dividends,max_vol,quote_tol,domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock)
        have_coarse = has_fit(out%coarse)
        have_fine = has_fit(out%fine)
        if (have_coarse .and. have_fine) then
            out%status = grid_compared
            out%iv_shift = out%fine%vol-out%coarse%vol
        else if (have_coarse) then
            out%status = grid_fine_unavailable
        else if (have_fine) then
            out%status = grid_coarse_unavailable
        else
            out%status = grid_both_unavailable
        end if

        ! Compare prices at one fixed volatility, not two fitted prices that
        ! necessarily match the quote. The coarse model price is already known.
        if (.not. have_coarse) return
        at_coarse_vol = finite_difference_price(side,s,k,t,r,q,out%coarse%vol, &
            2*space_steps,2*time_steps,american,domain_sd,dividends,concentrated,rate_path,yield_path,exercise,variance_clock)
        out%price_shift_evaluations = 1
        if (at_coarse_vol%status /= qf_ok) return
        out%price_shift = (at_coarse_vol%price-quote)-out%coarse%price_error
    end function fd_iv_grid_check

    pure elemental logical function has_fit(fit)
        type(fd_iv_result), intent(in) :: fit
        ! An ill-conditioned trial is still useful to compare, but retain
        ! the original statuses. Expiry, plateaus and zero-vol endpoints do
        ! not provide evidence of stability of positive-volatility solves.
        has_fit = (fit%status == qf_ok .or. fit%status == qf_ill_conditioned) .and. &
            ieee_is_finite(fit%vol)
    end function has_fit

    pure function grid_check_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(grid_compared)
            name = 'compared'
        case(grid_coarse_unavailable)
            name = 'coarse_iv_unavailable'
        case(grid_fine_unavailable)
            name = 'fine_iv_unavailable'
        case(grid_both_unavailable)
            name = 'both_ivs_unavailable'
        case(grid_invalid_pair)
            name = 'invalid_grid_pair'
        case default
            name = 'unknown_grid_status'
        end select
    end function grid_check_status_name
end module qf_fd_refine

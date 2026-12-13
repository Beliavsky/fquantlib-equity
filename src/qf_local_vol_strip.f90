! A supplied spot-local-volatility surface with an optional fixed cash schedule.
module qf_local_vol_strip
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_invalid
    use qf_cash, only: cash_dividends
    use qf_discount, only: forward_path
    use qf_exercise, only: exercise_schedule
    use qf_fd, only: fd_result,local_vol_context_function,local_vol_fd_price_with_context
    implicit none
    private
    public :: local_vol_strip
contains
    pure function local_vol_strip(side,spot,strike,t,r,q,sigma,context,mesh_vol,space_steps,time_steps, &
        american,domain_sd,dividends,concentrated,rate_path,yield_path,exercise, &
        exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:),space_steps,time_steps
        real(dp), intent(in) :: spot,strike(:),t,r,q,context(:,:),mesh_vol
        procedure(local_vol_context_function) :: sigma
        logical, intent(in), optional :: american,concentrated,exercise_before_cash,expiry_before_cash
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(fd_result) :: out(size(strike))
        real(dp) :: nan
        integer :: i

        if (size(side)/=size(strike)) then
            nan=ieee_value(0._dp,ieee_quiet_nan)
            out=fd_result(nan,nan,nan,qf_invalid,.false.,.false.,0)
            return
        end if
        do i=1,size(strike)
            out(i)=local_vol_fd_price_with_context(side(i),spot,strike(i),t,r,q,sigma,context,mesh_vol, &
                space_steps,time_steps,american,domain_sd,dividends,concentrated,rate_path,yield_path,exercise, &
                exercise_before_cash,expiry_before_cash)
        end do
    end function local_vol_strip
end module qf_local_vol_strip

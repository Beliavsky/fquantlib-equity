! Premium-style American options on lognormal driftless futures.
module qf_futures_american
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use qf_dates, only: valid_day, actual_365_fixed
    use qf_exercise, only: exercise_schedule, make_exercise_schedule, max_exercise_dates
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_expired
    use qf_futures_market, only: futures_option_market, futures_premium_style, futures_option_terms
    use qf_futures_black76, only: black76_futures_option, black76_result
    use qf_fd, only: fd_result, fd_max_space, fd_max_time
    use qf_fd_strip, only: finite_difference_strip, fd_trbdf2
    implicit none
    private
    type, public :: american_futures_result
        real(dp) :: price, european_price, early_exercise_premium, delta, gamma
        integer :: status
    end type american_futures_result
    public :: futures_option_market, futures_premium_style
    public :: american_futures_option, american_futures_strip, bermudan_futures_option
contains
    pure elemental function american_futures_option(market, side, strike, volatility, space_steps, time_steps) result(out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side, space_steps, time_steps
        real(dp), intent(in) :: strike, volatility
        type(american_futures_result) :: out, row(1)

        call american_futures_strip(market,[side],[strike],[volatility],space_steps,time_steps,row)
        out = row(1)
    end function american_futures_option

    pure function bermudan_futures_option(market, side, strike, volatility, exercise_days, &
            space_steps, time_steps) result(out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side, exercise_days(:), space_steps, time_steps
        real(dp), intent(in) :: strike, volatility
        type(american_futures_result) :: out, row(1)

        call american_futures_strip(market,[side],[strike],[volatility],space_steps,time_steps,row,exercise_days)
        out = row(1)
    end function bermudan_futures_option

    ! If the date list is absent, exercise is continuous. A present empty
    ! list is European. Expiry is always eligible and may also be listed.
    pure subroutine american_futures_strip(market, side, strike, volatility, space_steps, time_steps, out, exercise_days)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side(:), space_steps, time_steps
        real(dp), intent(in) :: strike(:), volatility(:)
        type(american_futures_result), intent(out) :: out(:)
        integer, intent(in), optional :: exercise_days(:)
        type(exercise_schedule) :: schedule
        type(black76_result) :: eu
        type(fd_result), allocatable :: grid_value(:)
        logical :: needs_grid(size(out))
        real(dp) :: tenor, df, rate, nan, intrinsic, first_df
        integer :: status, i, n

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = american_futures_result(nan,nan,nan,nan,nan,qf_invalid)
        if (size(out) /= size(side) .or. size(out) /= size(strike) .or. size(out) /= size(volatility)) return
        if (size(out) == 0 .or. market%margining /= futures_premium_style) return
        if (space_steps < 16 .or. space_steps > fd_max_space .or. mod(space_steps,2) /= 0) return
        if (time_steps < 1 .or. time_steps > fd_max_time) return
        call futures_option_terms(market,tenor,df,status)
        if (status == qf_invalid) return
        n = 0
        first_df = 1.0_dp
        if (present(exercise_days) .and. tenor >= 0) then
            if (size(exercise_days) > max_exercise_dates+1) return
            if (.not. all(valid_day(exercise_days))) return
            if (any(exercise_days < market%valuation_day) .or. any(exercise_days > market%option_expiry_day)) return
            n = size(exercise_days)
            if (n > 1) then
                if (any(exercise_days(2:) <= exercise_days(:n-1))) return
            end if
            n = count(exercise_days < market%option_expiry_day)
            if (n > 0) then
                call make_exercise_schedule(actual_365_fixed(market%valuation_day,exercise_days(:n)),schedule,status)
                if (status /= qf_ok) return
                first_df = exp(log(df)*actual_365_fixed(market%valuation_day,exercise_days(1))/tenor)
            end if
        end if
        needs_grid = .false.
        do i = 1, size(out)
            eu = black76_futures_option(market,side(i),strike(i),volatility(i))
            if (eu%status == qf_invalid) cycle
            if (tenor < 0) then
                out(i)%status = qf_expired
                cycle
            end if
            out(i)%european_price = eu%price
            if (tenor == 0 .or. df >= 1.0_dp .or. (present(exercise_days) .and. n == 0)) then
                ! With deterministic nonpositive rates and a futures martingale,
                ! discounted convex payoff is a submartingale.
                out(i) = american_futures_result(eu%price,eu%price,0.0_dp,eu%delta,eu%gamma,eu%status)
            else if (volatility(i) == 0) then
                intrinsic = max(0.0_dp,side(i)*(market%futures_price-strike(i)))
                out(i) = american_futures_result(intrinsic*first_df,eu%price,intrinsic*(first_df-df),nan,nan,qf_ok)
                if (market%futures_price /= strike(i)) then
                    out(i)%delta = 0.0_dp
                    if (intrinsic > 0) out(i)%delta = side(i)*first_df
                    out(i)%gamma = 0.0_dp
                end if
            else
                needs_grid(i) = .true.
            end if
        end do
        if (.not. any(needs_grid)) return
        rate = -log(df)/tenor
        ! r=q keeps the underlying drift zero; r still discounts continuation.
        if (present(exercise_days)) then
            grid_value = finite_difference_strip(side,market%futures_price,strike,tenor,rate,rate, &
                merge(volatility,nan,needs_grid),space_steps,time_steps,time_scheme=fd_trbdf2,exercise=schedule)
        else
            grid_value = finite_difference_strip(side,market%futures_price,strike,tenor,rate,rate, &
                merge(volatility,nan,needs_grid),space_steps,time_steps,american=.true.,time_scheme=fd_trbdf2)
        end if
        do i = 1, size(out)
            if (.not. needs_grid(i)) cycle
            out(i)%status = grid_value(i)%status
            if (out(i)%status /= qf_ok) cycle
            out(i)%price = grid_value(i)%price
            out(i)%early_exercise_premium = out(i)%price-out(i)%european_price
            out(i)%delta = grid_value(i)%delta
            out(i)%gamma = grid_value(i)%gamma
        end do
    end subroutine american_futures_strip
end module qf_futures_american

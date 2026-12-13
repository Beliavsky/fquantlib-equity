! qf-equity extension: full repricing of a signed, single-underlying option book.
module qf_scenario_pnl
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,bsm_result,bsm_price_greeks
    use qf_fd, only: fd_result,finite_difference_price,fd_max_space,fd_max_time
    use qf_dates, only: actual_365_fixed,valid_day
    use qf_cash, only: cash_dividends,max_cash_events
    use qf_dated_cash, only: make_dated_cash_dividends
    implicit none
    private

    type, public :: scenario_leg
        integer :: side,expiry
        logical :: american
        real(dp) :: strike,volatility,quantity,multiplier
    end type scenario_leg

    type, public :: market_shock
        real(dp) :: spot_pct,vol_points
    end type market_shock

    type, public :: scenario_report
        real(dp), allocatable :: base_price(:),price(:,:),leg_pnl(:,:),total_pnl(:),total_value(:)
        real(dp) :: base_value = 0
        integer :: status = qf_invalid
        integer :: bad_leg = 0,bad_scenario = 0
    end type scenario_report

    public :: scenario_pnl

contains

    pure function scenario_pnl(valuation,spot,r,q,legs,shocks,space_steps,time_steps,ex_dates,cash) result(out)
        integer, intent(in) :: valuation,space_steps,time_steps
        real(dp), intent(in) :: spot,r,q
        type(scenario_leg), intent(in) :: legs(:)
        type(market_shock), intent(in) :: shocks(:)
        integer, optional, intent(in) :: ex_dates(:)
        real(dp), optional, intent(in) :: cash(:)
        type(scenario_report) :: out
        type(cash_dividends), allocatable :: schedules(:)
        logical, allocatable :: use_fd(:)
        real(dp), allocatable :: maturity(:),units(:)
        real(dp) :: s,v
        integer :: i,j,n,m,stat

        n = size(legs)
        m = size(shocks)
        if (n == 0 .or. .not. valid_day(valuation)) return
        if (.not. all(ieee_is_finite([spot,r,q]))) return
        if (spot < 1.e-100_dp .or. spot > 1.e100_dp) return
        if (space_steps < 16 .or. space_steps > fd_max_space .or. mod(space_steps,2) /= 0) return
        if (time_steps < 1 .or. time_steps > fd_max_time) return
        if (present(ex_dates) .neqv. present(cash)) return
        if (present(ex_dates)) then
            if (size(ex_dates) /= size(cash) .or. size(ex_dates) > max_cash_events) return
            if (.not. all(valid_day(ex_dates)) .or. .not. all(ieee_is_finite(cash))) return
            if (any(cash < 0) .or. any(cash > 1.e100_dp)) return
            if (size(ex_dates) > 1) then
                if (any(ex_dates(2:) <= ex_dates(:size(ex_dates)-1))) return
            end if
        end if
        allocate(schedules(n),use_fd(n),maturity(n),units(n),out%base_price(n))
        allocate(out%price(n,m),out%leg_pnl(n,m),out%total_pnl(m),out%total_value(m))
        do i = 1,n
            out%bad_leg = i
            if (legs(i)%side /= qf_call .and. legs(i)%side /= qf_put) return
            if (.not. valid_day(legs(i)%expiry) .or. legs(i)%expiry < valuation) return
            if (.not. all(ieee_is_finite([legs(i)%strike,legs(i)%volatility,legs(i)%quantity,legs(i)%multiplier]))) return
            if (legs(i)%volatility < 0 .or. legs(i)%volatility > 1.e12_dp) return
            if (abs(legs(i)%quantity) > 1.e12_dp .or. legs(i)%multiplier <= 0 .or. legs(i)%multiplier > 1.e12_dp) return
            maturity(i) = actual_365_fixed(valuation,legs(i)%expiry)
            units(i) = legs(i)%quantity*legs(i)%multiplier
            use_fd(i) = legs(i)%american
            if (present(ex_dates)) then
                call make_dated_cash_dividends(valuation,legs(i)%expiry,ex_dates,cash,schedules(i),stat)
                if (stat /= qf_ok) then
                    out%status = stat
                    return
                end if
                use_fd(i) = use_fd(i) .or. any(ex_dates > valuation .and. ex_dates < legs(i)%expiry .and. cash > 0)
            else
                call make_dated_cash_dividends(valuation,legs(i)%expiry,[integer ::],[real(dp) ::],schedules(i),stat)
            end if
            call option_price(legs(i),spot,legs(i)%volatility,maturity(i),r,q,use_fd(i),schedules(i), &
                space_steps,time_steps,out%base_price(i),stat)
            if (stat /= qf_ok) then
                out%status = stat
                return
            end if
        end do
        out%base_value = sum(units*out%base_price)
        do j = 1,m
            out%bad_scenario = j
            out%bad_leg = 0
            if (.not. all(ieee_is_finite([shocks(j)%spot_pct,shocks(j)%vol_points]))) return
            if (shocks(j)%spot_pct <= -100 .or. shocks(j)%spot_pct > 1.e12_dp) return
            if (abs(shocks(j)%vol_points) > 1.e14_dp) return
            s = spot*(1 + shocks(j)%spot_pct/100)
            if (s < 1.e-100_dp .or. s > 1.e100_dp) return
            do i = 1,n
                out%bad_leg = i
                v = legs(i)%volatility + shocks(j)%vol_points/100
                if (v < 0 .or. v > 1.e12_dp) return
                if (shocks(j)%spot_pct == 0 .and. shocks(j)%vol_points == 0) then
                    out%price(i,j) = out%base_price(i)
                else
                    call option_price(legs(i),s,v,maturity(i),r,q,use_fd(i),schedules(i), &
                        space_steps,time_steps,out%price(i,j),stat)
                    if (stat /= qf_ok) then
                        out%status = stat
                        return
                    end if
                end if
            end do
            out%leg_pnl(:,j) = units*(out%price(:,j)-out%base_price)
            out%total_pnl(j) = sum(out%leg_pnl(:,j))
            out%total_value(j) = sum(units*out%price(:,j))
        end do
        out%bad_leg = 0
        out%bad_scenario = 0
        out%status = qf_ok
    end function scenario_pnl

    pure elemental subroutine option_price(leg,spot,vol,t,r,q,use_fd,cash,nx,nt,price,status)
        type(scenario_leg), intent(in) :: leg
        type(cash_dividends), intent(in) :: cash
        real(dp), intent(in) :: spot,vol,t,r,q
        logical, intent(in) :: use_fd
        integer, intent(in) :: nx,nt
        real(dp), intent(out) :: price
        integer, intent(out) :: status
        type(bsm_result) :: analytic
        type(fd_result) :: grid

        if (use_fd) then
            grid = finite_difference_price(leg%side,spot,leg%strike,t,r,q,vol,nx,nt, &
                american=leg%american,dividends=cash,concentrated=.true.)
            price = grid%price
            status = grid%status
        else
            analytic = bsm_price_greeks(leg%side,spot,leg%strike,t,r,q,vol)
            price = analytic%price
            status = analytic%status
        end if
    end subroutine option_price
end module qf_scenario_pnl

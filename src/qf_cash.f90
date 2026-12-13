module qf_cash
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_payoff, only: payoff_at, deterministic_future
    implicit none
    private
    integer, parameter, public :: max_cash_events = 256
    type, public :: cash_dividends
        private
        real(dp), allocatable :: times(:), amounts(:)
    end type cash_dividends
    public :: merge_cash_decisions,cash_decision_spots
    public :: make_cash_dividends, cash_event_grid, cash_boundary, apply_cash_jump
contains
    pure subroutine make_cash_dividends(times,amounts,schedule,status)
        real(dp), intent(in) :: times(:),amounts(:)
        type(cash_dividends), intent(out) :: schedule
        integer, intent(out) :: status
        integer :: n

        n = size(times)
        status = qf_invalid
        if (n /= size(amounts) .or. n > max_cash_events) return
        if (.not. all(ieee_is_finite(times)) .or. .not. all(ieee_is_finite(amounts))) return
        if (any(times <= 0) .or. any(times > 1.e6_dp)) return
        if (any(amounts < 0) .or. any(amounts > 1.e100_dp)) return
        if (n > 1) then
            if (any(times(2:) <= times(:n-1))) return
        end if
        schedule%times = times
        schedule%amounts = amounts
        status = qf_ok
    end subroutine make_cash_dividends

    ! Store events in the original chronological order but express times as
    ! backward PDE time (T minus calendar time); the array is then decreasing.
    pure subroutine cash_event_grid(schedule,maturity,scale,tau,amounts,status,forward_times,allow_at_maturity,include_zero)
        type(cash_dividends), intent(in), optional :: schedule
        real(dp), intent(in) :: maturity,scale
        real(dp), allocatable, intent(out) :: tau(:),amounts(:)
        real(dp), allocatable, optional, intent(out) :: forward_times(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: allow_at_maturity,include_zero
        logical :: include_last,keep_zero
        real(dp) :: min_gap
        integer :: n

        status = qf_ok
        if (.not. present(schedule)) then
            allocate(tau(0),amounts(0))
            if (present(forward_times)) allocate(forward_times(0))
            return
        end if
        if (.not. allocated(schedule%times)) then
            status = qf_invalid
            return
        end if
        min_gap = 16*epsilon(maturity)*maturity
        include_last=.false.
        if (present(allow_at_maturity)) include_last=allow_at_maturity
        if (any(schedule%times>maturity) .or. (.not. include_last .and. any(schedule%times==maturity))) then
            status = qf_invalid
            return
        end if
        keep_zero=.false.
        if (present(include_zero)) keep_zero=include_zero
        if (keep_zero) then
            tau = maturity - schedule%times
            amounts = schedule%amounts/scale
            if (present(forward_times)) forward_times = schedule%times
        else
            tau = maturity - pack(schedule%times,schedule%amounts > 0)
            amounts = pack(schedule%amounts,schedule%amounts > 0)/scale
            if (present(forward_times)) forward_times = pack(schedule%times,schedule%amounts > 0)
        end if
        n = size(tau)
        if (n == 0) return
        status = qf_invalid
        if (maturity-tau(1)<=min_gap) return
        if (tau(n)<=min_gap) then
            if (.not. include_last .or. tau(n)/=0) return
        end if
        if (n > 1) then
            if (any(tau(:n-1)-tau(2:) <= min_gap)) return
        end if
        status = qf_ok
    end subroutine cash_event_grid

    ! Merge cash event nodes with the scheduled decisions. Preserve
    ! the exact input times when there is no coincidence, and snap close
    ! companions to the cash date at the same tolerance as the FD grid.
    pure subroutine merge_cash_decisions(times,cash_times,amounts,nodes,jumps,decisions)
        real(dp), intent(inout) :: times(:)
        real(dp), intent(in) :: cash_times(:),amounts(:)
        real(dp), allocatable, intent(out) :: nodes(:),jumps(:)
        integer, allocatable, intent(out) :: decisions(:)
        real(dp) :: ts(size(times)+size(cash_times)),cash(size(ts)),et,ct,gap
        integer :: which(size(ts)),e,c,n
        gap=8*epsilon(1._dp)*times(size(times))
        n=0
        e=1
        c=1
        do while (e<=size(times) .or. c<=size(cash_times))
            et=huge(1._dp)
            ct=huge(1._dp)
            if (e<=size(times)) et=times(e)
            if (c<=size(cash_times)) ct=cash_times(c)
            n=n+1
            which(n)=0
            cash(n)=0
            if (c<=size(cash_times) .and. ct<=et+gap) then
                ts(n)=ct
                cash(n)=amounts(c)
                c=c+1
                if (e<=size(times) .and. abs(et-ct)<=gap) then
                    times(e)=ct
                    which(n)=e
                    e=e+1
                end if
            else
                ts(n)=et
                which(n)=e
                e=e+1
            end if
        end do
        nodes=ts(:n)
        jumps=cash(:n)
        decisions=which(:n)
    end subroutine merge_cash_decisions

    ! The exercise payoff and continuation may see different spots.
    pure elemental subroutine cash_decision_spots(pre,cash,before,exercise_spot,continuation_spot)
        real(dp), intent(in) :: pre,cash
        logical, intent(in) :: before
        real(dp), intent(out) :: exercise_spot,continuation_spot
        continuation_spot=max(0._dp,pre-cash)
        exercise_spot=merge(pre,continuation_spot,before)
    end subroutine cash_decision_spots

    ! Deterministic limiting value from a boundary node. Future cash events
    ! are accounted for on both sides of each jump in the American case.
    pure function cash_boundary(side,spot,strike,r,q,american,tau,event_tau,amounts) result(value)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,r,q,tau,event_tau(:),amounts(:)
        logical, intent(in) :: american
        real(dp) :: value,stock,previous,dt,df,leg
        integer :: i

        if (size(event_tau) == 0) then
            value = deterministic_future(side,spot,strike,tau,r,q,american)
            if (american) value = max(value,payoff_at(side,spot,strike))
            return
        end if
        value = 0
        if (american) value = payoff_at(side,spot,strike)
        stock = spot
        previous = tau
        do i = 1,size(event_tau)
            dt = previous-event_tau(i)
            if (american) then
                df = exp(-r*(tau-previous))
                leg = deterministic_future(side,stock,strike,dt,r,q,.true.)
                value = max(value,df*leg)
            end if
            stock = max(0._dp,stock*exp((r-q)*dt)-amounts(i))
            if (american) value = max(value,exp(-r*(tau-event_tau(i)))*payoff_at(side,stock,strike))
            previous = event_tau(i)
        end do
        df = exp(-r*(tau-previous))
        value = max(value,df*deterministic_future(side,stock,strike,previous,r,q,american))
    end function cash_boundary

    ! Backward map: the pre-dividend holder continues at S^+=max(0,S^- - D)
    ! or exercises at the pre-dividend spot. Use linear interpolation in
    ! stock, not log stock, with the absorbing-zero value below the grid.
    pure subroutine apply_cash_jump(side,grid,obstacle,strike,r,tau,amount,american,value,post,known_zero)
        integer, intent(in) :: side
        real(dp), intent(in) :: grid(0:),obstacle(0:),strike,r,tau,amount
        logical, intent(in) :: american
        real(dp), intent(inout) :: value(0:)
        real(dp), intent(out) :: post(0:)
        real(dp), intent(in), optional :: known_zero
        real(dp) :: zero_value,target,w
        integer :: i,j,n

        if (amount == 0) return
        post = value
        n = ubound(grid,1)
        if (present(known_zero)) then
            zero_value = known_zero
        else
            zero_value = payoff_at(side,0._dp,strike*exp(-r*tau))
            if (american) zero_value = max(zero_value,payoff_at(side,0._dp,strike))
        end if
        j = 0
        do i = 0,n
            target = max(0._dp,grid(i)-amount)
            if (target <= grid(0)) then
                w = target/grid(0)
                value(i) = (1-w)*zero_value + w*post(0)
            else
                do while (j < n-1)
                    if (grid(j+1) >= target) exit
                    j = j+1
                end do
                w = (target-grid(j))/(grid(j+1)-grid(j))
                value(i) = (1-w)*post(j)+w*post(j+1)
            end if
            if (american) value(i) = max(value(i),obstacle(i))
        end do
    end subroutine apply_cash_jump
end module qf_cash

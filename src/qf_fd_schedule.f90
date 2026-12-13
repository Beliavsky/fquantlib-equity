module qf_fd_schedule
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp
    use qf_discount, only: forward_path
    use qf_variance_clock, only: variance_path
    use qf_payoff, only: payoff_at,deterministic_future
    implicit none
    private
    public :: valid_forward_path,merge_curve_events,curve_boundary,max_discount_exponent,scheduled_boundary
contains
    pure logical function valid_forward_path(path,t) result(ok)
        type(forward_path), intent(in) :: path
        real(dp), intent(in) :: t
        integer :: n

        ok = .false.
        if (.not. allocated(path%ends) .or. .not. allocated(path%rates)) return
        n = size(path%ends)
        if (n /= size(path%rates)) return
        if (t == 0) then
            ok = n == 0
            return
        end if
        if (n < 1) return
        if (.not. all(ieee_is_finite(path%ends)) .or. .not. all(ieee_is_finite(path%rates))) return
        if (path%ends(1) <= 0 .or. path%ends(n) /= t .or. maxval(abs(path%rates)) > 1.e6_dp) return
        if (any(path%ends(2:) <= path%ends(:n-1))) return
        if (sum(abs(path%rates)*([path%ends(1),path%ends(2:)-path%ends(:n-1)])) > 100) return
        ok = .true.
    end function valid_forward_path

    ! Use terminal or maximum-to-exercise discount exponent, as appropriate.
    pure elemental function max_discount_exponent(t,flat,path,early) result(budget)
        real(dp), intent(in) :: t,flat
        type(forward_path), intent(in), optional :: path
        logical, intent(in) :: early
        real(dp) :: budget,integral,left
        integer :: i
        budget = max(0._dp,-flat*t)
        if (.not. present(path)) return
        budget = 0
        integral = 0
        left = 0
        do i = 1,size(path%rates)
            integral = integral+path%rates(i)*(path%ends(i)-left)
            budget = max(budget,-integral)
            left = path%ends(i)
        end do
        if (.not. early) budget = max(0._dp,-integral)
    end function max_discount_exponent

    ! Backward time: rates/yields are constant on the open interval ending
    ! at nodes(i); cash(i) is applied after stepping through to that node.
    pure subroutine merge_curve_events(t,r,q,rate_path,yield_path,ex_tau,amounts,nodes,rates,yields,cash,n, &
        exercise_tau,exercises,variance_clock,weights)
        real(dp), intent(in) :: t,r,q,ex_tau(:),amounts(:)
        type(forward_path), intent(in), optional :: rate_path,yield_path
        real(dp), allocatable, intent(out) :: nodes(:),rates(:),yields(:),cash(:)
        integer, intent(out) :: n
        real(dp), intent(in), optional :: exercise_tau(:)
        logical, allocatable, intent(out), optional :: exercises(:)
        type(variance_path), intent(in), optional :: variance_clock
        real(dp), allocatable, intent(out) :: weights(:)
        integer :: ri,qi,c,cap,e,vi
        real(dp) :: rate_at,yield_at,cash_at,node,exercise_at,gap,var_at

        ri = 1
        qi = 1
        if (present(rate_path)) ri = size(rate_path%rates)
        if (present(yield_path)) qi = size(yield_path%rates)
        vi = 1
        if (present(variance_clock)) vi=size(variance_clock%weights)
        c = size(ex_tau)
        e = 0
        if (present(exercise_tau)) e = size(exercise_tau)
        cap = ri+qi+vi-2+c+e
        gap=8*epsilon(t)*t
        if (present(exercises)) then
            allocate(exercises(0:cap))
            exercises=.false.
        end if
        allocate(nodes(0:cap),rates(cap),yields(cap),cash(0:cap),weights(cap))
        nodes(0) = 0
        cash(0) = 0
        n = 0
        do
            rate_at = t
            yield_at = t
            if (ri > 1) rate_at = t-rate_path%ends(ri-1)
            if (qi > 1) yield_at = t-yield_path%ends(qi-1)
            cash_at = huge(t)
            if (c > 0) cash_at = ex_tau(c)
            node = min(rate_at,yield_at,cash_at)
            var_at=t
            if (vi>1) var_at=t-variance_clock%ends(vi-1)
            if (var_at<node-gap) node=var_at
            exercise_at=huge(t)
            if (e>0) exercise_at=exercise_tau(e)
            ! Snap new clock/exercise dates to pre-existing knots within roundoff.
            if (exercise_at<node-gap) node=exercise_at
            n = n+1
            nodes(n) = node
            rates(n) = r
            yields(n) = q
            if (present(rate_path)) rates(n) = rate_path%rates(ri)
            if (present(yield_path)) yields(n) = yield_path%rates(qi)
            weights(n)=1
            if (present(variance_clock)) weights(n)=variance_clock%weights(vi)
            cash(n) = 0
            if (c > 0) then
                if (cash_at == node) then
                    cash(n) = amounts(c)
                    c = c-1
                end if
            end if
            if (e>0 .and. abs(exercise_at-node)<=gap) then
                if (present(exercises)) exercises(n)=.true.
                e=e-1
            end if
            if (node == t) exit
            if (ri > 1 .and. rate_at == node) ri = ri-1
            if (qi > 1 .and. yield_at == node) qi = qi-1
            if (vi>1 .and. abs(var_at-node)<=gap) vi=vi-1
        end do
    end subroutine merge_curve_events

    pure function curve_boundary(side,spot,strike,early,tau,interval,nodes,rates,yields,cash) result(value)
        integer, intent(in) :: side,interval
        real(dp), intent(in) :: spot,strike,tau,nodes(0:),rates(:),yields(:),cash(0:)
        logical, intent(in) :: early
        real(dp) :: value,stock,previous,dt,df,discount_integral,r,q
        integer :: i

        stock = spot
        previous = tau
        discount_integral = 0
        value = 0
        do i = interval,1,-1
            dt = previous-nodes(i-1)
            r = rates(i)
            q = yields(i)
            if (early) then
                df = exp(-discount_integral)
                value = max(value,df*payoff_at(side,stock,strike), &
                    df*deterministic_future(side,stock,strike,dt,r,q,.true.))
            end if
            discount_integral = discount_integral+r*dt
            stock = max(0._dp,stock*exp((r-q)*dt)-cash(i-1))
            previous = nodes(i-1)
        end do
        value = max(value,exp(-discount_integral)*payoff_at(side,stock,strike))
    end function curve_boundary

    ! Deterministic endpoint continuation. A coincident exercise decision
    ! uses the post-dividend spot. The caller handles exercise at the
    ! current endpoint separately, after the continuation step.
    pure function scheduled_boundary(side,spot,strike,tau,interval,nodes,rates,yields,cash,exercises,before_cash) result(value)
        integer, intent(in) :: side,interval
        real(dp), intent(in) :: spot,strike,tau,nodes(0:),rates(:),yields(:),cash(0:)
        logical, intent(in) :: exercises(0:)
        logical, intent(in), optional :: before_cash
        real(dp) :: value,stock,previous,dt,integral
        logical :: before
        integer :: i
        before=.false.
        if (present(before_cash)) before=before_cash
        stock=spot
        previous=tau
        integral=0
        value=0
        do i=interval,1,-1
            dt=previous-nodes(i-1)
            integral=integral+rates(i)*dt
            if (before .and. exercises(i-1) .and. i>1) then
                stock=stock*exp((rates(i)-yields(i))*dt)
                value=max(value,exp(-integral)*payoff_at(side,stock,strike))
                stock=max(0._dp,stock-cash(i-1))
            else
                stock=max(0._dp,stock*exp((rates(i)-yields(i))*dt)-cash(i-1))
                if (exercises(i-1) .or. i==1) value=max(value,exp(-integral)*payoff_at(side,stock,strike))
            end if
            previous=nodes(i-1)
        end do
    end function
end module qf_fd_schedule

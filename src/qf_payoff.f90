module qf_payoff
    use iso_fortran_env, only: real64
    implicit none
    private
    public :: payoff_at, deterministic_future
contains
    pure elemental function payoff_at(side,s,k) result(x)
        integer, intent(in) :: side
        real(real64), intent(in) :: s,k
        real(real64) :: x
        x = max(0._real64,side*(s-k))
    end function payoff_at

    pure elemental function discounted_payoff(side,s,k,r,q,t) result(x)
        integer, intent(in) :: side
        real(real64), intent(in) :: s,k,r,q,t
        real(real64) :: x
        x = max(0._real64,side*(s*exp(-q*t)-k*exp(-r*t)))
    end function discounted_payoff

    ! Value at expiry, plus a possible interior optimum for American exercise.
    ! The caller compares this value with immediate exercise separately.
    pure elemental function deterministic_future(side,s,k,t,r,q,american) result(value)
        integer, intent(in) :: side
        real(real64), intent(in) :: s,k,t,r,q
        logical, intent(in) :: american
        real(real64) :: value,span,z
        value = discounted_payoff(side,s,k,r,q,t)
        if (.not. american .or. t == 0 .or. s == 0) return
        if ((r > 0 .and. q > 0) .or. (r < 0 .and. q < 0)) then
            span = (r-q)*t
            z = log(abs(r))+log(k)-log(abs(q))-log(s)
            if (z > min(0._real64,span) .and. z < max(0._real64,span)) then
                value = max(value,discounted_payoff(side,s,k,r,q,(z/span)*t))
            end if
        end if
    end function deterministic_future
end module qf_payoff

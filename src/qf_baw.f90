! Numerical core adapted from QuantLib v1.41, baroneadesiwhaleyengine.cpp.
! Copyright (C) 2003, 2006 Ferdinando Ametrano
! Copyright (C) 2007 StatPro Italia srl
! Distributed under the terms in licenses/quantlib-baw.txt.
module qf_baw
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,status_name,black_price
    use qf_cash, only: cash_boundary
    implicit none
    private
    integer, parameter, public :: baw_negative_rate = 49,baw_small_variance = 50
    integer, parameter, public :: baw_european = 1,baw_continue = 2,baw_exercise = 3,baw_deterministic = 4
    integer, parameter :: max_iterations = 100
    real(dp), parameter :: inv_sqrt_2 = 1/sqrt(2._dp),inv_sqrt_2pi=1/sqrt(2*acos(-1._dp))
    real(dp), parameter :: residual_tol = 1.e-6_dp ! Upstream tolerance, as a fraction of strike.
    type, public :: baw_result
        real(dp) :: price,critical_spot
        integer :: status,branch,iterations
    end type baw_result
    type :: baw_setup
        real(dp) :: df=0,dq=0,carry=0,sd=0,seed=0,power=0,loading=0
        integer :: status=qf_invalid,branch=0,iterations=0
    end type
    public :: baw_price,baw_strip,baw_status_name,baw_branch_name
contains
    pure elemental real(dp) function normal_cdf(x) result(y)
        real(dp), intent(in) :: x
        y = .5_dp*erfc(-x*inv_sqrt_2)
    end function normal_cdf

    pure elemental real(dp) function root(side,n,m) result(power)
        integer, intent(in) :: side
        real(dp), intent(in) :: n,m
        real(dp) :: a,b
        a = 1-n
        b = sqrt(a*a+4*m)
        if (side*a < 0 .and. m > 0) then
            power = 2*m/(side*b-a) ! Same root, avoiding cancellation.
        else
            power = (a+side*b)/2
        end if
    end function root

    pure elemental logical function valid_contract(side,s,strike)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,strike
        valid_contract=.false.
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([s,strike]))) return
        valid_contract=min(s,strike)>=1.e-100_dp.and.max(s,strike)<=1.e100_dp
    end function

    pure elemental function baw_price(side,s,strike,t,r,q,vol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,strike,t,r,q,vol
        type(baw_result) :: out
        type(baw_setup) :: state
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=baw_result(nan,nan,qf_invalid,0,0)
        if (.not.valid_contract(side,s,strike)) return
        state=prepare(side,t,r,q,vol)
        out=evaluate(side,s,strike,t,r,q,state)
    end function

    ! Reuse one normalized critical-spot solve per requested side.
    pure function baw_strip(side,s,strikes,t,r,q,vol) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,strikes(:),t,r,q,vol
        type(baw_result) :: out(size(strikes))
        type(baw_setup) :: state(2)
        logical :: prepared(2)
        integer :: i,j
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=baw_result(nan,nan,qf_invalid,0,0)
        if (size(side)/=size(strikes)) return
        prepared=.false.
        do i=1,size(strikes)
            if (.not.valid_contract(side(i),s,strikes(i))) cycle
            j=merge(1,2,side(i)==qf_call)
            if (.not.prepared(j)) then
                state(j)=prepare(side(i),t,r,q,vol)
                prepared(j)=.true.
            end if
            out(i)=evaluate(side(i),s,strikes(i),t,r,q,state(j))
        end do
    end function

    pure elemental function prepare(side,t,r,q,vol) result(state)
        integer, intent(in) :: side
        real(dp), intent(in) :: t,r,q,vol
        type(baw_setup) :: state
        real(dp) :: var,fwd,n,m,kappa,power,qu,limit,h,seed,d1,prob,density,eu,lhs,rhs,slope,denom,step,loading
        integer :: it
        if (.not.all(ieee_is_finite([t,r,q,vol]))) return
        if (t<0.or.t>1.e6_dp.or.vol<0.or.vol>1.e12_dp) return
        if (max(abs(r),abs(q))>1.e6_dp) return
        if (max(abs(r*t),abs(q*t),abs((r-q)*t))>100) return
        if (r<0.and.t>0) then
            state%status=baw_negative_rate
            return
        end if
        state%sd=vol*sqrt(t)
        if (state%sd>32) return
        if (t==0.or.vol==0) then
            state%status=qf_ok
            state%branch=baw_deterministic
            return
        end if
        state%df=exp(-r*t)
        state%dq=exp(-q*t)
        state%carry=state%dq/state%df
        if ((side==qf_call.and.state%dq>=1).or.(side==qf_put.and.state%df==1.and.state%dq<=1)) then
            state%status=qf_ok
            state%branch=baw_european
            return
        end if
        var=state%sd*state%sd
        if (var<epsilon(1._dp)) then
            state%status=baw_small_variance
            return
        end if
        ! Approximate the free boundary using strike as numeraire. The same
        ! asymptotic seed, finite-horizon power and Newton step as upstream.
        state%status = qf_no_convergence
        n = 2*log(state%carry)/var
        m = -2*log(state%df)/var
        qu = root(side,n,m)
        if (side == qf_call) then
            if (qu <= 1) return
        else
            if (qu >= 0) return
        end if
        limit = qu/(qu-1)
        if (limit == 1) return
        h = -(log(state%carry)+side*2*state%sd)/(limit-1)
        if (h > 200) return
        if (side == qf_call) then
            seed = 1+(limit-1)*(1-exp(h))
        else
            seed = limit+(1-limit)*exp(h)
        end if
        if (abs(state%df-1) <= 1000*epsilon(1._dp)*state%df) then
            kappa = 2/var
        else
            kappa = m/(1-state%df)
        end if
        power = root(side,n,kappa)
        if (power == 0) return
        do it = 0,max_iterations
            state%iterations = it
            if (.not. ieee_is_finite(seed)) return
            if (seed < 1.e-50_dp .or. seed > 1.e50_dp) return
            fwd = seed*state%carry
            eu = black_price(side,fwd,1._dp,state%df,state%sd)
            if (.not. ieee_is_finite(eu)) return
            d1 = log(fwd)/state%sd+state%sd/2
            prob = state%dq*normal_cdf(side*d1)
            loading = side*(1-prob)/power
            lhs = side*(seed-1)
            rhs = eu+seed*loading
            if (abs(lhs-rhs) <= residual_tol) exit
            if (it == max_iterations) return
            density = state%dq*inv_sqrt_2pi*exp(-d1*d1/2)/state%sd
            slope = side*prob*(1-1/power)+(side-density)/power
            denom = side-slope
            if (abs(denom) <= epsilon(1._dp)) return
            step = (rhs-lhs)/denom
            seed = seed+step
        end do
        if (side*(seed-1) < 0 .or. loading < 0) return
        state%seed=seed
        state%power=power
        state%loading=loading
        state%status=qf_ok
    end function

    pure elemental function evaluate(side,s,strike,t,r,q,state) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,strike,t,r,q
        type(baw_setup), intent(in) :: state
        type(baw_result) :: out
        real(dp) :: nan,base,unit_spot,log_value
        real(dp), parameter :: no_events(0)=[real(dp)::]
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=baw_result(nan,nan,state%status,state%branch,state%iterations)
        if (out%status/=qf_ok) return
        if (state%branch==baw_deterministic) then
            out%price=cash_boundary(side,s,strike,r,q,.true.,t,no_events,no_events)
            return
        end if
        base=black_price(side,s*state%carry,strike,state%df,state%sd)
        if (.not.ieee_is_finite(base)) then
            out%status=qf_invalid
            return
        end if
        if (state%branch==baw_european) then
            out%price=base
            return
        end if
        unit_spot=s/strike
        out%critical_spot=state%seed*strike
        if (side*(unit_spot-state%seed)>=0) then
            out%price=side*(s-strike)
            out%branch=baw_exercise
        else
            log_value=state%power*(log(unit_spot)-log(state%seed))
            out%price=base+(state%loading*out%critical_spot)*exp(min(0._dp,log_value))
            out%branch=baw_continue
        end if
    end function

    pure function baw_status_name(code) result(name)
        integer, intent(in) :: code
        character(:), allocatable :: name
        select case(code)
        case(baw_negative_rate)
            name = 'negative_rate_unsupported'
        case(baw_small_variance)
            name = 'variance_too_small'
        case default
            name = status_name(code)
        end select
    end function baw_status_name

    pure function baw_branch_name(code) result(name)
        integer, intent(in) :: code
        character(:), allocatable :: name
        select case(code)
        case(baw_european)
            name = 'european_limit'
        case(baw_continue)
            name = 'continuation'
        case(baw_exercise)
            name = 'exercise'
        case(baw_deterministic)
            name = 'deterministic_exact'
        case default
            name = ''
        end select
    end function baw_branch_name
end module qf_baw

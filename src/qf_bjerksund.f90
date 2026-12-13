! Pricing core adapted from QuantLib v1.41, bjerksundstenslandengine.cpp.
! Copyright (C) 2003 Ferdinando Ametrano
! Copyright (C) 2007 StatPro Italia srl
! Copyright (C) 2023 Klaus Spanderen
! Distributed under the terms in licenses/quantlib-bjerksund.txt.
module qf_bjerksund
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,status_name,black_price
    use qf_cash, only: cash_boundary
    implicit none
    private
    integer, parameter, public :: bs_negative_rate=51,bs_small_variance=52,bs_formula_unavailable=53
    integer, parameter, public :: bs_european=1,bs_continue=2,bs_exercise=3,bs_deterministic=4
    real(dp), parameter :: inv_sqrt_2=1/sqrt(2._dp)
    type, public :: bjerksund_result
        real(dp) :: price,trigger_spot
        integer :: status,branch
    end type bjerksund_result
    public :: bjerksund_price,bjerksund_status_name,bjerksund_branch_name
contains
    pure elemental function log_scaled_tail(log_scale,x) result(value)
        real(dp), intent(in) :: log_scale,x
        real(dp) :: value,z
        z = -x*inv_sqrt_2
        if (x < -1) then
            value = log_scale-z*z+log(.5_dp*erfc_scaled(z))
        else
            value = log_scale+log(.5_dp*erfc(z))
        end if
    end function log_scaled_tail

    ! Reflected truncated moment. Combine powers and normal tails before
    ! exponentiating, so a large power times a tiny tail stays finite.
    pure elemental function phi(s,p,h,barrier,rt,bt,sd) result(value)
        real(dp), intent(in) :: s,p,h,barrier,rt,bt,sd
        real(dp) :: value,var,lambda,x,li,kappa,first,second
        var = sd*sd
        li = log(barrier/s)
        lambda = -rt+p*bt+.5_dp*p*(p-1)*var
        x = -(log(s/h)+bt+(p-.5_dp)*var)/sd
        kappa = 2*bt/var+2*p-1
        first = log_scaled_tail(lambda,x)
        second = log_scaled_tail(lambda+kappa*li,x-2*li/sd)
        value = ieee_value(0._dp,ieee_quiet_nan)
        if (.not. all(ieee_is_finite([first,second]))) return
        if (max(first,second) > 200) return
        value = exp(first)-exp(second)
    end function phi

    pure elemental function bjerksund_price(side,spot,strike,t,r,q,vol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t,r,q,vol
        type(bjerksund_result) :: out
        real(dp), parameter :: no_events(0) = [real(dp)::]
        real(dp) :: nan,s,x,rd,dd,sd,var,bt,rt,fwd,base,disc,beta,b_infinity,b_zero,width,ht,barrier,terms(5),unit_price
        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = bjerksund_result(nan,nan,qf_invalid,0)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([spot,strike,t,r,q,vol]))) return
        if (min(spot,strike) < 1.e-100_dp .or. max(spot,strike) > 1.e100_dp) return
        if (t < 0 .or. t > 1.e6_dp .or. vol < 0 .or. vol > 1.e12_dp) return
        if (max(abs(r),abs(q)) > 1.e6_dp) return
        if (max(abs(r*t),abs(q*t),abs((r-q)*t)) > 100) return
        if (r < 0 .and. t > 0) then
            out%status = bs_negative_rate
            return
        end if
        sd = vol*sqrt(t)
        if (sd > 32) return
        if (t == 0 .or. vol == 0) then
            out%price = cash_boundary(side,spot,strike,r,q,.true.,t,no_events,no_events)
            out%status = qf_ok
            out%branch = bs_deterministic
            return
        end if

        ! QuantLib uses American put-call symmetry: exchange spot/strike
        ! and the two discount factors before evaluating the call formula.
        if (side == qf_call) then
            x = strike
            s = spot/x
            rd = exp(-r*t)
            dd = exp(-q*t)
        else
            x = spot
            s = strike/x
            rd = exp(-q*t)
            dd = exp(-r*t)
        end if
        fwd = s*dd/rd
        base = black_price(qf_call,fwd,1._dp,rd,sd)
        if (.not. ieee_is_finite(base)) return
        if (dd >= 1 .and. dd >= rd) then
            out = bjerksund_result(x*base,nan,qf_ok,bs_european)
            return
        end if
        var = sd*sd
        if (var < epsilon(1._dp)) then
            out%status = bs_small_variance
            return
        end if

        out%status = bs_formula_unavailable
        bt = log(dd/rd)
        rt = -log(rd)
        disc = (bt/var-.5_dp)**2+2*rt/var
        if (disc < 0) return
        beta = .5_dp-bt/var+sqrt(disc)
        if (beta <= 1) return
        b_infinity = beta/(beta-1)
        b_zero = 1
        if (bt /= rt) b_zero = max(1._dp,rt/(rt-bt))
        width = b_infinity-b_zero
        if (width <= 0) return
        ht = -(bt+2*sd)*b_zero/width
        if (ht > 200) return
        barrier = b_zero+width*(1-exp(ht))
        if (barrier < 1 .or. .not. ieee_is_finite(barrier)) return

        if (s >= barrier) then
            unit_price = s-1
            out%branch = bs_exercise
        else if (log(barrier/fwd)/sd > 12.5_dp) then
            unit_price = base
            out%branch = bs_european
        else
            terms = [phi(s,beta,barrier,barrier,rt,bt,sd),phi(s,1._dp,barrier,barrier,rt,bt,sd), &
                phi(s,1._dp,1._dp,barrier,rt,bt,sd),phi(s,0._dp,barrier,barrier,rt,bt,sd), &
                phi(s,0._dp,1._dp,barrier,rt,bt,sd)]
            if (.not. all(ieee_is_finite(terms))) return
            unit_price = s*(terms(2)-terms(3))-terms(4)+terms(5)+ &
                (barrier-1)*exp(beta*log(s/barrier))*(1-terms(1))
            out%branch = bs_continue
        end if
        ! The continuation approximation is floored at the European price,
        ! then the outer engine checks immediate exercise. Keep both checks.
        if (unit_price < base) then
            unit_price = base
            out%branch = bs_european
        end if
        if (unit_price < (s-1)*(1+10*epsilon(1._dp))) then
            unit_price = max(0._dp,s-1)
            out%branch = bs_exercise
        end if
        out%price = x*unit_price
        if (out%branch == bs_continue .or. out%branch == bs_exercise) &
            out%trigger_spot = merge(strike*barrier,strike/barrier,side == qf_call)
        out%status = qf_ok
    end function bjerksund_price

    pure function bjerksund_status_name(code) result(name)
        integer, intent(in) :: code
        character(:), allocatable :: name
        select case(code)
        case(bs_negative_rate)
            name = 'negative_rate_unsupported'
        case(bs_small_variance)
            name = 'variance_too_small'
        case(bs_formula_unavailable)
            name = 'approximation_unavailable'
        case default
            name = status_name(code)
        end select
    end function bjerksund_status_name

    pure function bjerksund_branch_name(code) result(name)
        integer, intent(in) :: code
        character(:), allocatable :: name
        select case(code)
        case(bs_european)
            name = 'european_limit'
        case(bs_continue)
            name = 'continuation'
        case(bs_exercise)
            name = 'exercise'
        case(bs_deterministic)
            name = 'deterministic_exact'
        case default
            name = ''
        end select
    end function bjerksund_branch_name
end module qf_bjerksund

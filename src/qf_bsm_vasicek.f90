! Targeted adaptation of QuantLib 1.44 AnalyticBlackVasicekEngine.
! Exact kernel moments and yield support replace the source's Simpson integration.
! See licenses/quantlib-bsm-vasicek.txt.
module qf_bsm_vasicek
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired,qf_ill_conditioned,black_price
    use qf_bsm_hull_white, only: kernel_moments
    implicit none
    private
    type, public :: bsm_vasicek_parameters
        real(dp) :: initial_rate,mean_reversion,long_run_rate,rate_vol,equity_vol,correlation
        real(dp) :: lambda=0._dp
    end type
    type, public :: vasicek_bond_result
        real(dp) :: discount,mean_integrated_rate,variance_integrated_rate
        integer :: status
    end type
    type, public :: bsm_vasicek_result
        real(dp) :: price,discount,forward,total_variance,equity_variance,rate_variance,cross_variance
        integer :: status
    end type
    type :: pricing_state
        real(dp) :: discount,forward,w,equity,rate,cross
        integer :: status
    end type
    public :: vasicek_bond,bsm_vasicek_price,bsm_vasicek_discount_price,bsm_vasicek_price_strip
contains
    pure elemental logical function valid_rates(t,p) result(ok)
        real(dp), intent(in) :: t
        type(bsm_vasicek_parameters), intent(in) :: p
        ok=.false.
        if (.not.all(ieee_is_finite([t,p%initial_rate,p%mean_reversion,p%long_run_rate,p%rate_vol,p%lambda]))) return
        ok=t>=0.and.t<=50.and.p%mean_reversion>=0.and.p%mean_reversion<=25 &
            .and.p%rate_vol>=0.and.p%rate_vol<=1.and.max(abs(p%initial_rate),abs(p%long_run_rate))<=2 &
            .and.abs(p%lambda)<=10
    end function

    pure elemental function vasicek_bond(t,p) result(bond)
        real(dp), intent(in) :: t
        type(bsm_vasicek_parameters), intent(in) :: p
        type(vasicek_bond_result) :: bond
        real(dp) :: nan,m1,m2
        nan=ieee_value(0._dp,ieee_quiet_nan)
        bond=vasicek_bond_result(nan,nan,nan,qf_invalid)
        if (.not.valid_rates(t,p)) return
        call kernel_moments(p%mean_reversion*t,m1,m2)
        bond=bond_moments(t,p,m1,m2)
    end function

    pure elemental function bond_moments(t,p,m1,m2) result(bond)
        real(dp), intent(in) :: t,m1,m2
        type(bsm_vasicek_parameters), intent(in) :: p
        type(vasicek_bond_result) :: bond
        real(dp) :: logdf
        ! QuantLib sign: drift = a*(b-r) + lambda*sigma_r. Keeping
        ! lambda*sigma_r separate avoids dividing by a at zero mean reversion.
        bond%mean_integrated_rate=t*p%initial_rate+t*t*m1* &
            (p%mean_reversion*(p%long_run_rate-p%initial_rate)+p%lambda*p%rate_vol)
        bond%variance_integrated_rate=t*(p%rate_vol*t)**2*m2
        logdf=-bond%mean_integrated_rate+.5_dp*bond%variance_integrated_rate
        bond%discount=ieee_value(0._dp,ieee_quiet_nan)
        bond%status=qf_ill_conditioned
        if (abs(logdf)>100) return
        bond%discount=exp(logdf)
        bond%status=qf_ok
    end function

    pure elemental function bsm_vasicek_price(side,spot,strike,t,q,p) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t,q
        type(bsm_vasicek_parameters), intent(in) :: p
        type(bsm_vasicek_result) :: out
        type(pricing_state) :: st
        st=flat_yield_state(spot,t,q,p)
        out=evaluate(side,spot,strike,st)
    end function

    pure elemental function bsm_vasicek_discount_price(side,spot,strike,t,dividend_discount,p) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t,dividend_discount
        type(bsm_vasicek_parameters), intent(in) :: p
        type(bsm_vasicek_result) :: out
        type(pricing_state) :: st
        st=prepare(spot,t,dividend_discount,p)
        out=evaluate(side,spot,strike,st)
    end function

    pure subroutine bsm_vasicek_price_strip(side,spot,strike,t,q,p,out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),t,q
        type(bsm_vasicek_parameters), intent(in) :: p
        type(bsm_vasicek_result), intent(out) :: out(:)
        type(pricing_state) :: st
        if (size(side)/=size(strike).or.size(out)/=size(strike)) then
            out=invalid_result(qf_invalid)
            return
        end if
        st=flat_yield_state(spot,t,q,p)
        out=evaluate(side,spot,strike,st)
    end subroutine

    pure elemental function flat_yield_state(spot,t,q,p) result(st)
        real(dp), intent(in) :: spot,t,q
        type(bsm_vasicek_parameters), intent(in) :: p
        type(pricing_state) :: st
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        st=pricing_state(nan,nan,nan,nan,nan,nan,qf_invalid)
        if (.not.all(ieee_is_finite([t,q]))) return
        if (t<0.or.t>50.or.abs(q)>2) return
        st=prepare(spot,t,exp(-q*t),p)
    end function

    pure elemental function prepare(spot,t,dividend_discount,p) result(st)
        real(dp), intent(in) :: spot,t,dividend_discount
        type(bsm_vasicek_parameters), intent(in) :: p
        type(pricing_state) :: st
        type(vasicek_bond_result) :: bond
        real(dp) :: nan,m1,m2,h,e,rho
        nan=ieee_value(0._dp,ieee_quiet_nan)
        st=pricing_state(nan,nan,nan,nan,nan,nan,qf_invalid)
        if (.not.all(ieee_is_finite([spot,dividend_discount,p%equity_vol,p%correlation]))) return
        if (.not.valid_rates(t,p)) return
        if (spot<1.e-60_dp.or.spot>1.e60_dp.or.dividend_discount<1.e-60_dp.or.dividend_discount>1.e60_dp) return
        if (p%equity_vol<0.or.p%equity_vol>4.or.abs(p%correlation)>1) return
        if (t==0) then
            if (dividend_discount/=1) return
            st=pricing_state(1._dp,spot,0._dp,0._dp,0._dp,0._dp,qf_expired)
            return
        end if
        call kernel_moments(p%mean_reversion*t,m1,m2)
        bond=bond_moments(t,p,m1,m2)
        if (bond%status/=qf_ok) then
            st%status=bond%status
            return
        end if
        st%discount=bond%discount
        st%forward=spot*dividend_discount/st%discount
        e=p%equity_vol
        h=t*p%rate_vol
        rho=p%correlation
        st%equity=t*e*e
        st%rate=bond%variance_integrated_rate
        st%cross=2*t*rho*e*h*m1
        ! Split into the squared average and the nonnegative centered variance.
        st%w=t*((e+rho*h*m1)**2+h*h*(max(0._dp,m2-m1*m1)+(1-rho*rho)*m1*m1))
        st%status=qf_ill_conditioned
        if (st%forward<1.e-100_dp.or.st%forward>1.e100_dp.or.st%w>32._dp**2) return
        st%status=qf_ok
    end function

    pure elemental function evaluate(side,spot,strike,st) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike
        type(pricing_state), intent(in) :: st
        type(bsm_vasicek_result) :: out
        out=invalid_result(qf_invalid)
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.ieee_is_finite(strike)) return
        if (strike<1.e-60_dp.or.strike>1.e60_dp) return
        if (st%status==qf_invalid) return
        out=bsm_vasicek_result(out%price,st%discount,st%forward,st%w,st%equity,st%rate,st%cross,st%status)
        if (st%status==qf_expired) out%price=max(0._dp,side*(spot-strike))
        if (st%status/=qf_ok) return
        out%price=black_price(side,st%forward,strike,st%discount,sqrt(st%w))
        if (.not.ieee_is_finite(out%price)) out%status=qf_ill_conditioned
    end function

    pure elemental function invalid_result(status) result(out)
        integer, intent(in) :: status
        type(bsm_vasicek_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=bsm_vasicek_result(nan,nan,nan,nan,nan,nan,nan,status)
    end function
end module qf_bsm_vasicek

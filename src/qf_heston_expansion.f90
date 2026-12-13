! Targeted port of QuantLib v1.41 HestonExpansionEngine (European vanilla).
! Copyright (C) 2014 Fabien Le Floc'h. See licenses/quantlib-heston-expansion.txt.
module qf_heston_expansion
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_expired,qf_no_convergence,qf_call,qf_put,black_price
    use qf_heston, only: heston_parameters
    use qf_heston_expansion_coeffs, only: lpp2_z0,lpp2_z1,lpp2_z2,lpp3_z0,lpp3_z1,lpp3_z2,lpp3_z3
    implicit none
    private
    integer, parameter, public :: heston_lpp2=1,heston_lpp3=2,heston_forde=3
    type, public :: heston_expansion_state
        private
        real(dp) :: coeff(0:4)=0,forward=0,discount=0,root_t=0
        integer :: method=0,status=qf_invalid
        logical :: exact=.false.
    end type
    type, public :: heston_expansion_result
        real(dp) :: price,vol
        logical :: floored
        integer :: status
    end type
    public :: heston_parameters,prepare_heston_expansion,evaluate_heston_expansion
    public :: heston_expansion_price,heston_expansion_price_strip
contains
    pure elemental function prepare_heston_expansion(s,t,r,q,p,method) result(state)
        real(dp), intent(in) :: s,t,r,q
        type(heston_parameters), intent(in) :: p
        integer, intent(in) :: method
        type(heston_expansion_state) :: state
        real(dp) :: x,e,e2,e3,e4,frac,v,theta,kappa,sigma,rho,b0,b1,b2,a0,a1,a2
        if (method<heston_lpp2.or.method>heston_forde) return
        if (.not.all(ieee_is_finite([s,t,r,q,p%v0,p%theta,p%kappa,p%sigma,p%rho]))) return
        if (s<1.e-60_dp.or.s>1.e60_dp.or.t<0.or.t>100) return
        if (max(abs(r),abs(q))>100) return
        if (max(abs(r),abs(q))*t>40) return
        if (min(p%v0,p%theta,p%kappa,p%sigma)<0.or.max(p%v0,p%theta,p%kappa,p%sigma)>100.or.abs(p%rho)>=1) return
        state%method=method
        state%forward=s*exp((r-q)*t)
        state%discount=exp(-r*t)
        state%root_t=sqrt(t)
        if (t==0) then
            state%status=qf_expired
            return
        end if
        v=p%v0
        kappa=p%kappa
        theta=p%theta
        sigma=p%sigma
        rho=p%rho
        x=kappa*t
        if (sigma==0.or.(v==0.and.(theta==0.or.kappa==0))) then
            ! The expansion is unnecessary when the variance path is deterministic.
            if (x<=.01_dp) then
                frac=x*(.5_dp+x*(-1._dp/6+x*(1._dp/24+x*(-1._dp/120+x*(1._dp/720-x/5040)))))
            else
                frac=1-(1-exp(-x))/x
            end if
            state%coeff(0)=sqrt((1-frac)*v+frac*theta)
            state%exact=.true.
            state%status=qf_ok
            return
        end if
        state%status=qf_no_convergence
        if (method==heston_forde) then
            if (v<1.e-8_dp) return
            b0=sqrt(v)
            b1=b0*(rho*sigma/(4*v))
            b2=b0*((1-5*rho*rho/2)/24*sigma*sigma/(v*v))
            a0=-sigma*sigma/12*(1-rho*rho/4)+v*rho*sigma/4+kappa/2*(theta-v)
            a1=rho*sigma/(24*v)*(sigma*sigma*(1-rho*rho)-2*kappa*(theta+v)+v*rho*sigma)
            a2=(176*sigma*sigma-480*kappa*theta-712*rho*rho*sigma*sigma+521*rho**4*sigma*sigma+ &
                40*sigma*rho**3*v+1040*kappa*theta*rho*rho-80*v*kappa*rho*rho)*sigma*sigma/(v*v*7680)
            state%coeff=[b0*b0+a0*t,2*b0*b1+a1*t,2*b0*b2+b1*b1+a2*t,2*b1*b2,b2*b2]
        else
            ! Positive denominators, bounded exponentials and a guard against severe
            ! cancellation in the source formulas at kappa*t near zero.
            if (x<.02_dp.or.x>30.or.max(v,theta)<1.e-8_dp) return
            e=exp(x)
            e2=e*e
            e3=e2*e
            if (method==heston_lpp2) then
                state%coeff(0)=lpp2_z0(t,kappa,theta,sigma,v,rho,e,e2,e3)
                state%coeff(1)=lpp2_z1(t,kappa,theta,sigma,v,rho,e,e2)
                state%coeff(2)=lpp2_z2(t,kappa,theta,sigma,v,rho,e,e2)
            else
                e4=e2*e2
                state%coeff(0)=lpp3_z0(t,kappa,theta,sigma,v,rho,e,e2,e3,e4)
                state%coeff(1)=lpp3_z1(t,kappa,theta,sigma,v,rho,e,e2,e3)
                state%coeff(2)=lpp3_z2(t,kappa,theta,sigma,v,rho,e,e2,e3)
                state%coeff(3)=lpp3_z3(t,kappa,theta,sigma,v,rho,e,e2,e3,e4)
            end if
        end if
        if (all(ieee_is_finite(state%coeff))) state%status=qf_ok
    end function

    pure elemental function evaluate_heston_expansion(state,side,k) result(out)
        type(heston_expansion_state), intent(in) :: state
        integer, intent(in) :: side
        real(dp), intent(in) :: k
        type(heston_expansion_result) :: out
        real(dp) :: nan,x,value
        integer :: i
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_expansion_result(nan,nan,.false.,qf_invalid)
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.ieee_is_finite(k)) return
        if (k<1.e-60_dp.or.k>1.e60_dp) return
        out%status=state%status
        if (state%status==qf_expired) then
            out%price=max(0._dp,side*(state%forward-k))
            return
        end if
        if (state%status/=qf_ok) return
        if (state%exact) then
            out%vol=state%coeff(0)
        else
            x=log(k/state%forward)
            value=state%coeff(4)
            do i=3,0,-1
                value=state%coeff(i)+x*value
            end do
            if (.not.ieee_is_finite(value)) then
                out%status=qf_no_convergence
                return
            end if
            out%floored=value<1.e-8_dp
            out%vol=max(1.e-8_dp,value)
            if (state%method==heston_forde) out%vol=sqrt(out%vol)
        end if
        out%price=black_price(side,state%forward,k,state%discount,out%vol*state%root_t)
        if (.not.ieee_is_finite(out%price)) out%status=qf_no_convergence
    end function

    pure elemental function heston_expansion_price(side,s,k,t,r,q,p,method) result(out)
        integer, intent(in) :: side,method
        real(dp), intent(in) :: s,k,t,r,q
        type(heston_parameters), intent(in) :: p
        type(heston_expansion_result) :: out
        out=evaluate_heston_expansion(prepare_heston_expansion(s,t,r,q,p,method),side,k)
    end function

    pure subroutine heston_expansion_price_strip(side,s,k,t,r,q,p,method,out)
        integer, intent(in) :: side(:),method
        real(dp), intent(in) :: s,k(:),t,r,q
        type(heston_parameters), intent(in) :: p
        type(heston_expansion_result), intent(out) :: out(:)
        type(heston_expansion_state) :: state
        real(dp) :: nan
        if (size(side)/=size(k).or.size(out)/=size(k)) then
            nan=ieee_value(0._dp,ieee_quiet_nan)
            out=heston_expansion_result(nan,nan,.false.,qf_invalid)
            return
        end if
        state=prepare_heston_expansion(s,t,r,q,p,method)
        out=evaluate_heston_expansion(state,side,k)
    end subroutine
end module

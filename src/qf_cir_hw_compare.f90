! Same-curve equity option comparison: CIR versus Hull-White.
module qf_cir_hw_compare
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_cir_equity, only: cir_parameters,cir_equity_result,cir_bond_discount,cir_equity_price
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_discount_price,kernel_moments
    implicit none
    private
    type, public :: cir_hw_match
        real(dp) :: expiry,discount,cir_forward_rate_integral_variance,hw_variance_match_vol,hw_diffusion_match_vol
        type(cir_parameters) :: cir
        integer :: status
    end type
    type, public :: cir_hw_result
        type(cir_equity_result) :: cir
        type(bsm_hw_result) :: hw_variance_matched,hw_diffusion_matched
    end type
    public :: match_cir_hw,compare_cir_hw_price
contains
    pure elemental function match_cir_hw(t,p) result(out)
        real(dp), intent(in) :: t
        type(cir_parameters), intent(in) :: p
        type(cir_hw_match) :: out
        real(dp) :: nan,m1,m2,normalized_variance
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=cir_hw_match(t,nan,nan,nan,nan,p,qf_invalid)
        if (.not.ieee_is_finite(t)) return
        if (t<=0.or.t>15) return
        out%discount=cir_bond_discount(t,p)
        if (.not.ieee_is_finite(out%discount)) return
        normalized_variance=scaled_forward_rate_integral_variance(t,p)
        out%cir_forward_rate_integral_variance=t**3*normalized_variance
        call kernel_moments(p%mean_reversion*t,m1,m2)
        out%hw_variance_match_vol=sqrt(normalized_variance/m2)
        out%hw_diffusion_match_vol=p%rate_vol*sqrt(p%initial_rate)
        out%status=qf_ok
    end function

    pure elemental function compare_cir_hw_price(side,spot,strike,q,vol,matched,spot_steps,rate_steps,time_steps, &
                                                   domain_scale) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,q,vol
        type(cir_hw_match), intent(in) :: matched
        integer, intent(in), optional :: spot_steps,rate_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cir_hw_result) :: out
        type(bsm_hw_parameters) :: hw
        real(dp) :: t,dq,nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out%cir=cir_equity_result(nan,nan,nan,nan,qf_invalid,0,nan)
        out%hw_variance_matched=bsm_hw_result(nan,nan,nan,nan,nan,nan,nan,qf_invalid)
        out%hw_diffusion_matched=out%hw_variance_matched
        if (matched%status/=qf_ok.or..not.ieee_is_finite(q)) return
        if (abs(q)>.5_dp) return
        t=matched%expiry
        dq=exp(-q*t)
        out%cir=cir_equity_price(side,spot,strike,t,q,vol,matched%cir,spot_steps=spot_steps,rate_steps=rate_steps, &
                                 time_steps=time_steps,domain_scale=domain_scale)
        hw=bsm_hw_parameters(vol,matched%cir%mean_reversion,matched%hw_variance_match_vol,matched%cir%rho)
        out%hw_variance_matched=bsm_hw_discount_price(side,spot,strike,t,matched%discount,dq,hw)
        hw%rate_vol=matched%hw_diffusion_match_vol
        out%hw_diffusion_matched=bsm_hw_discount_price(side,spot,strike,t,matched%discount,dq,hw)
    end function

    pure function scaled_forward_rate_integral_variance(t,p) result(v)
        real(dp), intent(in) :: t
        type(cir_parameters), intent(in) :: p
        real(dp) :: v,g,h,y(3),k1(3),k2(3),k3(3),k4(3),x,k,a
        integer :: n,i
        a=p%rate_vol**2
        k=p%mean_reversion
        v=0
        if (a==0.or.(p%initial_rate==0.and.k*p%long_run_rate==0)) return
        g=sqrt(k*k+2*a)
        ! Riccati tangent equations in dimensionless time x in [0,1].
        ! C=B_lambda/t, G=-B_lambdalambda/(eta^2*t^3); third state integrates G.
        ! Dividing out eta^2 avoids cancellation in the deterministic limit.
        n=max(256,ceiling(40*g*t))
        h=1._dp/n
        y=0
        do i=0,n-1
            x=i*h
            k1=rhs(x,y,t,k,a,g)
            k2=rhs(x+.5_dp*h,y+.5_dp*h*k1,t,k,a,g)
            k3=rhs(x+.5_dp*h,y+.5_dp*h*k2,t,k,a,g)
            k4=rhs(x+h,y+h*k3,t,k,a,g)
            y=y+h*(k1+2*k2+2*k3+k4)/6
        end do
        v=a*(p%initial_rate*y(2)+k*p%long_run_rate*t*y(3))
    end function

    pure function rhs(x,y,t,k,a,g) result(dy)
        real(dp), intent(in) :: x,y(3),t,k,a,g
        real(dp) :: dy(3),z,h,b,rate
        z=g*t*x
        if (z<1.e-4_dp) then
            h=t*x*(1-z*(.5_dp-z*(1._dp/6-z*(1._dp/24-z/120))))
        else
            h=(1-exp(-z))/g
        end if
        b=h/(1-a*h/(g+k))
        rate=t*(k+a*b)
        dy=[1-rate*y(1),y(1)**2-rate*y(2),y(2)]
    end function
end module

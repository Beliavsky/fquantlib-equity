! Price and spot-Greek correction adapted from QuantLib v1.44, juquadraticengine.cpp.
! Copyright (C) 2004 Neil Firth; 2007 StatPro Italia srl; 2013 Fabien Le Floc'h.
! Distributed under the terms in licenses/quantlib-ju-zhong.txt.
module qf_ju_zhong
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_expired,status_name,black_price
    use qf_baw, only: baw_price,baw_result,baw_negative_rate,baw_small_variance
    use qf_cash, only: cash_boundary
    implicit none
    private
    integer, parameter, public :: ju_european=1,ju_continue=2,ju_exercise=3,ju_deterministic=4
    integer, parameter, public :: ju_negative_rate=baw_negative_rate,ju_small_variance=baw_small_variance
    real(dp), parameter :: is2=1/sqrt(2._dp),ip=1/sqrt(2*acos(-1._dp))
    real(dp), parameter :: no_events(0)=[real(dp)::]
    type, public :: ju_zhong_result
        real(dp) :: price,delta,gamma,critical_spot
        integer :: status,branch,iterations
    end type
    type :: ju_setup
        real(dp) :: sd=0,df=0,dq=0,carry=0,seed=0,lambda=0,premium=0,b=0,c=0
        integer :: status=qf_invalid,branch=0,iterations=0
    end type
    public :: ju_zhong_price,ju_zhong_strip,ju_zhong_status_name
contains
    pure elemental function blank() result(out)
        type(ju_zhong_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=ju_zhong_result(nan,nan,nan,nan,qf_invalid,0,0)
    end function

    pure elemental real(dp) function cdf(x)
        real(dp), intent(in) :: x
        cdf=.5_dp*erfc(-x*is2)
    end function

    pure elemental logical function valid_contract(side,s,k)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k
        valid_contract=.false.
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([s,k]))) return
        valid_contract=min(s,k)>=1.e-100_dp.and.max(s,k)<=1.e100_dp
    end function

    pure elemental function ju_zhong_price(side,s,k,t,r,q,vol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,vol
        type(ju_zhong_result) :: out
        out=blank()
        if (.not.valid_contract(side,s,k)) return
        out=evaluate(side,s,k,t,r,q,prepare(side,t,r,q,vol))
    end function

    ! The count reports distinct normalized BAW setups, including failed solves.
    pure subroutine ju_zhong_strip(side,s,strikes,t,r,q,vol,out,boundary_solves)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,strikes(:),t,r,q,vol
        type(ju_zhong_result), intent(out) :: out(:)
        integer, intent(out), optional :: boundary_solves
        type(ju_setup) :: states(2)
        logical :: used(2),attempt
        integer :: i,j
        out=blank()
        if (present(boundary_solves)) boundary_solves=0
        if (size(side)/=size(strikes).or.size(side)/=size(out)) return
        used=.false.
        do i=1,size(side)
            if (.not.valid_contract(side(i),s,strikes(i))) cycle
            j=merge(1,2,side(i)==qf_call)
            if (.not.used(j)) then
                call build_setup(side(i),t,r,q,vol,states(j),attempt)
                used(j)=.true.
                if (present(boundary_solves).and.attempt) boundary_solves=boundary_solves+1
            end if
            out(i)=evaluate(side(i),s,strikes(i),t,r,q,states(j))
        end do
    end subroutine

    pure elemental function prepare(side,t,r,q,vol) result(a)
        integer, intent(in) :: side
        real(dp), intent(in) :: t,r,q,vol
        type(ju_setup) :: a
        logical :: attempt
        call build_setup(side,t,r,q,vol,a,attempt)
    end function

    pure elemental subroutine build_setup(side,t,r,q,vol,a,attempt)
        integer, intent(in) :: side
        real(dp), intent(in) :: t,r,q,vol
        type(ju_setup), intent(out) :: a
        logical, intent(out) :: attempt
        type(baw_result) :: boundary
        real(dp) :: var,rt,qt,alpha,beta,alpha_h,d,alpha_dlambda,f,d1,d2,ev,alpha_ev_h
        logical :: european
        a=ju_setup()
        attempt=.false.
        if (.not.all(ieee_is_finite([t,r,q,vol]))) return
        if (t<0.or.t>1.e6_dp.or.vol<0.or.vol>1.e12_dp.or.max(abs(r),abs(q))>1.e6_dp) return
        rt=r*t
        qt=q*t
        if (max(abs(rt),abs(qt),abs(rt-qt))>100) return
        a%sd=vol*sqrt(t)
        if (a%sd>32) return
        if (t==0) then
            a%status=qf_expired
            a%branch=ju_deterministic
            return
        end if
        a%df=exp(-rt)
        a%dq=exp(-qt)
        a%carry=a%dq/a%df
        european=(side==qf_call.and.q<=0.and.q<=r).or.(side==qf_put.and.r<=0.and.r<=q)
        if (r<0.and..not.european) then
            a%status=ju_negative_rate
            return
        end if
        if (a%sd==0) then
            a%status=qf_ok
            a%branch=ju_deterministic
            return
        end if
        if (european) then
            a%status=qf_ok
            a%branch=ju_european
            return
        end if
        var=a%sd*a%sd
        if (var<epsilon(1._dp)) then
            a%status=ju_small_variance
            return
        end if
        ! Use the normalized BAW boundary but not its continuation premium.
        attempt=.true.
        boundary=baw_price(side,1._dp,1._dp,t,r,q,vol)
        a%iterations=boundary%iterations
        a%status=qf_no_convergence
        if (boundary%status/=qf_ok.or..not.ieee_is_finite(boundary%critical_spot)) return
        a%seed=boundary%critical_spot
        alpha=2*rt/var
        beta=2*(rt-qt)/var
        if (abs(1-a%df)<=1000*epsilon(1._dp)) then
            alpha_h=2/var
        else
            alpha_h=alpha/(1-a%df)
        end if
        d=sqrt((beta-1)**2+4*alpha_h)
        a%lambda=(1-beta+side*d)/2
        if (side*(1-beta)<0) a%lambda=2*alpha_h/(side*d-(1-beta))
        alpha_dlambda=-side*alpha_h**2/d
        f=a%seed*a%carry
        ev=black_price(side,f,1._dp,a%df,a%sd)
        a%premium=side*(a%seed-1)-ev
        if (a%premium<=64*epsilon(1._dp)*max(1._dp,abs(ev),a%seed)) return
        d1=log(f)/a%sd+a%sd/2
        d2=d1-a%sd
        alpha_ev_h=f*(ip*exp(-d1**2/2)/a%sd-2*side*qt*cdf(side*d1)/var)+side*alpha*cdf(side*d2)
        ! 2*lambda+beta-1 is exactly side*d; use it without cancellation.
        d=side*d
        a%b=a%df*alpha_dlambda/(2*d)
        a%c=-a%df/d*(alpha_ev_h/a%premium+alpha_h+alpha_dlambda/d)
        a%status=qf_ok
        a%branch=ju_continue
    end subroutine

    pure elemental function evaluate(side,s,k,t,r,q,a) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(ju_setup), intent(in) :: a
        type(ju_zhong_result) :: out
        real(dp) :: d1,ell,den,p,base,g,z,intrinsic,gamma_term,ratio
        out=blank()
        out%status=a%status
        out%branch=a%branch
        out%iterations=a%iterations
        intrinsic=max(0._dp,side*(s-k))
        if (a%status==qf_expired) then
            out%price=intrinsic
            if (s/=k) then
                out%delta=merge(real(side,dp),0._dp,intrinsic>0)
                out%gamma=0
            end if
            return
        end if
        if (a%status/=qf_ok) return
        if (a%branch==ju_deterministic) then
            out%price=cash_boundary(side,s,k,r,q,.true.,t,no_events,no_events)
            return ! At vol=0, report price only.
        end if
        ratio=s/k
        if (a%branch==ju_continue) then
            out%critical_spot=a%seed*k
            if (side*(ratio-a%seed)>=0) then
                out%price=intrinsic
                out%delta=side
                out%gamma=0
                out%branch=ju_exercise
                return
            end if
        end if
        base=black_price(side,s*a%carry,k,a%df,a%sd)
        if (.not.ieee_is_finite(base)) then
            out%status=qf_invalid
            return
        end if
        out%price=base
        if (a%sd<1.e-100_dp) return ! European price only at near-zero variance.
        d1=log(ratio*a%carry)/a%sd+a%sd/2
        if (a%branch==ju_european) then
            out%price=base
            out%delta=side*a%dq*cdf(side*d1)
            out%gamma=a%dq*ip*exp(-d1*d1/2)/(s*a%sd)
            return
        end if
        out%status=qf_no_convergence
        out%price=ieee_value(0._dp,ieee_quiet_nan)
        ell=log(ratio)-log(a%seed)
        den=1-ell*(a%b*ell+a%c)
        if (den<=sqrt(epsilon(1._dp)).or..not.ieee_is_finite(den)) return
        p=k*a%premium*exp(min(0._dp,a%lambda*ell))/den
        if (base+p<intrinsic) then
            out%price=intrinsic
            out%delta=side
            out%gamma=0
            out%branch=ju_exercise
        else
            z=(2*a%b*ell+a%c)/den
            g=a%lambda+z
            gamma_term=g*(g-1)+2*a%b/den+z*z
            out%price=base+p
            out%delta=side*a%dq*cdf(side*d1)+(p/s)*g
            out%gamma=(a%dq*ip*exp(-d1*d1/2)/a%sd+(p/s)*gamma_term)/s
        end if
        out%status=qf_ok
    end function

    pure function ju_zhong_status_name(code) result(name)
        integer, intent(in) :: code
        character(:), allocatable :: name
        select case(code)
        case(ju_negative_rate)
            name='negative_rate_early_exercise_unsupported'
        case(ju_small_variance)
            name='variance_too_small'
        case default
            name=status_name(code)
        end select
    end function
end module

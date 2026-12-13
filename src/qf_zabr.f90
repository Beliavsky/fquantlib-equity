! Short-maturity ZABR adapted from QuantLib v1.44 ql/termstructures/volatility/zabr.cpp.
! Copyright (C) 2014 Peter Caspers; copyright (C) 2026 Aaditya Panikath.
! See licenses/quantlib-zabr.txt.
module qf_zabr
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_expired,black_price
    use qf_bachelier, only: normal_result,normal_price
    implicit none
    private
    integer, parameter, public :: zabr_normal=1,zabr_lognormal=2
    type, public :: zabr_parameters
        real(dp) :: alpha,beta,nu,rho,gamma
    end type
    type, public :: zabr_result
        real(dp) :: normal_vol,lognormal_vol,distance
        integer :: status
    end type
    type, public :: zabr_price_result
        real(dp) :: price
        type(zabr_result) :: smile
        integer :: status
    end type
    public :: zabr_short_smile,zabr_european_price,zabr_local_normal_vol
contains
    pure elemental real(dp) function exprel(x) result(y)
        real(dp), intent(in) :: x
        if (abs(x)<1.e-3_dp) then
            y=1+x*(.5_dp+x*(1._dp/6+x*(1._dp/24+x*(1._dp/120+x/720))))
        else
            y=(exp(x)-1)/x
        end if
    end function

    pure elemental real(dp) function logratio(f,k) result(l)
        real(dp), intent(in) :: f,k
        real(dp) :: h
        h=(f-k)/k
        if (abs(h)<1.e-3_dp) then
            l=h*(1+h*(-.5_dp+h*(1._dp/3+h*(-.25_dp+h*(.2_dp-h/6)))))
        else
            l=log(f/k)
        end if
    end function

    pure elemental function zabr_short_smile(f,k,m) result(vols)
        real(dp), intent(in) :: f,k
        type(zabr_parameters), intent(in) :: m
        type(zabr_result) :: vols
        real(dp) :: nan,s,c,y,z,u,xy,atm,ell,rho2
        logical :: ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        vols=zabr_result(nan,nan,nan,qf_invalid)
        if (.not. all(ieee_is_finite([f,k,m%alpha,m%beta,m%nu,m%rho,m%gamma]))) return
        if (min(f,k)<1.e-30_dp .or. max(f,k)>1.e30_dp) return
        if (m%alpha<1.e-40_dp .or. m%alpha>1.e40_dp .or. m%beta<0 .or. m%beta>1) return
        if (m%nu<0 .or. m%nu>20 .or. abs(m%rho)>1-1.e-8_dp .or. m%gamma<0 .or. m%gamma>4) return
        ell=logratio(f,k)
        if (abs(ell)>8) return
        atm=m%alpha*f**(m%beta-1)
        if (atm<1.e-6_dp .or. atm>10._dp) return
        c=exprel((m%beta-1)*ell)
        y=ell*c/atm
        z=m%nu*y
        if (abs(z)>1000) then
            vols%status=qf_no_convergence
            return
        end if
        rho2=(1-m%rho)*(1+m%rho)
        if (m%nu==0) then
            xy=1
        else if (m%gamma==1) then
            if (abs(z)<1.e-4_dp) then
                xy=1+z*(m%rho/2+z*(3*m%rho*m%rho-1)/6)
            else
                s=sqrt(rho2)
                xy=(asinh((z-m%rho)/s)-asinh(-m%rho/s))/z
            end if
        else if (abs(z)<1.e-6_dp) then
            xy=1+.5_dp*m%rho*z
        else
            call solve(z,m%rho,m%gamma,u,ok)
            if (.not. ok) then
                vols%status=qf_no_convergence
                return
            end if
            xy=u/z
        end if
        if (xy<=0) then
            vols%status=qf_no_convergence
            return
        end if
        vols%lognormal_vol=atm/(c*xy)
        vols%normal_vol=f*exprel(-ell)*vols%lognormal_vol
        vols%distance=y*xy
        vols%status=qf_ok
    end function

    pure elemental real(dp) function zabr_local_normal_vol(f,k,m) result(value)
        ! QuantLib 1.44 ZabrModel::localVolatilityHelper. This is a
        ! diffusion coefficient in price units, not a Black volatility.
        real(dp), intent(in) :: f,k
        type(zabr_parameters), intent(in) :: m
        real(dp) :: atm,ell,z,u,slope,scale
        logical :: ok
        value=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([f,k,m%alpha,m%beta,m%nu,m%rho,m%gamma]))) return
        if (min(f,k)<1.e-30_dp.or.max(f,k)>1.e30_dp) return
        if (m%alpha<1.e-40_dp.or.m%alpha>1.e40_dp.or.m%beta<0.or.m%beta>1) return
        if (m%nu<0.or.m%nu>20.or.abs(m%rho)>1-1.e-8_dp.or.m%gamma<0.or.m%gamma>4) return
        atm=m%alpha*f**(m%beta-1)
        if (atm<1.e-6_dp.or.atm>10) return
        ell=logratio(f,k)
        if (abs(ell)>32) return
        z=m%nu*ell*exprel((m%beta-1)*ell)/atm
        if (abs(z)>1000) return
        scale=f*atm*(k/f)**m%beta
        if (m%gamma==1) then
            value=scale*sqrt((z-m%rho)**2+(1-m%rho)*(1+m%rho))
        else if (abs(z)<=1.e-11_dp) then
            value=scale*(1-m%rho*z)
        else
            call solve(z,m%rho,m%gamma,u,ok)
            if (.not.ok) return
            call rhs(z,u,m%rho,m%gamma,slope,ok)
            if (.not.ok.or.slope<1.e-12_dp) return
            value=scale/slope
        end if
    end function zabr_local_normal_vol

    pure elemental function zabr_european_price(side,f,k,t,df,m,mode) result(out)
        integer, intent(in) :: side,mode
        real(dp), intent(in) :: f,k,t,df
        type(zabr_parameters), intent(in) :: m
        type(zabr_price_result) :: out
        type(normal_result) :: g
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=zabr_price_result(nan,zabr_result(nan,nan,nan,qf_invalid),qf_invalid)
        if (side/=qf_call .and. side/=qf_put) return
        if (mode/=zabr_normal .and. mode/=zabr_lognormal) return
        if (.not. all(ieee_is_finite([t,df]))) return
        if ((t/=0 .and. t<1.e-24_dp) .or. t>30 .or. df<1.e-40_dp .or. df>1.e40_dp) return
        out%smile=zabr_short_smile(f,k,m)
        out%status=out%smile%status
        if (out%status/=qf_ok) return
        if (t==0) then
            out%price=df*max(0._dp,side*(f-k))
            out%status=qf_expired
        else if (mode==zabr_normal) then
            g=normal_price(side,f,k,t,df,out%smile%normal_vol)
            out%price=g%price
            out%status=g%status
        else
            out%price=black_price(side,f,k,df,out%smile%lognormal_vol*sqrt(t))
            if (.not. ieee_is_finite(out%price)) out%status=qf_invalid
        end if
    end function

    ! Normalize the state and the independent variable by standardized nu.
    ! The resulting ODE is invariant to units of the forward and alpha.
    pure subroutine rhs(z,u,rho,gamma,du,ok)
        real(dp), intent(in) :: z,u,rho,gamma
        logical, intent(inout) :: ok
        real(dp), intent(out) :: du
        real(dp) :: a,b,d,w,c,rho2
        du=0
        if (.not. ok) return
        rho2=(1-rho)*(1+rho)
        a=(gamma-2)*z+rho
        b=(1-gamma)*u
        w=a*a+rho2
        d=w-rho2*b*b
        if (d<=0) then
            ok=.false.
            return
        end if
        c=a*b
        if (c>0) then
            du=(1-b*b)/(sqrt(d)+c)
        else
            du=(sqrt(d)-c)/w
        end if
        if (du<=0) ok=.false.
    end subroutine

    pure subroutine rk4(z,y,h,rho,gamma,y1,ok)
        real(dp), intent(in) :: z,y,h,rho,gamma
        real(dp), intent(out) :: y1
        logical, intent(inout) :: ok
        real(dp) :: k1,k2,k3,k4
        call rhs(z,y,rho,gamma,k1,ok)
        call rhs(z+h/2,y+h*k1/2,rho,gamma,k2,ok)
        call rhs(z+h/2,y+h*k2/2,rho,gamma,k3,ok)
        call rhs(z+h,y+h*k3,rho,gamma,k4,ok)
        y1=y+h*(k1+2*k2+2*k3+k4)/6
    end subroutine

    pure subroutine solve(zend,rho,gamma,y,ok)
        real(dp), intent(in) :: zend,rho,gamma
        real(dp), intent(out) :: y
        logical, intent(out) :: ok
        real(dp), parameter :: tol=2.e-12_dp
        real(dp) :: z,h,b,c,d,err,scale,fac
        integer :: i
        y=0
        z=0
        ok=.false.
        h=sign(min(.05_dp,abs(zend)),zend)
        do i=1,20000
            if (abs(h)>abs(zend-z)) h=zend-z
            if (z+h==z) return
            ok=.true.
            call rk4(z,y,h,rho,gamma,b,ok)
            call rk4(z,y,h/2,rho,gamma,c,ok)
            call rk4(z+h/2,c,h/2,rho,gamma,d,ok)
            if (.not. ok) then
                h=h/2
                if (abs(h)<=64*epsilon(h)*abs(zend)) return
                cycle
            end if
            err=abs(d-b)/15
            scale=tol*max(abs(d),1.e-6_dp)
            if (err<=scale) then
                y=d+(d-b)/15
                z=z+h
                if (abs(z-zend)<=8*epsilon(z)*abs(zend)) return
            end if
            fac=2
            if (err>0) fac=max(.2_dp,min(2._dp,.9_dp*(scale/err)**.2_dp))
            h=h*fac
            if (abs(h)<=64*epsilon(h)*abs(zend)) exit
        end do
        ok=.false.
    end subroutine
end module qf_zabr

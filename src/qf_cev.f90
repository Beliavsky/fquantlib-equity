! European payoff formulas adapted from QuantLib v1.41, analyticcevengine.cpp.
! Copyright (C) 2018 Klaus Spanderen. See licenses/quantlib-cev.txt.
! The probability routines below are independent Fortran implementations.
module qf_cev
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_ill_conditioned,black_price
    use qf_gamma_probability, only: gamma_pair
    implicit none
    private
    real(dp), parameter :: max_mu=1.e7_dp, max_shape=1.e7_dp
    type, public :: cev_result
        real(dp) :: price=0, mass_at_zero=0
        integer :: status=qf_invalid
    end type
    public :: cev_european,cev_spot_european,poisson_gamma
contains
    pure elemental function cev_european(side,f0,k,t,alpha,beta,discount) result(out)
        ! Driftless state: dF = alpha * F**beta dW. Discount separately.
        integer, intent(in) :: side
        real(dp), intent(in) :: f0,k,t,alpha,beta,discount
        type(cev_result) :: out
        real(dp) :: x,y,b,df,pa,qa,pb,qb,g,loss,lp,lk,w,mean_fraction
        out%price=ieee_value(0._dp,ieee_quiet_nan)
        out%mass_at_zero=out%price
        if (.not. all(ieee_is_finite([f0,k,t,alpha,beta,discount]))) return
        if (side/=qf_call .and. side/=qf_put) return
        if (min(f0,k,t,alpha)<0 .or. max(f0,k,t,alpha)>1.e90_dp) return
        if (beta<0 .or. beta>2 .or. discount<1.e-90_dp .or. discount>1.e90_dp) return
        if (f0==0 .or. t==0 .or. alpha==0) then
            out=cev_result(discount*max(0._dp,side*(f0-k)),merge(1._dp,0._dp,f0==0),qf_ok)
            return
        end if
        if (beta==1) then
            w=alpha*sqrt(t)
            if (k==0) then
                out=cev_result(merge(discount*f0,0._dp,side==qf_call),0._dp,qf_ok)
            else if (min(f0,k)>=1.e-100_dp .and. w<=32) then
                out=cev_result(black_price(side,f0,k,discount,w),0._dp,qf_ok)
            else
                out%status=qf_ill_conditioned
            end if
            return
        end if
        ! Work with the Poisson mean, half the transformed squared-Bessel state.
        out%status=qf_ill_conditioned
        b=1-beta
        df=abs(.5_dp/b)
        if (df>max_shape) return
        lp=2*(b*log(f0)-log(alpha)-log(abs(b)))-log(t)-log(2._dp)
        if (lp>log(max_mu)) return
        x=exp(lp)
        y=0
        if (k>0) then
            lk=2*(b*log(k)-log(alpha)-log(abs(b)))-log(t)-log(2._dp)
            if (lk>log(max_mu)) return
            y=exp(lk)
        end if
        call gamma_pair(df,x,g,loss)
        if (beta<1) then
            mean_fraction=1
            out%mass_at_zero=loss
        else
            mean_fraction=g
            out%mass_at_zero=0
        end if
        if (k==0) then
            out%price=merge(discount*f0*mean_fraction,0._dp,side==qf_call)
        else if (beta<1) then
            call poisson_gamma(1+df,x,y,pa,qa)
            call poisson_gamma(df,y,x,pb,qb)
            if (side==qf_call) then
                out%price=discount*max(0._dp,f0*qa-k*pb)
            else
                out%price=discount*max(0._dp,k*qb-f0*pa)
            end if
        else
            call poisson_gamma(df,y,x,pa,qa)
            call poisson_gamma(1+df,x,y,pb,qb)
            if (side==qf_call) then
                if (pa>.5_dp) g=qa-loss
                if (pa<=.5_dp) g=g-pa
                out%price=discount*max(0._dp,f0*g-k*pb)
            else
                out%price=discount*max(0._dp,k*qb-f0*pa)
            end if
        end if
        out%status=qf_ok
    end function cev_european

    pure elemental function cev_spot_european(side,s,k,t,alpha,beta,r,q) result(out)
        ! Deterministic change of scale and diffusion time for spot carry.
        ! This convenience API is a qf-equity extension, not a QuantLib port.
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,alpha,beta,r,q
        type(cev_result) :: out
        real(dp) :: carry,z,tau,a,df
        out%price=ieee_value(0._dp,ieee_quiet_nan)
        out%mass_at_zero=out%price
        if (.not. all(ieee_is_finite([s,k,t,alpha,beta,r,q]))) return
        if (t<0 .or. t>100 .or. min(s,k,alpha)<0 .or. max(s,k,alpha)>1.e60_dp) return
        if (max(abs(r),abs(q))>10 .or. beta<0 .or. beta>2) return
        carry=(r-q)*t
        z=2*(beta-1)*carry
        if (max(abs(carry),abs(z),abs(q*t))>60) return
        if (abs(z)<1.e-3_dp) then
            a=1+z*(.5_dp+z*(1._dp/6+z*(1._dp/24+z*(1._dp/120+z/720))))
        else
            a=(exp(z)-1)/z
        end if
        tau=t*a
        df=exp(-q*t)
        out=cev_european(side,s,k*exp(-carry),tau,alpha,beta,df)
    end function cev_spot_european

    pure subroutine poisson_gamma(a,mu,x,p,q)
        ! Center at the Poisson mode, avoiding exp(-mu) underflow. Sum both
        ! gamma tails, using shape recurrences with periodic direct reseeding.
        real(dp), intent(in) :: a,mu,x
        real(dp), intent(out) :: p,q
        integer :: n,rad,j,dir,jlo,jhi
        real(dp) :: p0,q0,u0,pp,qq,u,weight,sw,anchor,sh,pnext,qnext
        if (x<=0 .or. mu==0) then
            call gamma_pair(a,x,p,q)
            return
        end if
        n=int(mu)
        rad=ceiling(14*sqrt(mu+1))+40
        jlo=max(0,n-rad)
        jhi=n+rad
        call gamma_pair(a+n,x,p0,q0,u0)
        p=p0
        q=q0
        sw=1
        do dir=-1,1,2
            pp=p0
            qq=q0
            u=u0
            sh=a+n
            weight=1
            anchor=merge(qq,pp,dir<0)
            j=n
            do
                if (dir<0) then
                    if (j==jlo) exit
                    weight=weight*(j/mu)
                    j=j-1
                    if (x>=1.e-90_dp) u=u*(sh/x)
                    pnext=pp+u
                    qnext=qq-u
                else
                    if (j==jhi) exit
                    j=j+1
                    weight=weight*(mu/j)
                    pnext=pp-u
                    qnext=qq+u
                    u=u*x/(sh+1)
                end if
                if (weight==0) exit
                sh=a+j
                if (x<1.e-90_dp .or. mod(abs(j-n),128)==0 .or. merge(qnext,pnext,dir<0)<1.e-4_dp*anchor) then
                    call gamma_pair(sh,x,pp,qq,u)
                    anchor=merge(qq,pp,dir<0)
                else
                    pp=min(1._dp,max(0._dp,pnext))
                    qq=min(1._dp,max(0._dp,qnext))
                end if
                p=p+weight*pp
                q=q+weight*qq
                sw=sw+weight
            end do
        end do
        p=min(1._dp,p/sw)
        q=min(1._dp,q/sw)
    end subroutine poisson_gamma
end module qf_cev

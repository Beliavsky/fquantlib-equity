! Pricing and QD+ seed adapted from QuantLib v1.41.
! Copyright (C) 2022 Klaus Spanderen. See licenses/quantlib-qdfp.txt.
module qf_qdfp
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,black_price,status_name
    use qf_cash, only: cash_boundary
    implicit none
    private
    public :: qdfp_price,qdfp_strip,qdfp_result,qdfp_status_name,qdfp_branch_name
    integer, parameter, public :: qdfp_domain = 62
    integer, parameter, public :: qdfp_european=1,qdfp_fixed_point=2,qdfp_deterministic=3
    real(dp), parameter :: pi=acos(-1._dp),isq2=1/sqrt(2._dp),npdf=1/sqrt(2*pi)
    real(dp), parameter :: no_events(0)=[real(dp)::]
    type :: qdfp_result
        real(dp) :: price,raw_price,exercise_boundary
        integer :: status,branch
    end type
    ! Fourteen Chebyshev-Lobatto nodes and scaled barycentric weights.
    ! gx/gw are the 25-point Gauss-Legendre rule on [-1,1].
    real(dp), parameter :: znode(14) = [ &
        -1.00000000000000000e+00_dp,-9.70941817426052012e-01_dp,-8.85456025653209911e-01_dp, &
        -7.48510748171101081e-01_dp,-5.68064746731155923e-01_dp,-3.54604887042535566e-01_dp, &
        -1.20536680255323006e-01_dp,1.20536680255322881e-01_dp,3.54604887042535455e-01_dp, &
        5.68064746731155701e-01_dp,7.48510748171101192e-01_dp,8.85456025653209577e-01_dp, &
        9.70941817426052012e-01_dp,1.00000000000000000e+00_dp ]
    real(dp), parameter :: bw(14) = [ &
        5.00000000000000000e-01_dp,-1.00000000000000000e+00_dp,1.00000000000000000e+00_dp, &
        -1.00000000000000000e+00_dp,1.00000000000000000e+00_dp,-1.00000000000000000e+00_dp, &
        1.00000000000000000e+00_dp,-1.00000000000000000e+00_dp,1.00000000000000000e+00_dp, &
        -1.00000000000000000e+00_dp,1.00000000000000000e+00_dp,-1.00000000000000000e+00_dp, &
        1.00000000000000000e+00_dp,-5.00000000000000000e-01_dp ]
    real(dp), parameter :: gx(25) = [ &
        -9.95556969790498125e-01_dp,-9.76663921459517526e-01_dp,-9.42974571228974323e-01_dp, &
        -8.94991997878275436e-01_dp,-8.33442628760833970e-01_dp,-7.59259263037357579e-01_dp, &
        -6.73566368473468402e-01_dp,-5.77662930241222949e-01_dp,-4.73002731445714975e-01_dp, &
        -3.61172305809387861e-01_dp,-2.43866883720988414e-01_dp,-1.22864692610710396e-01_dp, &
        0.00000000000000000e+00_dp,1.22864692610710396e-01_dp,2.43866883720988414e-01_dp, &
        3.61172305809387861e-01_dp,4.73002731445714975e-01_dp,5.77662930241222949e-01_dp, &
        6.73566368473468402e-01_dp,7.59259263037357579e-01_dp,8.33442628760833970e-01_dp, &
        8.94991997878275436e-01_dp,9.42974571228974323e-01_dp,9.76663921459517526e-01_dp, &
        9.95556969790498125e-01_dp ]
    real(dp), parameter :: gw(25) = [ &
        1.13937985010253151e-02_dp,2.63549866150316857e-02_dp,4.09391567013062674e-02_dp, &
        5.49046959758352562e-02_dp,6.80383338123571463e-02_dp,8.01407003350012304e-02_dp, &
        9.10282619829635847e-02_dp,1.00535949067050850e-01_dp,1.08519624474263790e-01_dp, &
        1.14858259145711863e-01_dp,1.19455763535785034e-01_dp,1.22242442990310202e-01_dp, &
        1.23176053726715598e-01_dp,1.22242442990310202e-01_dp,1.19455763535785034e-01_dp, &
        1.14858259145711863e-01_dp,1.08519624474263790e-01_dp,1.00535949067050850e-01_dp, &
        9.10282619829635847e-02_dp,8.01407003350012304e-02_dp,6.80383338123571463e-02_dp, &
        5.49046959758352562e-02_dp,4.09391567013062674e-02_dp,2.63549866150316857e-02_dp, &
        1.13937985010253151e-02_dp ]
contains
    pure elemental function qdfp_price(side,s,k,t,r,q,vol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,vol
        type(qdfp_result) :: out
        real(dp) :: u,scale,rp,qp,xmax,b(14),base,addon
        logical :: ready,ok

        call prepare_option(side,s,k,t,r,q,vol,out,u,scale,rp,qp,xmax,base,ready)
        if (.not. ready) return
        call solve_boundary(u,scale,t,rp,qp,vol,xmax,b,ok)
        if (.not. ok) return
        call integrate_premium(u,t,rp,qp,vol,xmax,b,addon,ok)
        if (.not. ok) return
        call finish_price(side,s,k,scale,xmax,b,base,addon,out)
    end function

    ! Flat-input strip. The normalized boundary depends on the rates and
    ! maturity, not on the spot/strike ratio. Slots have independent
    ! status and are not filtered or sorted.
    pure function qdfp_strip(side,s,strikes,t,r,q,vol) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,strikes(:),t,r,q,vol
        type(qdfp_result) :: out(size(strikes))
        real(dp) :: b(14,2),u,scale,rp,qp,xmax,base,addon,nan
        logical :: tried(2),usable(2),ready,ok
        integer :: i,slot

        if (size(side)/=size(strikes)) then
            nan=ieee_value(0._dp,ieee_quiet_nan)
            out=qdfp_result(nan,nan,nan,qf_invalid,0)
            return
        end if
        tried=.false.
        usable=.false.
        do i=1,size(strikes)
            call prepare_option(side(i),s,strikes(i),t,r,q,vol,out(i),u,scale,rp,qp,xmax,base,ready)
            if (.not. ready) cycle
            slot=merge(1,2,side(i)==qf_put .or. rp==qp)
            if (.not. tried(slot)) then
                ! Anchor the seed search to fixed normalized inputs so it
                ! does not depend on the first strike or price level.
                call solve_boundary(1._dp,100._dp,t,rp,qp,vol,xmax,b(:,slot),usable(slot))
                tried(slot)=.true.
            end if
            ok=.false.
            if (usable(slot)) then
                call integrate_premium(u,t,rp,qp,vol,xmax,b(:,slot),addon,ok)
            end if
            if (ok) then
                call finish_price(side(i),s,strikes(i),scale,xmax,b(:,slot),base,addon,out(i))
            else
                ! Numerical failure of the shared path need not defeat
                ! an otherwise priceable individual contract.
                out(i)=qdfp_price(side(i),s,strikes(i),t,r,q,vol)
            end if
        end do
    end function qdfp_strip

    pure subroutine prepare_option(side,s,k,t,r,q,vol,out,u,scale,rp,qp,xmax,base,ready)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,vol
        type(qdfp_result), intent(out) :: out
        real(dp), intent(out) :: u,scale,rp,qp,xmax,base
        logical, intent(out) :: ready
        real(dp) :: nan,sd
        ready=.false.
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=qdfp_result(nan,nan,nan,qf_invalid,0)
        if (side/=qf_put .and. side/=qf_call) return
        if (.not. all(ieee_is_finite([s,k,t,r,q,vol]))) return
        if (min(s,k)<=0 .or. min(t,vol)<0) return
        out%status=qdfp_domain
        if (min(s,k)<1.e-100_dp .or. max(s,k)>1.e100_dp) return
        if (t>100 .or. vol>5 .or. min(r,q)<0 .or. max(r,q)>5) return
        if (max(r,q)*t>30) return
        if (t==0 .or. vol==0) then
            base=cash_boundary(side,s,k,r,q,.true.,t,no_events,no_events)
            out=qdfp_result(base,base,nan,qf_ok,qdfp_deterministic)
            return
        end if
        ! Put-call symmetry: swap spot/strike and rates for a call.
        u=s/k; scale=k; rp=r; qp=q
        if (side==qf_call) then
            u=k/s; scale=s; rp=q; qp=r
        end if
        sd=vol*sqrt(t)
        if (sd<1.e-7_dp .or. sd>10 .or. min(u,1/u)<1.e-8_dp) return
        base=black_price(qf_put,u*exp((rp-qp)*t),1._dp,exp(-rp*t),sd)
        if (rp==0) then
            out=qdfp_result(scale*base,scale*base,nan,qf_ok,qdfp_european)
            return
        end if
        xmax=1
        if (qp>rp) xmax=rp/qp
        if (xmax<1.e-12_dp) return
        out%status=qf_no_convergence
        ready=.true.
    end subroutine

    pure subroutine solve_boundary(u,scale,t,rp,qp,vol,xmax,b,ok)
        real(dp), intent(in) :: u,scale,t,rp,qp,vol,xmax
        real(dp), intent(out) :: b(14)
        logical, intent(out) :: ok
        logical :: valid,form_a
        real(dp) :: tau,seed,yn(14),here,fv,fd
        integer :: j,it
        ok=.false.
        form_a=abs(rp-qp)<.001_dp
        b(1)=0
        do j=2,size(b)
            tau=.25_dp*t*(1+znode(j))**2
            if (tau<epsilon(1._dp)) then
                seed=xmax
            else
                call qd_seed(u,tau,rp,qp,vol,xmax,scale,seed,valid)
                if (.not. valid) return
            end if
            b(j)=log(seed/xmax)**2
        end do
        yn(1)=0
        do it=1,5
            do j=2,size(b)
                tau=.25_dp*t*(1+znode(j))**2
                here=xmax*exp(-sqrt(max(0._dp,b(j))))
                call fixed_equation(tau,here,t,rp,qp,vol,xmax,b,form_a,fv,fd,valid)
                if (.not. valid) return
                if (it==1 .and. tau>=epsilon(1._dp)) then
                    if (abs(fd-1)<1.e-12_dp) return
                    fv=here-(fv-here)/(fd-1)
                end if
                if (fv<=tiny(fv) .or. .not. ieee_is_finite(fv)) return
                yn(j)=log(fv/xmax)**2
            end do
            b=yn
        end do
        ok=.true.
    end subroutine

    pure subroutine finish_price(side,s,k,scale,xmax,b,base,addon,out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,scale,xmax,b(14),base,addon
        type(qdfp_result), intent(out) :: out
        real(dp) :: critical
        critical=xmax*exp(-sqrt(max(0._dp,b(size(b)))))
        ! In put coordinates the call's current spot is in the transformed strike.
        if (side==qf_call) critical=(k/s)/critical
        critical=critical*scale
        out%raw_price=scale*(base+max(0._dp,addon))
        out%price=max(out%raw_price,side*(s-k))
        out%exercise_boundary=critical
        out%status=qf_ok
        out%branch=qdfp_fixed_point
    end subroutine

    pure elemental real(dp) function cdf(x)
        real(dp), intent(in) :: x
        cdf=.5_dp*erfc(-x*isq2)
    end function

    pure elemental real(dp) function pdf(x)
        real(dp), intent(in) :: x
        pdf=npdf*exp(-.5_dp*x*x)
    end function

    pure subroutine qd_seed(spot,t,r,q,v,xmax,scale,x,ok)
        real(dp), intent(in) :: spot,t,r,q,v,xmax,scale
        real(dp), intent(out) :: x
        logical, intent(out) :: ok
        real(dp) :: vr,sd,dr,dq,ddr,om,root,lam,lp,a,b,xmin,old,step,f,fp,fpp,lo,hi,fl,fh,tol,denom
        integer :: i
        vr=v*v; sd=v*sqrt(t); dr=exp(-r*t); dq=exp(-q*t)
        if (abs(r*t)>1.e-5_dp) then
            ddr=r/(1-dr)
        else
            ddr=1/(t*(1-.5_dp*r*t*(1-r*t/3)))
        end if
        om=2*(r-q)/vr
        root=sqrt((om-1)**2+8*ddr/vr)
        lam=.5_dp*(-(om-1)-root)
        lp=2*ddr*ddr/(vr*root)
        a=-2*dr/(vr*root)
        b=a*(ddr-lp/root)-lam
        xmin=1.e4_dp*epsilon(1._dp)*min(.5_dp*(1+spot),xmax)
        tol=max(4*epsilon(1._dp),min(1.e-9_dp,5.e-9_dp/scale))
        x=xmax
        ok=.true.
        do i=1,10
            call seed_eval(x,t,r,q,vr,sd,dr,dq,lam,a,b,f,fp,fpp)
            if (abs(fp)<1.e-14_dp) exit
            denom=1-.5_dp*f*fpp/(fp*fp)
            if (abs(denom)<1.e-12_dp) exit
            step=f/fp/denom
            old=x
            x=max(xmin,x-step)
            if (abs(x-old)<tol) return
            if (x>1.e6_dp) exit
        end do
        ! Bounded bracket fallback to the same QD+ root.
        lo=xmin; hi=max(.5_dp*(xmax+spot),xmax)
        call seed_eval(lo,t,r,q,vr,sd,dr,dq,lam,a,b,fl,fp,fpp)
        ok=.false.
        do i=1,20
            call seed_eval(hi,t,r,q,vr,sd,dr,dq,lam,a,b,fh,fp,fpp)
            if (sign(1._dp,fl)/=sign(1._dp,fh)) exit
            hi=2*hi
        end do
        if (i>20) return
        do i=1,100
            x=.5_dp*(lo+hi)
            call seed_eval(x,t,r,q,vr,sd,dr,dq,lam,a,b,f,fp,fpp)
            if (hi-lo<=2*tol .or. f==0) then
                ok=.true.
                return
            end if
            if (sign(1._dp,f)==sign(1._dp,fl)) then
                lo=x
            else
                hi=x
            end if
        end do
    end subroutine

    pure subroutine seed_eval(s,t,r,q,vr,sd,dr,dq,lambda,alpha,beta,f,fp,fpp)
        real(dp), intent(in) :: s,t,r,q,vr,sd,dr,dq,lambda,alpha,beta
        real(dp), intent(out) :: f,fp,fpp
        real(dp) :: d1,d2,p1,p2,g,eur,theta,charm,gamma,colour,z
        d1=(log(s)+(r-q)*t)/sd+.5_dp*sd
        d2=d1-sd
        p1=cdf(-d1); p2=cdf(-d2); g=pdf(d1)
        eur=dr*p2-s*dq*p1
        theta=r*dr*p2-q*s*dq*p1-vr*s/(2*sd)*dq*g
        z=1-dq*p1
        f=z*s+alpha*theta/dr-beta*(1-s-eur)
        charm=-dq*(g*((r-q)/sd-d2/(2*t))+q*p1)
        fp=z+dq*g/sd+beta*z+alpha/dr*charm
        gamma=g*dq/(sd*s)
        colour=gamma*(q+(r-q)*d1/sd+(1-d1*d2)/(2*t))
        fpp=dq*(g/(s*sd)-g*d1/(s*sd*sd))+beta*gamma+alpha/dr*colour
    end subroutine

    pure real(dp) function boundary(tau,t,xmax,b) result(val)
        real(dp), intent(in) :: tau,t,xmax,b(14)
        real(dp) :: z,d,w,den,num
        integer :: i
        z=2*sqrt(abs(tau)/t)-1
        den=0; num=0
        do i=1,size(b)
            d=z-znode(i)
            if (abs(d)<=epsilon(1._dp)) then
                val=xmax*exp(-sqrt(max(0._dp,b(i))))
                return
            end if
            w=bw(i)/d
            den=den+w; num=num+w*b(i)
        end do
        val=xmax*exp(-sqrt(max(0._dp,num/den)))
    end function

    pure subroutine fixed_equation(tau,s,t,r,q,vol,xmax,b,form_a,fval,der,ok)
        real(dp), intent(in) :: tau,s,t,r,q,vol,xmax,b(14)
        logical, intent(in) :: form_a
        real(dp), intent(out) :: fval,der
        logical, intent(out) :: ok
        real(dp) :: nn,dd,nd,ddd,d1,d2,sd,delta,m,u,b0,ni,di,stv,alpha,g1,g2
        integer :: i
        fval=0; der=0; ok=.false.
        if (tau<epsilon(1._dp)**2) then
            fval=xmax
            ok=.true.
            return
        end if
        sd=vol*sqrt(tau)
        ni=0; di=0; stv=sqrt(tau)/vol
        do i=1,size(gx)
            if (form_a) then
                m=.25_dp*tau*(1+gx(i))**2
                u=tau-m
            else
                u=.5_dp*tau*(gx(i)+1)
                m=tau-u
            end if
            b0=boundary(u,t,xmax,b)
            if (b0<=tiny(b0)) return
            delta=vol*sqrt(m)
            d1=(log(s/b0)+(r-q)*m)/delta+.5_dp*delta
            d2=d1-delta
            if (form_a) then
                di=di+gw(i)*exp(q*u)*(.5_dp*tau*(gx(i)+1)*cdf(d1)+stv*pdf(d1))
                ni=ni+gw(i)*stv*exp(r*u)*pdf(d2)
            else
                di=di+gw(i)*exp(q*u)*cdf(d1)
                ni=ni+gw(i)*exp(r*u)*cdf(d2)
            end if
        end do
        d1=(log(s)+(r-q)*tau)/sd+.5_dp*sd
        d2=d1-sd
        g1=pdf(d1)/sd; g2=pdf(d2)/sd
        nd=g2/s; ddd=g1/s
        if (form_a) then
            nn=g2+r*ni
            dd=g1+cdf(d1)+q*di
            nd=-nd*d2/sd
            ddd=ddd*(1-d1/sd)
        else
            nn=cdf(d2)+r*.5_dp*tau*ni
            dd=cdf(d1)+q*.5_dp*tau*di
        end if
        if (dd<=1.e-150_dp .or. nn<=0) return
        alpha=exp(-(r-q)*tau)
        fval=alpha*(nn/dd)
        der=(alpha*nd-fval*ddd)/dd
        ok=all(ieee_is_finite([fval,der]))
    end subroutine

    pure subroutine integrate_premium(s,t,r,q,vol,xmax,b,val,ok)
        real(dp), intent(in) :: s,t,r,q,vol,xmax,b(14)
        real(dp), intent(out) :: val
        logical, intent(out) :: ok
        real(dp) :: h,half,u,y,e,w,zl,zr,total,previous
        integer :: level,j
        half=.5_dp*sqrt(t)
        total=premium(half,s,t,r,q,vol,xmax,b)*.5_dp*pi
        previous=half*total
        ok=.false.; val=previous
        do level=0,10
            h=2._dp**(-level)
            do j=1,int(3.25_dp/h)
                if (level>0 .and. mod(j,2)==0) cycle
                u=j*h
                y=.5_dp*pi*sinh(u)
                e=exp(-2*y)
                w=2*pi*cosh(u)*e/(1+e)**2
                zl=2*half*e/(1+e)
                zr=2*half/(1+e)
                total=total+w*(premium(zl,s,t,r,q,vol,xmax,b)+premium(zr,s,t,r,q,vol,xmax,b))
            end do
            val=h*half*total
            if (level>=3 .and. abs(val-previous)<2.e-11_dp+2.e-9_dp*abs(val)) then
                ok=.true.
                return
            end if
            previous=val
        end do
    end subroutine

    pure real(dp) function premium(z,s,t,r,q,vol,xmax,b) result(v)
        real(dp), intent(in) :: z,s,t,r,q,vol,xmax,b(14)
        real(dp) :: m,sd,b0,d1,d2
        m=z*z
        b0=boundary(max(0._dp,t-m),t,xmax,b)
        v=0
        if (b0<=tiny(b0)) return
        sd=vol*z
        d1=(log(s/b0)+(r-q)*m)/sd+.5_dp*sd
        d2=d1-sd
        v=2*z*(r*exp(-r*m)*cdf(-d2)-q*s*exp(-q*m)*cdf(-d1))
    end function

    pure function qdfp_status_name(status) result(name)
        integer, intent(in) :: status
        character(32) :: name
        if (status==qdfp_domain) then
            name='unsupported_input_domain'
        else
            name=status_name(status)
        end if
    end function

    pure function qdfp_branch_name(branch) result(name)
        integer, intent(in) :: branch
        character(20) :: name
        select case(branch)
        case(qdfp_european)
            name='european'
        case(qdfp_fixed_point)
            name='fixed_point'
        case(qdfp_deterministic)
            name='deterministic'
        case default
            name=''
        end select
    end function
end module qf_qdfp

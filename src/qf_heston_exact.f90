! Broadie-Kaya conditional Heston transition, adapted from QuantLib 1.44
! hestonprocess.cpp. Copyright (C) 2005, 2007, 2009, 2014 Klaus Spanderen.
! See licenses/quantlib-heston-exact.txt. COS inversion and safeguards are native.
module qf_heston_exact
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters
    use qf_cev, only: poisson_gamma
    implicit none
    private
    real(dp), parameter :: pi=acos(-1._dp),tol=2.e-10_dp,tail=1.e-11_dp
    complex(dp), parameter :: ii=cmplx(0._dp,1._dp,dp)
    integer, parameter :: max_cos=32768
    type, public :: heston_exact_result
        real(dp) :: spot,variance,integrated_variance
        integer :: terms,status
    end type
    type, public :: heston_exact_bridge
        private
        real(dp) :: w0,shape,a,s,z0,log_b0,c0,t0,log_h0
        real(dp), allocatable :: weights(:)
        integer :: j0
        integer :: status=qf_invalid
    end type
    type, public :: heston_exact_quantile
        real(dp) :: integrated_variance,cdf
        integer :: terms,status
    end type
    public :: heston_exact_step,prepare_heston_exact_bridge,heston_bridge_cf
    public :: heston_bridge_quantile,heston_exact_variance
contains
    pure elemental logical function valid(dt,m) result(ok)
        real(dp), intent(in) :: dt
        type(heston_parameters), intent(in) :: m
        ok=.false.
        if (.not.all(ieee_is_finite([dt,m%kappa,m%theta,m%sigma,m%rho]))) return
        ok=dt>=0.and.dt<=30.and.min(m%kappa,m%theta,m%sigma)>=0.and. &
            max(m%kappa,m%theta,m%sigma)<=20.and.abs(m%rho)<=1
    end function

    pure elemental real(dp) function decay_avg(x) result(y)
        real(dp), intent(in) :: x
        if (x<1.e-3_dp) then
            y=1-x*(.5_dp-x*(1._dp/6-x*(1._dp/24-x*(1._dp/120-x/720))))
        else
            y=(1-exp(-x))/x
        end if
    end function

    pure elemental real(dp) function heston_exact_variance(v,dt,m,u) result(vt)
        real(dp), intent(in) :: v,dt,u
        type(heston_parameters), intent(in) :: m
        real(dp) :: scale,mu,shape,lo,hi,x,p,q,vdec,theta_inc,ptol
        integer :: j
        vt=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.valid(dt,m).or..not.all(ieee_is_finite([v,u]))) return
        if (v<0.or.v>20.or.u<=0.or.u>=1) return
        if (dt==0) then
            vt=v
            return
        end if
        vdec=v*exp(-m%kappa*dt)
        theta_inc=m%theta*m%kappa*dt*decay_avg(m%kappa*dt)
        if (m%sigma==0) then
            vt=vdec+theta_inc
            return
        end if
        if (m%kappa<=0.or.m%theta<=0.or.dt<1.e-6_dp.or.m%sigma<1.e-5_dp) return
        scale=.5_dp*m%sigma**2*dt*decay_avg(m%kappa*dt)
        mu=vdec/scale
        shape=2*m%kappa*m%theta/m%sigma**2
        if (mu>1.e5_dp.or.shape<1.e-4_dp.or.shape>1.e5_dp) return
        ! Log-coordinate inversion resolves very small CIR draws at low
        ! Feller ratios without replacing them by an artificial zero atom.
        lo=log(tiny(1._dp))
        hi=log(shape+mu+16*sqrt(shape+2*mu)+32)
        ptol=min(2.e-12_dp,1.e-8_dp*min(u,1-u))
        call poisson_gamma(shape,mu,exp(lo),p,q)
        if (p>u) return
        call poisson_gamma(shape,mu,exp(hi),p,q)
        if (p<u) return
        do j=1,100
            x=lo+.5_dp*(hi-lo)
            call poisson_gamma(shape,mu,exp(x),p,q)
            if (abs(p-u)<ptol .or. hi-lo<2.e-13_dp) then
                vt=exp(x)*scale
                return
            end if
            if (p<u) then
                lo=x
            else
                hi=x
            end if
        end do
    end function

    pure elemental complex(dp) function log_sinh_factor(w) result(y)
        ! log(w/sinh(w)), with an unwrapped -w term (QuantLib branch choice).
        complex(dp), intent(in) :: w
        complex(dp) :: w2
        if (abs(w)<.04_dp) then
            w2=w*w
            y=w2*(-1._dp/6+w2*(1._dp/180+w2*(-1._dp/2835+w2/37800)))
        else
            y=log(2*w/(1-exp(-2*w)))-w
        end if
    end function

    pure elemental complex(dp) function coth_product(w) result(y)
        complex(dp), intent(in) :: w
        complex(dp) :: w2,e
        if (abs(w)<.04_dp) then
            w2=w*w
            y=1+w2*(1._dp/3+w2*(-1._dp/45+w2*(2._dp/945-w2/4725)))
        else
            e=exp(-2*w)
            y=w*(1+e)/(1-e)
        end if
    end function

    pure subroutine bessel_weights(a,z,j0,wt,logsum)
        ! I_(a-1)(z) divided by its leading power is a 0F1 series.
        ! Scale at its mode; no complex Bessel branch or huge coefficients.
        real(dp), intent(in) :: a,z
        integer,intent(out) :: j0
        real(dp), allocatable,intent(out) :: wt(:)
        real(dp), intent(out) :: logsum
        real(dp) :: q,sw,b
        integer :: n,r,jhi,j
        q=(z/2)**2
        b=a-1
        if (b>=0) then
            n=int(2*q/(sqrt(b*b+4*q)+max(b,tiny(1._dp))))
        else
            n=int((sqrt(b*b+4*q)-b)/2)
        end if
        r=ceiling(14*sqrt(n+1._dp))+24
        j0=max(0,n-r)
        jhi=n+r
        allocate(wt(j0:jhi))
        wt(n)=1
        do j=n-1,j0,-1
            wt(j)=wt(j+1)*(j+1)*(a+j)/q
        end do
        do j=n+1,jhi
            wt(j)=wt(j-1)*(q/((a+j-1)*j))
        end do
        sw=sum(wt)
        wt=wt/sw
        logsum=log(sw)
        if (n>0) logsum=logsum+n*log(q)-log_gamma(n+1._dp)-log_gamma(a+n)+log_gamma(a)
    end subroutine

    pure function prepare_heston_exact_bridge(v0,v1,dt,m) result(b)
        real(dp), intent(in) :: v0,v1,dt
        type(heston_parameters), intent(in) :: m
        type(heston_exact_bridge) :: b
        if (.not.all(ieee_is_finite([v0,v1])).or..not.valid(dt,m)) return
        if (min(v0,v1)<0.or.max(v0,v1)>20.or.dt<1.e-6_dp) return
        if (min(m%kappa,m%theta)<=0.or.m%sigma<1.e-5_dp) return
        b%t0=dt
        b%a=m%sigma*m%sigma*dt/2
        b%w0=m%kappa*dt/2
        b%shape=2*m%kappa*m%theta/m%sigma**2
        b%log_b0=real(log_sinh_factor(cmplx(b%w0,0._dp,dp)),dp)
        b%c0=real(coth_product(cmplx(b%w0,0._dp,dp)),dp)
        b%s=(v0+v1)/b%a
        b%z0=2*sqrt(v0*v1)/b%a*exp(b%log_b0)
        b%status=qf_no_convergence
        if (b%z0>2.e4_dp.or.b%shape<1.e-4_dp.or.b%shape>1.e4_dp) return
        call bessel_weights(b%shape,b%z0,b%j0,b%weights,b%log_h0)
        b%status=qf_ok
    end function

    pure elemental complex(dp) function heston_bridge_cf(b,u) result(phi)
        ! CF of the INTEGRAL, not of the average variance.
        type(heston_exact_bridge), intent(in) :: b
        real(dp), intent(in) :: u
        phi=cmplx(ieee_value(0._dp,ieee_quiet_nan),0._dp,dp)
        if (b%status/=qf_ok.or..not.ieee_is_finite(u)) return
        if (abs(u)>1.e15_dp) return
        phi=average_cf(b,u*b%t0)
    end function

    pure elemental complex(dp) function average_cf(b,u) result(phi)
        type(heston_exact_bridge), intent(in) :: b
        real(dp), intent(in) :: u
        complex(dp) :: w,l,fac,power,series
        integer :: k
        if (u==0) then
            phi=1
            return
        end if
        w=sqrt(b%w0**2-ii*(b%a*u))
        l=log_sinh_factor(w)-b%log_b0
        power=exp(2*l)
        series=0
        do k=ubound(b%weights,1),lbound(b%weights,1),-1
            series=b%weights(k)+power*series
        end do
        fac=(b%shape+2*b%j0)*l+b%s*(b%c0-coth_product(w))
        phi=exp(fac)*series
    end function

    pure real(dp) function limit(b) result(hi)
        type(heston_exact_bridge), intent(in) :: b
        real(dp), parameter :: delta(*)=[.15_dp,.35_dp,.6_dp,.9_dp,1.2_dp,1.45_dp,1.8_dp,2.15_dp,2.45_dp,2.7_dp,2.9_dp]
        real(dp) :: u,ratio,z,lg,lg0,estimate
        real(dp),allocatable :: wt(:)
        integer :: j,n
        complex(dp) :: w
        lg0=b%log_h0
        hi=huge(1._dp)
        do j=1,size(delta)
            u=(b%w0**2+delta(j)**2)/b%a
            w=cmplx(0._dp,delta(j),dp)
            ratio=real(log_sinh_factor(w),dp)-b%log_b0
            z=b%z0*exp(ratio)
            if (z>3.e4_dp) cycle
            call bessel_weights(b%shape,z,n,wt,lg)
            estimate=(b%shape*ratio+b%s*(b%c0-real(coth_product(w),dp))+lg-lg0-log(tail))/u
            if (estimate>0) hi=min(hi,estimate)
        end do
    end function

    pure real(dp) function cdf(x,hi,c) result(p)
        real(dp), intent(in) :: x,hi,c(:)
        real(dp) :: y,twocos,b1,b2,b0
        integer :: j
        y=pi*x/hi
        twocos=2*cos(y)
        b1=0
        b2=0
        do j=size(c),1,-1
            b0=c(j)+twocos*b1-b2
            b2=b1
            b1=b0
        end do
        p=x/hi+sin(y)*b1
    end function

    pure function heston_bridge_quantile(b,u) result(out)
        type(heston_exact_bridge), intent(in) :: b
        real(dp), intent(in) :: u
        type(heston_exact_quantile) :: out
        complex(dp) :: phi
        real(dp) :: c(max_cos),hi,lo,x,p,mass
        integer :: j,start
        out=heston_exact_quantile(ieee_value(0._dp,ieee_quiet_nan),ieee_value(0._dp,ieee_quiet_nan),0,b%status)
        if (b%status/=qf_ok) return
        out%status=qf_invalid
        if (.not.ieee_is_finite(u)) return
        if (u<1.e-8_dp.or.u>1-1.e-8_dp) return
        out%status=qf_no_convergence
        hi=limit(b)
        if (.not.ieee_is_finite(hi).or.hi>1.e6_dp.or.hi<1.e-14_dp) return
        mass=0
        start=1
        do j=1,max_cos
            phi=average_cf(b,j*pi/hi)
            if (.not.all(ieee_is_finite([real(phi,dp),aimag(phi)]))) return
            c(j)=2*real(phi,dp)/(pi*j)
            mass=mass+2*abs(phi)/(pi*j)
            if (mod(j,16)==0) then
                if (j>=32.and.mass<tol/4) exit
                mass=0
                start=j+1
            end if
        end do
        if (j>max_cos.or.start>j) return
        out%terms=j
        lo=0
        x=hi/2
        ! On the positive-support interval the COS integral differs from
        ! the original CDF by the reflected tail and series truncation.
        block
            real(dp) :: domain
            integer :: iter
            domain=hi
            do iter=1,60
                x=lo+.5_dp*(hi-lo)
                p=cdf(x,domain,c(:j))
                if (abs(p-u)<tol) exit
                if (p<u) then
                    lo=x
                else
                    hi=x
                end if
            end do
            if (iter>60) return
        end block
        out=heston_exact_quantile(x*b%t0,p,j,qf_ok)
    end function

    pure elemental function heston_exact_step(spot,v,dt,carry,m,u_var,u_int,z_spot) result(out)
        ! carry is the integrated deterministic rate minus yield over this step.
        real(dp), intent(in) :: spot,v,dt,carry,u_var,u_int,z_spot
        type(heston_parameters), intent(in) :: m
        type(heston_exact_result) :: out
        type(heston_exact_bridge) :: b
        type(heston_exact_quantile) :: q
        real(dp) :: nan,vt,iv,shock,dx,x
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_exact_result(nan,nan,nan,0,qf_invalid)
        if (.not.valid(dt,m).or..not.all(ieee_is_finite([spot,v,carry,u_var,u_int,z_spot]))) return
        if (spot<1.e-90_dp.or.spot>1.e90_dp.or.v<0.or.v>20.or.abs(carry)>100.or.abs(z_spot)>12) return
        if (u_var<=0.or.u_var>=1.or.u_int<1.e-8_dp.or.u_int>1-1.e-8_dp) return
        if (dt==0) then
            if (carry==0) out=heston_exact_result(spot,v,0._dp,0,qf_ok)
            return
        end if
        vt=heston_exact_variance(v,dt,m,u_var)
        out%status=qf_no_convergence
        if (.not.ieee_is_finite(vt)) return
        if (m%sigma==0) then
            x=m%kappa*dt
            iv=dt*(v*decay_avg(x)+m%theta*(1-decay_avg(x)))
            dx=carry-iv/2+sqrt(iv)*z_spot
        else
            b=prepare_heston_exact_bridge(v,vt,dt,m)
            q=heston_bridge_quantile(b,u_int)
            if (q%status/=qf_ok) return
            iv=q%integrated_variance
            shock=(vt-v-m%kappa*m%theta*dt+m%kappa*iv)/m%sigma
            dx=carry-iv/2+m%rho*shock+sqrt((1-m%rho)*(1+m%rho)*iv)*z_spot
            out%terms=q%terms
        end if
        if (abs(dx)>200) return
        out%spot=spot*exp(dx)
        out%variance=vt
        out%integrated_variance=iv
        out%status=qf_ok
    end function
end module

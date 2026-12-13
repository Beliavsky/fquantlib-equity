! Backward affine recursion and Lewis control variate adapted from
! QuantLib 1.41, analyticptdhestonengine.cpp, Copyright (C) 2010, 2017 Klaus Spanderen.
! See licenses/quantlib-heston-ptd.txt. Shared Fortran strip quadrature is independent.
module qf_heston_ptd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_expired,black_price
    use qf_heston, only: heston_result
    implicit none
    private
    real(dp), parameter :: pi=acos(-1._dp)
    complex(dp), parameter :: ii=(0._dp,1._dp)
    integer, parameter :: max_panels=8192
    real(dp), parameter :: x8(4)=[.183434642495649805_dp,.525532409916328986_dp, &
        .796666477413626740_dp,.960289856497536232_dp]
    real(dp), parameter :: w8(4)=[.362683783378361983_dp,.313706645877887287_dp, &
        .222381034453374471_dp,.101228536290376259_dp]
    real(dp), parameter :: x16(8) = [ &
        0.095012509837637441_dp, 0.28160355077925892_dp, &
        0.45801677765722737_dp, 0.61787624440264377_dp, &
        0.755404408355003_dp, 0.86563120238783176_dp, &
        0.9445750230732326_dp, 0.98940093499164994_dp ]
    real(dp), parameter :: w16(8) = [ &
        0.18945061045506864_dp, 0.18260341504492364_dp, &
        0.16915651939500265_dp, 0.14959598881657671_dp, &
        0.12462897125553407_dp, 0.095158511682492605_dp, &
        0.062253523938647456_dp, 0.027152459411754176_dp ]
    type, public :: heston_ptd_bucket
        real(dp) :: kappa,theta,sigma,rho
    end type
    public :: heston_ptd_price,heston_ptd_price_strip
contains
    pure function heston_ptd_price(side,s,k,t,r,q,v0,ends,buckets,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,v0,ends(:)
        type(heston_ptd_bucket), intent(in) :: buckets(:)
        real(dp), optional, intent(in) :: tolerance
        type(heston_result) :: out,strip(1)
        strip=heston_ptd_price_strip([side],s,[k],t,r,q,v0,ends,buckets,tolerance)
        out=strip(1)
    end function heston_ptd_price

    pure function heston_ptd_price_strip(side,s,k,t,r,q,v0,ends,buckets,tolerance) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q,v0,ends(:)
        type(heston_ptd_bucket), intent(in) :: buckets(:)
        real(dp), optional, intent(in) :: tolerance
        type(heston_result) :: out(size(k))
        real(dp) :: dt(size(ends)),m(size(k)),acc(size(k)),g4(size(k)),g8(size(k)),logf,logk,f,df,var,nan
        real(dp) :: tol,span,l,h,area,prev,ratio,tail,qe,base,corr,price,scale,limit
        logical :: valid(size(k)),deterministic,done,ok
        integer :: i,j,np,active
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_result(nan,nan,qf_invalid,0)
        if (size(k)==0 .or. size(side)/=size(k) .or. size(k)>4096) return
        if (.not. all(ieee_is_finite([s,t,r,q,v0]))) return
        if (s<1.e-60_dp .or. s>1.e60_dp .or. t<0 .or. t>30 .or. max(abs(r),abs(q))>2 .or. v0<0 .or. v0>4) return
        if (size(ends)<1 .or. size(ends)>128 .or. size(ends)/=size(buckets)) return
        if (.not. all(ieee_is_finite(ends)) .or. .not. all(valid_bucket(buckets))) return
        if (ends(1)<=0 .or. ends(size(ends))>30 .or. t>ends(size(ends))) return
        if (any(ends(2:)<=ends(:size(ends)-1))) return
        tol=1.e-10_dp
        if (present(tolerance)) tol=tolerance
        if (.not. ieee_is_finite(tol)) return
        if (tol<1.e-13_dp .or. tol>1.e-5_dp) return
        valid=.false.
        m=0
        logf=log(s)+(r-q)*t
        f=s*exp((r-q)*t)
        df=exp(-r*t)
        do i=1,size(k)
            if (side(i)/=qf_call .and. side(i)/=qf_put) cycle
            if (.not. ieee_is_finite(k(i))) cycle
            if (k(i)<1.e-60_dp .or. k(i)>1.e60_dp) cycle
            logk=log(k(i))
            if (abs(logf-logk)>12) cycle
            valid(i)=.true.
            m(i)=log(f/k(i))
        end do
        if (.not. any(valid)) return
        if (t==0) then
            do i=1,size(k)
                if (valid(i)) out(i)=heston_result(max(0._dp,side(i)*(s-k(i))),0._dp,qf_expired,0)
            end do
            return
        end if
        l=0
        active=0
        do i=1,size(ends)
            dt(i)=min(t,ends(i))-l
            l=ends(i)
            active=i
            if (ends(i)>=t) exit
        end do
        var=expected_variance(v0,dt(:active),buckets(:active))
        deterministic=all(buckets(:active)%sigma==0) .or. var==0
        if (deterministic) then
            do i=1,size(k)
                if (valid(i)) out(i)=heston_result(black_price(side(i),f,k(i),df,sqrt(var)),0._dp,qf_ok,0)
            end do
            return
        end if
        ! Wider frequency panels are suitable for a narrowly spaced strip.
        span=min(2._dp,1.5_dp/max(.1_dp,maxval(abs(m))))
        limit=max(20._dp,4/sqrt(max(var,1.e-30_dp)))
        prev=huge(1._dp)
        tail=prev
        qe=0
        acc=0
        done=.false.
        do j=1,max_panels
            l=(j-1)*span
            h=j*span
            call panel(x8,w8,l,h,m,dt(:active),buckets(:active),v0,var,g4,area,ok)
            if (.not. ok) exit
            call panel(x16,w16,l,h,m,dt(:active),buckets(:active),v0,var,g8,area,ok)
            if (.not. ok) exit
            qe=qe+maxval(abs(g8-g4))
            acc=acc+g8
            if (h>=limit .and. j>=5 .and. area<=prev) then
                if (area<=tol*1.e-4_dp) then
                    tail=area*50
                else
                    ratio=area/max(prev,tiny(1._dp))
                    tail=area/max(1.e-6_dp,1-ratio)
                end if
                if (tail<tol*.5_dp) then
                    done=.true.
                    exit
                end if
            end if
            prev=area
        end do
        np=min(j,max_panels)
        do i=1,size(k)
            if (.not. valid(i)) cycle
            if (.not. ok) then
                out(i)=heston_result(nan,nan,qf_no_convergence,24*np)
                cycle
            end if
            scale=df*sqrt(f*k(i))/pi
            base=black_price(merge(qf_put,qf_call,f>=k(i)),f,k(i),df,sqrt(var))
            corr=scale*acc(i)
            price=max(0._dp,base+corr)+df*max(0._dp,side(i)*(f-k(i)))
            out(i)=heston_result(price,scale*min(1.e100_dp,qe+tail),qf_no_convergence,24*np)
            if (done .and. qe<tol .and. base+corr>=-scale*tol) out(i)%status=qf_ok
        end do
    end function heston_ptd_price_strip

    pure elemental logical function valid_bucket(b) result(ok)
        type(heston_ptd_bucket), intent(in) :: b
        ok=.false.
        if (.not. all(ieee_is_finite([b%kappa,b%theta,b%sigma,b%rho]))) return
        ok=min(b%kappa,b%theta,b%sigma)>=0 .and. b%kappa<=100 .and. b%theta<=4 .and. b%sigma<=8 .and. abs(b%rho)<1
    end function valid_bucket

    pure real(dp) function expected_variance(v0,dt,b) result(var)
        real(dp), intent(in) :: v0,dt(:)
        type(heston_ptd_bucket), intent(in) :: b(:)
        real(dp) :: v,h,a,c
        integer :: j
        v=v0
        var=0
        do j=1,size(dt)
            h=dt(j)
            call decay_integrals(b(j)%kappa,h,a,c)
            var=var+h*v+b(j)%kappa*c*(b(j)%theta-v)
            v=v+b(j)%kappa*a*(b(j)%theta-v)
        end do
        var=max(0._dp,var)
    end function expected_variance

    pure elemental subroutine decay_integrals(k,h,a,c)
        real(dp), intent(in) :: k,h
        real(dp), intent(out) :: a,c
        real(dp) :: x
        x=k*h
        if (x<.01_dp) then
            a=h*(1-x*(.5_dp-x*(1._dp/6-x*(1._dp/24-x*(1._dp/120-x*(1._dp/720-x/5040))))))
            c=h*h*(.5_dp-x*(1._dp/6-x*(1._dp/24-x*(1._dp/120-x*(1._dp/720-x*(1._dp/5040-x/40320))))))
        else
            a=(1-exp(-x))/k
            c=(h-a)/k
        end if
    end subroutine decay_integrals

    pure subroutine characteristic(u,dt,b,v0,phi,ok)
        real(dp), intent(in) :: u,dt(:),v0
        type(heston_ptd_bucket), intent(in) :: b(:)
        logical, intent(out) :: ok
        complex(dp), intent(out) :: phi
        complex(dp) :: z,k,d,aa,cc,p,root,m,g,den,o
        real(dp) :: variance,h,ka,a,c
        integer :: j
        z=cmplx(u,-.5_dp,dp)
        p=-.5_dp*(z*z+ii*z)
        aa=0
        cc=0
        ok=.false.
        phi=0
        do j=size(dt),1,-1
            h=dt(j)
            ka=b(j)%kappa
            variance=b(j)%sigma**2
            if (variance==0) then
                call decay_integrals(ka,h,a,c)
                cc=cc+ka*b(j)%theta*(aa*a+p*c)
                aa=aa*(1-ka*a)+p*a
            else
                k=ka-ii*z*b(j)%rho*b(j)%sigma
                d=sqrt(k*k-2*variance*p)
                if (abs(d)==0 .or. abs(k+d)==0) return
                root=2*p/(k+d)
                m=minus_expm1(-d*h)
                den=k+d-variance*aa
                if (abs(den)==0) return
                g=variance*(root-aa)/den
                den=1-g*(1-m)
                if (abs(den)==0) return
                o=variance*(root-aa)*m/(2*d)
                if (abs(1+o)==0) return
                cc=cc+ka*b(j)%theta*(root*h-(root-aa)*m/d*log_ratio(o))
                aa=aa+(root-aa)*m/den
            end if
        end do
        z=cc+v0*aa
        if (.not. all(ieee_is_finite([real(z,dp),aimag(z)]))) return
        if (real(z,dp)>1.e-8_dp) return
        phi=exp(z)
        ok=.true.
    end subroutine characteristic

    pure elemental complex(dp) function minus_expm1(z) result(v)
        complex(dp), intent(in) :: z
        if (abs(z)<1.e-3_dp) then
            v=-z*(1+z*(.5_dp+z*(1._dp/6+z*(1._dp/24+z*(1._dp/120+z/720)))))
        else
            v=1-exp(z)
        end if
    end function minus_expm1

    pure elemental complex(dp) function log_ratio(z) result(v)
        complex(dp), intent(in) :: z
        if (abs(z)<1.e-3_dp) then
            v=1-z*(.5_dp-z*(1._dp/3-z*(.25_dp-z*(.2_dp-z/6))))
        else
            v=log(1+z)/z
        end if
    end function log_ratio

    pure subroutine panel(nodes,weights,l,h,m,dt,b,v0,var,total,area,ok)
        real(dp), intent(in) :: nodes(:),weights(:),l,h,m(:),dt(:),v0,var
        type(heston_ptd_bucket), intent(in) :: b(:)
        real(dp), intent(out) :: total(:),area
        logical, intent(out) :: ok
        complex(dp) :: phi,delta
        real(dp) :: u,w,den
        integer :: j,sgn
        total=0
        area=0
        do j=1,size(nodes)
            w=(h-l)*weights(j)/2
            do sgn=-1,1,2
                u=(h+l+(h-l)*sgn*nodes(j))/2
                call characteristic(u,dt,b,v0,phi,ok)
                if (.not. ok) return
                den=u*u+.25_dp
                delta=w*(exp(-.5_dp*var*den)-phi)/den
                total=total+real(delta,dp)*cos(m*u)-aimag(delta)*sin(m*u)
                area=area+abs(delta)
            end do
        end do
    end subroutine panel
end module qf_heston_ptd

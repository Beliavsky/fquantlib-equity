! Merton's Poisson-Black expansion, adapted from QuantLib v1.44
! jumpdiffusionengine.cpp. See licenses/quantlib-merton.txt.
module qf_merton
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_expired,black_price
    implicit none
    private
    real(dp), parameter :: invsqrt2=1/sqrt(2._dp),phi0=1/sqrt(2*acos(-1._dp))
    type, public :: merton_parameters
        real(dp) :: volatility,intensity,log_mean,log_stddev
    end type
    type, public :: merton_result
        real(dp) :: price,delta,gamma,vega,theta,rho,dividend_rho,price_tail_bound
        integer :: terms,status
    end type
    public :: merton_european,merton_strip
contains
    pure elemental function merton_european(side,s,k,t,r,q,m,tolerance) result(g)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(merton_parameters), intent(in) :: m
        real(dp), intent(in), optional :: tolerance
        type(merton_result) :: g,a(1)
        call merton_strip([side],s,[k],t,r,q,m,a,tolerance)
        g=a(1)
    end function

    pure subroutine merton_strip(side,s,k,t,r,q,m,out,tolerance)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(merton_parameters), intent(in) :: m
        type(merton_result), intent(out) :: out(size(k))
        real(dp), intent(in), optional :: tolerance
        real(dp) :: tol,nan,lnj,j,comp,m0,m1,df,dq,base,ta0,ta1,jvar,lambda,x,w0,w1,lf,sd,aa,doc
        real(dp) :: ll(size(k)),sum_p(size(k)),sum_d(size(k)),sum_g(size(k)),sum_v(size(k))
        real(dp) :: sum_h(size(k)),sum_r(size(k)),kdf(size(k)),cc,dd,gg,vv,rr
        integer :: lo0,hi0,lo1,hi1,lo,hi,n,i
        logical :: valid(size(k)),kink(size(k)),singular
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=merton_result(nan,nan,nan,nan,nan,nan,nan,nan,0,qf_invalid)
        if (size(k)/=size(side) .or. size(k)==0 .or. size(k)>4096) return
        if (.not. all(ieee_is_finite([s,t,r,q,m%volatility,m%intensity,m%log_mean,m%log_stddev]))) return
        if (s<1.e-30_dp .or. s>1.e30_dp .or. t<0 .or. t>30 .or. max(abs(r),abs(q))>1) return
        if (min(m%volatility,m%intensity,m%log_stddev)<0) return
        if (m%volatility>4 .or. m%intensity>10000 .or. m%log_stddev>4 .or. abs(m%log_mean)>8) return
        tol=1.e-15_dp
        if (present(tolerance)) tol=tolerance
        if (.not. ieee_is_finite(tol)) return
        if (tol<1.e-18_dp .or. tol>1.e-5_dp) return
        valid=.false.
        do i=1,size(k)
            if (.not. ieee_is_finite(k(i))) cycle
            valid(i)=k(i)>=1.e-30_dp .and. k(i)<=1.e30_dp .and. (side(i)==qf_call.or.side(i)==qf_put)
        end do
        if (.not. any(valid)) return
        if (t==0) then
            do i=1,size(k)
                if (valid(i)) out(i)=merton_result(max(0._dp,side(i)*(s-k(i))),nan,nan,nan,nan,nan,nan,0._dp,0,qf_expired)
            end do
            return
        end if
        if (t<1.e-12_dp) return
        jvar=m%log_stddev**2
        lnj=m%log_mean+.5_dp*jvar
        j=exp(lnj)
        lambda=m%intensity
        if (m%log_mean==0 .and. jvar==0) lambda=0
        comp=lambda*expm1(lnj)
        m0=lambda*t
        m1=m0*j
        where(valid) out%status=qf_no_convergence
        if (max(m0,m1)>40000) return
        call window(m0,tol,lo0,hi0,ta0)
        call window(m1,tol,lo1,hi1,ta1)
        lo=min(lo0,lo1)
        hi=max(hi0,hi1)
        if (hi-lo+1>15000) return
        df=exp(-r*t)
        dq=exp(-q*t)
        base=(r-q-comp)*t
        sum_p=0; sum_d=0; sum_g=0; sum_v=0; sum_h=0; sum_r=0
        ll=0; kdf=0; kink=.false.
        do i=1,size(k)
            if (.not. valid(i)) cycle
            ll(i)=log(s/k(i))
            kdf(i)=k(i)*df
        end do
        do n=lo,hi
            x=log_gamma(real(n+1,dp))
            w0=mass(m0,n,x)
            w1=mass(m1,n,x)
            if (w0==0 .and. w1==0) cycle
            lf=base+n*lnj
            sd=sqrt(m%volatility**2*t+n*jvar)
            aa=s*dq*w1
            doc=lambda-n/t+r
            do i=1,size(k)
                if (.not. valid(i)) cycle
                call contribution(side(i),ll(i)+lf,aa,w0*kdf(i),sd,cc,dd,gg,rr,singular)
                kink(i)=kink(i).or.singular
                vv=gg*m%volatility*t
                sum_p(i)=sum_p(i)+cc
                sum_d(i)=sum_d(i)+dd
                sum_g(i)=sum_g(i)+gg
                sum_v(i)=sum_v(i)+vv
                sum_h(i)=sum_h(i)+doc*cc-(r-q-comp)*dd-.5_dp*gg*m%volatility**2
                sum_r(i)=sum_r(i)+rr
            end do
        end do
        do i=1,size(k)
            if (.not. valid(i)) cycle
            out(i)=merton_result(sum_p(i),sum_d(i)/s,(sum_g(i)/s)/s,sum_v(i),sum_h(i),t*sum_r(i),-t*sum_d(i), &
                merge(s*dq*ta1,kdf(i)*ta0,side(i)==qf_call),hi-lo+1,qf_ok)
            if (kink(i)) then
                out(i)%delta=nan
                out(i)%gamma=nan
                out(i)%vega=nan
                out(i)%theta=nan
                out(i)%rho=nan
                out(i)%dividend_rho=nan
            end if
        end do
    end subroutine

    pure elemental subroutine contribution(side,lf,a,b,sd,price,delta_dollars,variance_dollars,rho_dollars,kink)
        integer, intent(in) :: side
        real(dp), intent(in) :: lf,a,b,sd
        real(dp), intent(out) :: price,delta_dollars,variance_dollars,rho_dollars
        logical, intent(out) :: kink
        real(dp) :: z,d1,d2,p1,p2,c
        kink=.false.
        variance_dollars=0
        if (sd==0) then
            delta_dollars=0
            rho_dollars=0
            price=0
            if (abs(lf)<=8*epsilon(lf) .and. max(a,b)>0) kink=.true.
            if (side*lf<=0) return
            delta_dollars=side*a
            rho_dollars=side*b
            price=max(0._dp,side*(a-b))
            return
        end if
        z=lf/sd
        d1=z+.5_dp*sd
        d2=z-.5_dp*sd
        p1=.5_dp*erfc(-side*d1*invsqrt2)
        p2=.5_dp*erfc(-side*d2*invsqrt2)
        delta_dollars=side*a*p1
        rho_dollars=side*b*p2
        if (abs(d1)<=38) variance_dollars=(a*phi0)*exp(-.5_dp*d1*d1)/sd
        price=max(0._dp,delta_dollars-rho_dollars)
        ! Resolve cancellation in the deep OTM tail or at tiny conditional SD.
        if (side*lf<0 .and. side*d1< -3 .and. side*d2< -3 .and. sd>=1.e-5_dp) then
            c=erfc_scaled(-side*d1*invsqrt2)-erfc_scaled(-side*d2*invsqrt2)
            if (side==qf_call) then
                price=max(0._dp,.5_dp*a*exp(-.5_dp*d1*d1)*c)
            else
                price=max(0._dp,-.5_dp*b*exp(-.5_dp*d2*d2)*c)
            end if
        else if (sd<1.e-5_dp .and. min(a,b)>=1.e-100_dp .and. max(a,b)<=1.e100_dp) then
            price=black_price(side,a,b,1._dp,sd)
        end if
    end subroutine

    pure elemental real(dp) function expm1(x) result(y)
        real(dp), intent(in) :: x
        if (abs(x)<1.e-4_dp) then
            y=x*(1+x*(.5_dp+x*(1._dp/6+x/24)))
        else
            y=exp(x)-1
        end if
    end function

    pure elemental real(dp) function mass(mu,n,lg) result(w)
        real(dp), intent(in) :: mu,lg
        integer, intent(in) :: n
        w=0
        if (mu==0) then
            if (n==0) w=1
        else
            w=exp(n*log(mu)-mu-lg)
        end if
    end function

    pure real(dp) function logbound(mu,n) result(v)
        real(dp), intent(in) :: mu
        integer, intent(in) :: n
        v=-mu
        if (n>0) v=v+n*(1+log(mu/n))
    end function

    ! Chernoff upper bounds for omitted lower and upper Poisson mass.
    pure subroutine window(mu,tol,lo,hi,tail)
        real(dp), intent(in) :: mu,tol
        integer, intent(out) :: lo,hi
        real(dp), intent(out) :: tail
        real(dp) :: cut,w
        lo=0; hi=0; tail=0
        if (mu==0) return
        cut=log(.5_dp*tol)
        w=sqrt(2*mu*(-cut))
        lo=max(0,floor(mu-w))
        do while(lo>0)
            if (logbound(mu,lo-1)<=cut) exit
            lo=lo-1
        end do
        hi=max(0,ceiling(mu+w))
        do while(logbound(mu,hi+1)>cut)
            hi=hi+1
        end do
        tail=exp(logbound(mu,hi+1))
        if (lo>0) tail=tail+exp(logbound(mu,lo-1))
    end subroutine
end module

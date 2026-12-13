! Conditional Black formula adapted from QuantLib v1.41,
! analyticvariancegammaengine.cpp, Copyright (C) 2010 Adrian O' Neill.
! See licenses/quantlib-variance-gamma.txt for the original terms.
module qf_variance_gamma
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_expired,black_price
    use qf_gamma_probability, only: gamma_pair
    implicit none
    private
    real(dp), parameter :: root2=sqrt(2._dp), lsp=.91893853320467274178_dp
    real(dp), parameter :: x8(4)=[.183434642495649805_dp,.525532409916328986_dp, &
        .796666477413626740_dp,.960289856497536232_dp]
    real(dp), parameter :: w8(4)=[.362683783378361983_dp,.313706645877887287_dp, &
        .222381034453374471_dp,.101228536290376259_dp]
    real(dp), parameter :: x16(8)=[.09501250983763744_dp,.28160355077925891_dp, &
        .45801677765722739_dp,.61787624440264375_dp,.75540440835500303_dp,.86563120238783174_dp, &
        .94457502307323258_dp,.98940093499164993_dp]
    real(dp), parameter :: w16(8)=[.18945061045506850_dp,.18260341504492359_dp, &
        .16915651939500254_dp,.14959598881657673_dp,.12462897125553387_dp,.09515851168249278_dp, &
        .06225352393864789_dp,.02715245941175409_dp]
    type, public :: vg_parameters
        real(dp) :: sigma,nu,theta
    end type
    type, public :: vg_result
        real(dp) :: price,estimated_error
        integer :: status,evaluations
    end type
    type :: vg_clock
        real(dp) :: shape,center,nu,sigma,log_rate,shift
    end type
    public :: variance_gamma_price,variance_gamma_strip,variance_gamma_discount_strip

contains
    pure function variance_gamma_price(side,s,k,t,r,q,model,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(vg_parameters), intent(in) :: model
        real(dp), optional, intent(in) :: tolerance
        type(vg_result) :: out,strip(1)
        strip=variance_gamma_strip([side],s,[k],t,r,q,model,tolerance)
        out=strip(1)
    end function variance_gamma_price

    pure function variance_gamma_strip(side,s,k,t,r,q,model,tolerance) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(vg_parameters), intent(in) :: model
        real(dp), optional, intent(in) :: tolerance
        type(vg_result) :: out(size(k))
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=vg_result(nan,nan,qf_invalid,0)
        if (.not. all(ieee_is_finite([t,r,q]))) return
        if (t<0 .or. t>30 .or. max(abs(r),abs(q))>1) return
        out=variance_gamma_discount_strip(side,s,k,t,exp(-r*t),exp(-q*t),model,tolerance)
    end function variance_gamma_strip

    ! Deterministic carry over the interval: P(end)/P(start) and Q(end)/Q(start).
    pure function variance_gamma_discount_strip(side,s,k,t,rate_df,yield_df,model,tolerance) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,rate_df,yield_df
        type(vg_parameters), intent(in) :: model
        real(dp), optional, intent(in) :: tolerance
        type(vg_result) :: out(size(k))
        type(vg_clock) :: clk
        real(dp) :: rel(size(k)),lf(size(k)),lk(size(k)),total(size(k)),piece(size(k)),norm(size(k))
        integer :: right(size(k)),i,j,n,halves,calls
        real(dp) :: f,df,tol,h,l,lo,hi,ys,ye,lx,ux,ls,rs,tail,err,e,limit,rate,nan,w
        logical :: valid(size(k)),ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=vg_result(nan,nan,qf_invalid,0)
        if (size(side)/=size(k) .or. size(k)==0 .or. size(k)>4096) return
        if (.not. all(ieee_is_finite([s,t,rate_df,yield_df,model%sigma,model%nu,model%theta]))) return
        if (s<1.e-60_dp .or. s>1.e60_dp .or. t<0 .or. t>30 .or. min(rate_df,yield_df)<=0) return
        if (t==0 .and. (rate_df/=1 .or. yield_df/=1)) return
        if (max(abs(log(rate_df)),abs(log(yield_df)))>t+32*epsilon(1._dp)) return
        if (min(model%sigma,model%nu)<0 .or. model%sigma>4 .or. model%nu>10 .or. abs(model%theta)>8) return
        clk%shift=model%nu*(model%theta+.5_dp*model%sigma**2)
        rate=1-clk%shift
        if (rate<=0) return
        tol=1.e-10_dp
        if (present(tolerance)) tol=tolerance
        if (.not. ieee_is_finite(tol)) return
        if (tol<1.e-13_dp .or. tol>1.e-5_dp) return
        f=s*(yield_df/rate_df)
        df=rate_df
        valid=.false.
        rel=0
        lf=0
        lk=0
        right=0
        do i=1,size(k)
            if (side(i)/=qf_call .and. side(i)/=qf_put) cycle
            if (.not. ieee_is_finite(k(i))) cycle
            if (k(i)<1.e-60_dp .or. k(i)>1.e60_dp) cycle
            rel(i)=log(f/k(i))
            if (abs(rel(i))>12) cycle
            valid(i)=.true.
            norm(i)=max(f,k(i))
            lf(i)=min(0._dp,rel(i))
            lk(i)=min(0._dp,-rel(i))
            right(i)=merge(qf_put,qf_call,f>=k(i))
        end do
        if (.not. any(valid)) return
        if (t==0 .or. model%nu==0 .or. (model%sigma==0 .and. model%theta==0)) then
            w=model%sigma*sqrt(t)
            do i=1,size(k)
                if (.not. valid(i)) cycle
                if (t==0) then
                    out(i)=vg_result(max(0._dp,side(i)*(s-k(i))),0._dp,qf_expired,0)
                else
                    out(i)=vg_result(black_price(side(i),f,k(i),df,w),0._dp,qf_ok,0)
                end if
            end do
            return
        end if
        if (model%nu<t*1.e-8_dp .or. t<model%nu*1.e-6_dp .or. rate<.02_dp) then
            where (valid) out%status=qf_no_convergence
            return
        end if
        clk%shape=t/model%nu
        clk%nu=model%nu
        clk%sigma=model%sigma
        clk%log_rate=log_one_minus(clk%shift)
        ! Zero diffusion gives a signed Gamma return. Direct incomplete
        ! gamma tails avoid integrating a distinct payoff kink per strike.
        if (model%sigma==0 .and. clk%shape<=1.e7_dp) then
            do i=1,size(k)
                if (.not. valid(i)) cycle
                h=pure_gamma_price(side(i),rel(i),f,k(i),df,clk%shape,clk%shift,clk%log_rate)
                out(i)=vg_result(h,64*epsilon(1._dp)*df*norm(i),qf_ok,0)
            end do
            return
        end if
        if (clk%shape>=32) then
            w=1/clk%shape
            clk%center=.5_dp*log(clk%shape)-lsp-w*(1._dp/12-w*w*(1._dp/360-w*w*(1._dp/1260-w*w/1680)))
        else
            clk%center=clk%shape*log(clk%shape)-clk%shape-log_gamma(clk%shape)
        end if
        ! Base and stock-tilted Gamma clocks both contribute to payoff bounds.
        limit=-log(tol*1.e-4_dp)
        tail=4*exp(-limit)
        lx=clock_edge(clk%shape,limit,-1)
        ux=clock_edge(clk%shape,limit,1)
        lo=min(lx,lx-clk%log_rate)
        hi=max(ux,ux-clk%log_rate)
        ls=min(clk%shape,sqrt(clk%shape))
        rs=sqrt(max(1._dp,clk%shape))
        total=0
        err=0
        calls=0
        halves=2
        do j=1,halves
            if (j==1) then
                w=ls
                ys=lo*w
                ye=0
            else
                w=rs
                ys=0
                ye=hi*w
            end if
            n=max(1,ceiling((ye-ys)/2))
            do i=1,n
                l=ys+(i-1)*(ye-ys)/n
                h=ys+i*(ye-ys)/n
                call panel_adaptive(l,h,w,clk,rel,lf,lk,right,tol*.4_dp/n,0,piece,e,calls,ok)
                total=total+piece
                err=err+e
            end do
        end do
        do i=1,size(k)
            if (.not. valid(i)) cycle
            h=df*(norm(i)*total(i)+max(0._dp,side(i)*(f-k(i))))
            out(i)=vg_result(h,df*norm(i)*(err+tail),qf_no_convergence,calls)
            if (err+tail<=tol) out(i)%status=qf_ok
        end do
    end function variance_gamma_discount_strip

    pure elemental real(dp) function pure_gamma_price(side,log_fk,f,k,df,shape,shift,log_rate) result(price)
        integer, intent(in) :: side
        real(dp), intent(in) :: log_fk,f,k,df,shape,shift,log_rate
        real(dp) :: z,p0,q0,p1,q1
        if (abs(shift)<=tiny(1._dp)*128) then
            price=df*max(0._dp,side*(f-k))
            return
        end if
        z=(-log_fk-shape*log_rate)/shift
        call gamma_pair(shape,z,p0,q0)
        call gamma_pair(shape,z*(1-shift),p1,q1)
        ! The first moment uses the Gamma law tilted by the stock.
        if (shift>0) then
            if (side==qf_call) then
                price=df*max(0._dp,f*q1-k*q0)
            else
                price=df*max(0._dp,k*p0-f*p1)
            end if
        else
            if (side==qf_call) then
                price=df*max(0._dp,f*p1-k*p0)
            else
                price=df*max(0._dp,k*q0-f*q1)
            end if
        end if
    end function pure_gamma_price

    pure elemental real(dp) function log_one_minus(x) result(v)
        real(dp), intent(in) :: x
        if (abs(x)<1.e-3_dp) then
            v=-x*(1+x*(.5_dp+x*(1._dp/3+x*(.25_dp+x*(.2_dp+x/6)))))
        else
            v=log(1-x)
        end if
    end function log_one_minus

    pure elemental real(dp) function deviance(x) result(v)
        real(dp), intent(in) :: x
        if (abs(x)<.01_dp) then
            v=x*x*(.5_dp+x*(1._dp/6+x*(1._dp/24+x*(1._dp/120+x*(1._dp/720+x/5040)))))
        else
            v=exp(x)-1-x
        end if
    end function deviance

    pure elemental real(dp) function clock_edge(shape,limit,sign) result(edge)
        real(dp), intent(in) :: shape,limit
        integer, intent(in) :: sign
        real(dp) :: a,b,x
        integer :: j
        a=0
        b=min(1._dp,sqrt(2*limit/shape))
        do while (shape*deviance(sign*b)<limit)
            b=b*2
        end do
        do j=1,56
            x=(a+b)/2
            if (shape*deviance(sign*x)<limit) then
                a=x
            else
                b=x
            end if
        end do
        edge=sign*b
    end function clock_edge

    pure recursive subroutine panel_adaptive(l,h,w,c,m,lf,lk,right,tol,depth,value,err,calls,ok)
        real(dp), intent(in) :: l,h,w,m(:),lf(:),lk(:),tol
        type(vg_clock), intent(in) :: c
        integer, intent(in) :: right(:),depth
        real(dp), intent(out) :: value(:),err
        integer, intent(inout) :: calls
        logical, intent(out) :: ok
        real(dp) :: low(size(m)),a,b,e2
        logical :: other
        call panel(x8,w8,l,h,w,c,m,lf,lk,right,low)
        call panel(x16,w16,l,h,w,c,m,lf,lk,right,value)
        calls=calls+24
        err=maxval(abs(value-low))
        ok=err<=tol
        if (ok .or. depth>=16 .or. calls>=300000) return
        a=(l+h)/2
        b=tol/2
        call panel_adaptive(l,a,w,c,m,lf,lk,right,b,depth+1,value,err,calls,ok)
        call panel_adaptive(a,h,w,c,m,lf,lk,right,b,depth+1,low,e2,calls,other)
        value=value+low
        err=err+e2
        ok=ok.and.other
    end subroutine panel_adaptive

    pure subroutine panel(x,weights,l,h,w,c,m,lf,lk,right,value)
        real(dp), intent(in) :: x(:),weights(:),l,h,w,m(:),lf(:),lk(:)
        type(vg_clock), intent(in) :: c
        integer, intent(in) :: right(:)
        real(dp), intent(out) :: value(:)
        integer :: i,j,sgn
        real(dp) :: xx,z,d1,d0,sd,mid,hl,log_scale,lm
        value=0
        mid=(h+l)/2
        hl=(h-l)/2
        log_scale=c%center-log(w)
        do j=1,size(x)
            do sgn=-1,1,2
                xx=(mid+sgn*x(j)*hl)/w
                z=c%shape*exp(xx)
                d0=log_scale-c%shape*deviance(xx)
                d1=log_scale-c%shape*deviance(xx+c%log_rate)
                sd=c%sigma*sqrt(c%nu*z)
                lm=c%shape*c%log_rate+c%shift*z
                do i=1,size(m)
                    if (right(i)==0) cycle
                    value(i)=value(i)+hl*weights(j)*weighted_black(right(i),m(i)+lm,lf(i)+d1,lk(i)+d0,sd)
                end do
            end do
        end do
    end subroutine panel

    pure elemental real(dp) function weighted_black(side,m,lf,lk,sd) result(p)
        integer, intent(in) :: side
        real(dp), intent(in) :: m,lf,lk,sd
        real(dp) :: f,k,up,d1,d2
        up=max(lf,lk)
        f=exp(min(0._dp,m))
        k=exp(min(0._dp,-m))
        if (abs(m)<225 .and. sd<=32) then
            p=black_price(side,f,k,1._dp,sd)
        else if (sd<1.e-100_dp) then
            p=max(0._dp,side*(f-k))
        else
            d1=m/sd+sd/2
            d2=m/sd-sd/2
            p=max(0._dp,side*(f*erfc(-side*d1/root2)-k*erfc(-side*d2/root2))/2)
        end if
        p=p*exp(up)
    end function weighted_black
end module qf_variance_gamma

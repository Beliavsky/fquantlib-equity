! QuantLib 1.44 NormalCLVModel and GBSMRNDCalculator, adapted to a native API.
! Copyright (C) 2016, 2017 Klaus Spanderen. See licenses/quantlib-normal-clv.txt.
module qf_normal_clv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,normal_quantile
    implicit none
    private
    integer, parameter :: max_nodes=16
    real(dp), parameter :: invsqrt2=1/sqrt(2._dp),ipdf=1/sqrt(2*acos(-1._dp)),cut=12
    type, public :: normal_clv_model
        private
        real(dp), allocatable :: t(:),z(:),q(:,:)
    end type
    type, public :: normal_clv_slice
        private
        integer :: n=0
        real(dp) :: c(0:max_nodes-1)=0
        real(dp) :: turn(max_nodes)=0
        integer :: nturn=0
    end type
    type, public :: normal_clv_diagnostic
        real(dp) :: implied_forward,forward_gap,negative_probability,fold_probability
        integer :: status
    end type
    type, public :: normal_clv_price_result
        real(dp) :: price,tail_bound
        integer :: status
    end type
    abstract interface
        pure real(dp) function clv_black_vol(t,k)
            import dp
            real(dp), intent(in) :: t,k
        end function
    end interface
    public :: normal_clv_nodes,make_normal_clv,make_normal_clv_smile,normal_clv_prepare
    public :: normal_clv_map,normal_clv_price,normal_clv_check,normal_clv_conditional_mean,normal_clv_smile_cdf
contains
    pure elemental real(dp) function ncdf(x) result(p)
        real(dp), intent(in) :: x
        p=.5_dp*erfc(-x*invsqrt2)
    end function ncdf

    pure elemental real(dp) function npdf(x) result(p)
        real(dp), intent(in) :: x
        p=ipdf*exp(-.5_dp*x*x)
    end function npdf

    pure subroutine normal_clv_nodes(order,z,status,upper_probability)
        integer, intent(in) :: order
        real(dp), allocatable, intent(out) :: z(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: upper_probability
        real(dp) :: lo,hi,mid,bound,pv
        integer :: j,i,step,count
        status=qf_invalid
        if (order<2.or.order>max_nodes) return
        if (present(upper_probability)) then
            if (.not.ieee_is_finite(upper_probability)) return
            if (upper_probability<.55_dp.or.upper_probability>1-1.e-12_dp) return
        end if
        allocate(z(order))
        ! Eigenvalues of the probabilists' Hermite Jacobi matrix:
        ! zero diagonal and off-diagonals sqrt(i). Count via Sturm pivots.
        bound=2*sqrt(real(order,dp))+1
        do j=order/2+1,order
            lo=0
            hi=bound
            do step=1,64
                mid=(lo+hi)/2
                pv=-mid
                if (abs(pv)<1.e-100_dp) pv=-1.e-100_dp
                count=merge(1,0,pv<0)
                do i=1,order-1
                    pv=-mid-i/pv
                    if (abs(pv)<1.e-100_dp) pv=-1.e-100_dp
                    if (pv<0) count=count+1
                end do
                if (count<j) then
                    lo=mid
                else
                    hi=mid
                end if
            end do
            z(j)=(lo+hi)/2
            z(order+1-j)=-z(j)
        end do
        if (mod(order,2)==1) z((order+1)/2)=0
        if (present(upper_probability)) z=z*(normal_quantile(upper_probability)/z(order))
        status=qf_ok
    end subroutine normal_clv_nodes

    pure subroutine make_normal_clv(times,quantiles,model,status,upper_probability)
        real(dp), intent(in) :: times(:),quantiles(:,:)
        type(normal_clv_model), intent(out) :: model
        integer, intent(out) :: status
        real(dp), intent(in), optional :: upper_probability
        integer :: n
        status=qf_invalid
        if (size(times)<1.or.size(times)>128.or.size(quantiles,2)/=size(times)) return
        if (.not.all(ieee_is_finite(times)).or..not.all(ieee_is_finite(quantiles))) return
        if (any(times<=0).or.any(times>100).or.any(times(2:)<=times(:size(times)-1))) return
        if (any(quantiles<1.e-30_dp).or.any(quantiles>1.e30_dp)) return
        n=size(quantiles,1)
        if (n<2.or.n>max_nodes) return
        if (any(quantiles(2:,:)<=quantiles(:n-1,:))) return
        call normal_clv_nodes(n,model%z,status,upper_probability)
        if (status/=qf_ok) return
        model%t=times
        model%q=quantiles
    end subroutine make_normal_clv

    ! QuantLib's Black smile probability, with its relative strike bump.
    pure real(dp) function normal_clv_smile_cdf(t,f,k,vol) result(value)
        real(dp), intent(in) :: t,f,k
        procedure(clv_black_vol) :: vol
        real(dp) :: sd(3),root,d2,slope,h
        value=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([t,f,k]))) return
        if (t<1.e-12_dp.or.t>100.or.min(f,k)<1.e-30_dp.or.max(f,k)>1.e30_dp) return
        root=sqrt(t)
        h=.001_dp*k
        sd=[vol(t,k-h),vol(t,k),vol(t,k+h)]*root
        if (.not.all(ieee_is_finite(sd))) return
        if (minval(sd)<1.e-8_dp.or.maxval(sd)>10) return
        d2=log(f/k)/sd(2)-.5_dp*sd(2)
        slope=(sd(3)-sd(1))/.002_dp
        value=ncdf(-d2)+npdf(d2)*slope
    end function normal_clv_smile_cdf

    pure subroutine make_normal_clv_smile(times,forwards,lower,upper,order,vol,model,status,upper_probability)
        real(dp), intent(in) :: times(:),forwards(:),lower(:),upper(:)
        integer, intent(in) :: order
        procedure(clv_black_vol) :: vol
        type(normal_clv_model), intent(out) :: model
        integer, intent(out) :: status
        real(dp), intent(in), optional :: upper_probability
        real(dp), allocatable :: z(:),q(:,:)
        real(dp) :: a,b,h,ca,cb,target,cm,mid,prev,loglo,loghi,p
        integer :: n,i,j,it,st
        n=size(times)
        status=qf_invalid
        if (n<1.or.n>128.or.size(forwards)/=n.or.size(lower)/=n.or.size(upper)/=n) return
        if (.not.all(ieee_is_finite([times,forwards,lower,upper]))) return
        if (any(times<1.e-12_dp).or.any(times>100).or.any(times(2:)<=times(:n-1))) return
        if (any(lower<1.e-30_dp).or.any(upper>1.e30_dp).or.any(lower>=forwards).or.any(forwards>=upper)) return
        call normal_clv_nodes(order,z,st,upper_probability)
        if (st/=qf_ok) return
        allocate(q(order,n))
        status=qf_no_convergence
        do j=1,n
            loglo=log(lower(j))
            loghi=log(upper(j))
            h=(loghi-loglo)/128
            prev=-1
            do i=0,128
                mid=loglo+i*h
                p=normal_clv_smile_cdf(times(j),forwards(j),exp(mid),vol)
                if (.not.ieee_is_finite(p)) return
                ! Detect sampled CDF violations, not a proof of no arbitrage.
                if (p< -1.e-8_dp.or.p>1+1.e-8_dp.or.p<prev-1.e-8_dp) return
                if (i==0) ca=p
                prev=p
            end do
            cb=prev
            do i=1,order
                target=ncdf(z(i))
                if (target<=ca.or.target>=cb) return
                a=loglo
                b=loghi
                do it=1,64
                    mid=(a+b)/2
                    cm=normal_clv_smile_cdf(times(j),forwards(j),exp(mid),vol)
                    if (.not.ieee_is_finite(cm)) return
                    if (cm<target) then
                        a=mid
                    else
                        b=mid
                    end if
                    if (b-a<2.e-14_dp) exit
                end do
                q(i,j)=exp((a+b)/2)
            end do
        end do
        call make_normal_clv(times,q,model,status,upper_probability)
    end subroutine make_normal_clv_smile

    pure subroutine normal_clv_prepare(model,t,slice,status)
        type(normal_clv_model), intent(in) :: model
        real(dp), intent(in) :: t
        type(normal_clv_slice), intent(out) :: slice
        integer, intent(out) :: status
        real(dp) :: d(max_nodes),w,den
        integer :: i,j,n,nm,lo,hi,mid
        status=qf_invalid
        if (.not.allocated(model%t).or..not.ieee_is_finite(t)) return
        nm=size(model%t)
        if (t<model%t(1).or.t>model%t(nm)) return
        n=size(model%z)
        if (nm==1) then
            d(:n)=model%q(:,1)
        else
            lo=1
            hi=nm
            do while (hi-lo>1)
                mid=(hi+lo)/2
                if (t>=model%t(mid)) then
                    lo=mid
                else
                    hi=mid
                end if
            end do
            w=(t-model%t(lo))/(model%t(hi)-model%t(lo))
            d(:n)=(1-w)*model%q(:,lo)+w*model%q(:,hi)
        end if
        do j=1,n-1
            do i=n,j+1,-1
                den=model%z(i)-model%z(i-j)
                d(i)=(d(i)-d(i-1))/den
            end do
        end do
        ! Convert to monomials once, then compute derivative root partitions.
        slice%n=n
        slice%c(0)=d(n)
        do i=n-1,1,-1
            slice%c(1:n-i)=slice%c(0:n-i-1)-model%z(i)*slice%c(1:n-i)
            slice%c(0)=d(i)-model%z(i)*slice%c(0)
        end do
        if (.not.all(ieee_is_finite(slice%c))) then
            slice%n=0
            status=qf_no_convergence
            return
        end if
        call isolate(derivative(slice%c,n),-cut,cut,slice%turn,slice%nturn)
        status=qf_ok
    end subroutine normal_clv_prepare

    pure elemental real(dp) function normal_clv_map(slice,z) result(v)
        type(normal_clv_slice), intent(in) :: slice
        real(dp), intent(in) :: z
        v=ieee_value(0._dp,ieee_quiet_nan)
        if (slice%n==0.or..not.ieee_is_finite(z)) return
        if (abs(z)>100) return
        v=evaluate(slice%c(:slice%n-1),z)
    end function normal_clv_map

    pure real(dp) function evaluate(c,z) result(v)
        real(dp), intent(in) :: c(0:),z
        integer :: i
        v=0
        do i=ubound(c,1),0,-1
            v=v*z+c(i)
        end do
    end function evaluate

    pure function derivative(c,n) result(d)
        real(dp), intent(in) :: c(0:)
        integer, intent(in) :: n
        real(dp) :: d(0:max(0,n-2))
        integer :: i
        d=0
        do i=1,n-1
            d(i-1)=i*c(i)
        end do
    end function derivative

    pure recursive subroutine isolate(c,a,b,roots,n)
        real(dp), intent(in) :: c(0:),a,b
        real(dp), intent(out) :: roots(:)
        integer, intent(out) :: n
        real(dp) :: critical(max_nodes)
        integer :: neff,m
        n=0
        roots=0
        neff=size(c)
        do while (neff>1)
            if (c(neff-1)/=0) exit
            neff=neff-1
        end do
        if (neff==1) return
        if (neff==2) then
            if (abs(c(0))>max(abs(a),abs(b))*abs(c(1))) return
            critical(1)=-c(0)/c(1)
            if (critical(1)<=a.or.critical(1)>=b) return
            roots(1)=critical(1)
            n=1
            return
        end if
        call isolate(derivative(c,neff),a,b,critical,m)
        call crossings(c(:neff-1),a,b,critical(:m),roots,n)
    end subroutine isolate

    pure subroutine crossings(c,a,b,critical,roots,n)
        real(dp), intent(in) :: c(0:),a,b,critical(:)
        real(dp), intent(out) :: roots(:)
        integer, intent(out) :: n
        real(dp) :: edge(0:size(critical)+1),left,right,fl,fr,mid,fm
        integer :: i,iter
        n=0
        roots=0
        edge=[a,critical,b]
        do i=1,ubound(edge,1)
            left=edge(i-1)
            right=edge(i)
            fl=evaluate(c,left)
            fr=evaluate(c,right)
            if (fl==0.and.i>1) then
                n=n+1
                roots(n)=left
            end if
            if ((fl<0.and.fr>0).or.(fl>0.and.fr<0)) then
                do iter=1,64
                    mid=(left+right)/2
                    fm=evaluate(c,mid)
                    if (fm==0.or.right-left<4.e-14_dp) exit
                    if ((fl<0).eqv.(fm<0)) then
                        left=mid
                    else
                        right=mid
                    end if
                end do
                n=n+1
                roots(n)=mid
            end if
        end do
    end subroutine crossings

    pure function gaussian_interval(a,b,n) result(m)
        real(dp), intent(in) :: a,b
        integer, intent(in) :: n
        real(dp) :: m(0:n-1),fa,fb
        integer :: i
        fa=npdf(a)
        fb=npdf(b)
        if (a>=0) then
            m(0)=ncdf(-a)-ncdf(-b)
        else
            m(0)=ncdf(b)-ncdf(a)
        end if
        if (n<2) return
        m(1)=fa-fb
        do i=2,n-1
            m(i)=a**(i-1)*fa-b**(i-1)*fb+(i-1)*m(i-2)
        end do
    end function gaussian_interval

    pure function gaussian_tail(n) result(m)
        integer, intent(in) :: n
        real(dp) :: m(0:n-1),phi
        integer :: i
        m(0)=ncdf(-cut)
        if (n<2) return
        phi=npdf(cut)
        m(1)=phi
        do i=2,n-1
            m(i)=cut**(i-1)*phi+(i-1)*m(i-2)
        end do
    end function gaussian_tail

    pure elemental function normal_clv_price(side,slice,k,discount) result(out)
        integer, intent(in) :: side
        type(normal_clv_slice), intent(in) :: slice
        real(dp), intent(in) :: k,discount
        type(normal_clv_price_result) :: out
        real(dp) :: c(0:max_nodes-1),zero(max_nodes),edge(0:max_nodes+1),v,part,nan
        integer :: n,nz,j
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=normal_clv_price_result(nan,nan,qf_invalid)
        if (slice%n==0.or.(side/=qf_call.and.side/=qf_put)) return
        if (.not.all(ieee_is_finite([k,discount]))) return
        if (k<0.or.k>1.e30_dp.or.discount<=0.or.discount>1.e20_dp) return
        n=slice%n
        c(:n-1)=side*slice%c(:n-1)
        c(0)=c(0)-side*k
        call crossings(c(:n-1),-cut,cut,slice%turn(:slice%nturn),zero,nz)
        edge(:nz+1)=[-cut,zero(:nz),cut]
        v=0
        do j=1,nz+1
            if (evaluate(c(:n-1),(edge(j-1)+edge(j))/2)<=0) cycle
            part=dot_product(c(:n-1),gaussian_interval(edge(j-1),edge(j),n))
            v=v+max(0._dp,part)
        end do
        out=normal_clv_price_result(discount*v,2*discount*dot_product(abs(c(:n-1)),gaussian_tail(n)),qf_ok)
    end function normal_clv_price

    pure elemental function normal_clv_check(slice,forward) result(out)
        type(normal_clv_slice), intent(in) :: slice
        real(dp), intent(in) :: forward
        type(normal_clv_diagnostic) :: out
        integer :: i,nz,n
        real(dp) :: nan,mean,moment,neg,fold,zero(max_nodes),edge(0:max_nodes+1)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=normal_clv_diagnostic(nan,nan,nan,nan,qf_invalid)
        if (slice%n==0.or..not.ieee_is_finite(forward)) return
        if (forward<=0.or.forward>1.e30_dp) return
        n=slice%n
        mean=slice%c(0)
        moment=1
        do i=2,n-1,2
            moment=moment*(i-1)
            mean=mean+slice%c(i)*moment
        end do
        call crossings(slice%c(:n-1),-cut,cut,slice%turn(:slice%nturn),zero,nz)
        edge(:nz+1)=[-cut,zero(:nz),cut]
        neg=0
        do i=1,nz+1
            if (normal_clv_map(slice,(edge(i-1)+edge(i))/2)>=0) cycle
            neg=neg+probability(edge(i-1),edge(i))
        end do
        nz=slice%nturn
        edge(:nz+1)=[-cut,slice%turn(:nz),cut]
        fold=0
        do i=1,nz+1
            if (evaluate(derivative(slice%c,n),(edge(i-1)+edge(i))/2)>=0) cycle
            fold=fold+probability(edge(i-1),edge(i))
        end do
        out=normal_clv_diagnostic(mean,mean-forward,neg,fold,qf_ok)
    end function normal_clv_check

    pure elemental real(dp) function probability(a,b) result(p)
        real(dp), intent(in) :: a,b
        if (a>=0) then
            p=ncdf(-a)-ncdf(-b)
        else
            p=ncdf(b)-ncdf(a)
        end if
    end function probability

    pure elemental real(dp) function normal_clv_conditional_mean(slice,z,corr) result(v)
        ! Diagnostic only: conditional Gaussian polynomial moments, not a
        ! martingale correction or an early-exercise pricing routine.
        type(normal_clv_slice), intent(in) :: slice
        real(dp), intent(in) :: z,corr
        real(dp) :: old,new,mid,var,p
        integer :: i
        v=ieee_value(0._dp,ieee_quiet_nan)
        if (slice%n==0.or..not.all(ieee_is_finite([corr,z]))) return
        if (abs(corr)>1.or.abs(z)>12) return
        mid=corr*z
        var=(1-corr)*(1+corr)
        old=1
        new=mid
        v=slice%c(0)+slice%c(1)*mid
        do i=2,slice%n-1
            p=mid*new+(i-1)*var*old
            v=v+slice%c(i)*p
            old=new
            new=p
        end do
    end function normal_clv_conditional_mean
end module qf_normal_clv

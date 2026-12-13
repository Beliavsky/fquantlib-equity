! QuantLib 1.44 ChoiBasketEngine / SingleFactorBsmBasketEngine, long-only subset.
! Copyright (C) 2024 Klaus Spanderen. See licenses/quantlib-choi-basket.txt.
module qf_choi_basket
    use iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,black_price
    use qf_choi_math, only: symmetric_eigensystem,hermite
    implicit none
    private
    integer, parameter, public :: choi_max_assets=5, choi_singular=67
    integer, parameter :: max_order=64
    real(dp), parameter :: invroot2=1/sqrt(2.0_dp), tol=100*sqrt(epsilon(1.0_dp))
    type, public :: choi_basket_result
        real(dp) :: price, raw_price
        integer :: status
    end type
    type, public :: choi_basket_stats
        real(dp) :: forward, quadrature_forward, effective_effort
        integer :: nodes, orders(choi_max_assets-1), status
        logical :: sign_repair, order_reduced, exact
    end type
    public :: european_choi_basket_strip
contains
    pure elemental real(dp) function cdf(x)
        real(dp), intent(in) :: x
        cdf=.5_dp*erfc(-x*invroot2)
    end function cdf

    pure subroutine conditional(a,b,k,side,price,delta)
        real(dp), intent(in) :: a(:),b(:),k
        integer, intent(in) :: side
        real(dp), intent(out) :: price,delta(:)
        real(dp) :: low,hi,z,err,deriv,new,w(size(a)),x
        integer :: i

        low=-40
        hi=40
        if (sum(a*exp(b*(low-b/2)))>=k) then
            price=0.0_dp
            delta=0.0_dp
            if (side==qf_call) then
                price=max(0.0_dp,sum(a)-k)
                delta=1.0_dp
            end if
            return
        end if
        if (sum(a*exp(b*(hi-b/2)))<=k) then
            price=0.0_dp
            delta=0.0_dp
            if (side==qf_put) then
                price=max(0.0_dp,k-sum(a))
                delta=-1.0_dp
            end if
            return
        end if
        z=0
        do i=1,100
            w=a*exp(b*(z-b/2))
            err=sum(w)-k
            if (abs(err)<4*epsilon(1.0_dp)*k .or. hi-low<2.e-13_dp) exit
            if (err>0) then
                hi=z
            else
                low=z
            end if
            deriv=sum(b*w)
            new=(low+hi)/2
            if (deriv>1.e-100_dp) then
                x=z-err/deriv
                if (x>low .and. x<hi) new=x
            end if
            z=new
        end do
        delta=side*cdf(side*(b-z))
        price=max(0.0_dp,sum(a*delta)-side*k*cdf(-side*z))
    end subroutine conditional

    pure subroutine european_choi_basket_strip(forwards,vols,holdings,correlation,maturity,discount,side,strike, &
            effort,budget,control_variate,out,stats)
        real(dp), intent(in) :: forwards(:),vols(:),holdings(:),correlation(:,:),maturity,discount,strike(:),effort
        integer, intent(in) :: side(:),budget
        logical, intent(in) :: control_variate
        type(choi_basket_result), intent(out) :: out(:)
        type(choi_basket_stats), intent(out) :: stats
        real(dp) :: nan,f(choi_max_assets),sd(choi_max_assets),sig(choi_max_assets,choi_max_assets)
        real(dp) :: u(choi_max_assets,choi_max_assets),eig(choi_max_assets),c(choi_max_assets,choi_max_assets)
        real(dp) :: f0,scale,fixed,alpha,b(choi_max_assets),q(choi_max_assets),g(choi_max_assets),kd(size(out))
        real(dp) :: a(choi_max_assets),dlt(choi_max_assets),ch(choi_max_assets,choi_max_assets)
        real(dp) :: fac(choi_max_assets,choi_max_assets-1),sv(choi_max_assets-1),shift(choi_max_assets)
        real(dp) :: ax(max_order,choi_max_assets-1),aw(max_order,choi_max_assets-1),x(choi_max_assets-1)
        real(dp) :: forward_ratio(choi_max_assets),hedge(choi_max_assets,size(out))
        real(dp) :: raw(size(out)),covtol,rt,lam,nodes,weight,p,z,fcap,val
        integer :: n0,n,d,i,j,k,l,st,pos(choi_max_assets),order(choi_max_assets-1),idx(choi_max_assets-1)
        logical :: good,flip,valid(size(out))

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out=choi_basket_result(nan,nan,qf_invalid)
        stats=choi_basket_stats(nan,nan,0.0_dp,0,[0,0,0,0],qf_invalid,.false.,.false.,.false.)
        n0=size(forwards)
        if (n0<1 .or. n0>choi_max_assets .or. size(vols)/=n0 .or. size(holdings)/=n0) return
        if (any(shape(correlation)/=n0)) return
        if (size(out)/=size(strike) .or. size(out)/=size(side) .or. size(out)<1 .or. size(out)>4096) return
        if (.not. all(ieee_is_finite([forwards,vols,holdings,maturity,discount,effort]))) return
        if (.not. all(ieee_is_finite(correlation))) return
        if (any(forwards<1.e-12_dp) .or. any(forwards>1.e12_dp)) return
        if (any(holdings<0) .or. maxval(holdings)>1.e6_dp .or. .not. any(holdings>0)) return
        if (maturity<0 .or. maturity>100 .or. any(vols<0) .or. any(vols>10)) return
        if (discount<1.e-12_dp .or. discount>1.e12_dp .or. effort<=0 .or. effort>1.e4_dp) return
        if (budget<1 .or. budget>200000 .or. int(size(out),int64)*budget>10000000_int64) return
        if (maxval(abs(correlation))>1 .or. maxval(abs(correlation-transpose(correlation)))>2.e-14_dp) return
        if (any(abs([(correlation(i,i),i=1,n0)]-1)>2.e-14_dp)) return
        c(:n0,:n0)=.5_dp*(correlation+transpose(correlation))
        do i=1,n0
            c(i,i)=1.0_dp
        end do
        call symmetric_eigensystem(c(:n0,:n0),eig(:n0),u(:n0,:n0),good)
        if (.not. good .or. minval(eig(:n0))< -64*epsilon(1.0_dp)*n0) return

        valid=.false.
        do j=1,size(out)
            if (.not. ieee_is_finite(strike(j))) cycle
            valid(j)=(side(j)==qf_call .or. side(j)==qf_put) .and. strike(j)>=1.e-12_dp .and. strike(j)<=1.e20_dp
        end do
        if (.not. any(valid)) return
        rt=sqrt(maturity)
        if (any(vols*rt>5)) return
        f0=sum(forwards*holdings)
        if (f0<1.e-100_dp) return
        stats%forward=f0
        fixed=sum(forwards*holdings,mask=vols*rt<=0)
        n=0
        do i=1,n0
            if (holdings(i)==0 .or. vols(i)*rt<=0) cycle
            n=n+1
            pos(n)=i
            f(n)=holdings(i)*forwards(i)/f0
            sd(n)=vols(i)*rt
        end do
        kd=0
        do i=1,size(out)
            if (valid(i)) kd(i)=(strike(i)-fixed)/f0
        end do
        stats%status=qf_ok
        if (n==0) then
            do j=1,size(out)
                if (.not. valid(j)) cycle
                p=discount*max(0.0_dp,side(j)*(f0-strike(j)))
                out(j)=choi_basket_result(p,p,qf_ok)
            end do
            stats%exact=.true.
            stats%quadrature_forward=f0
            return
        end if
        c(:n,:n)=correlation(pos(:n),pos(:n))
        do i=1,n
            c(i,i)=1
        end do
        scale=discount*f0
        if (all(c(:n,:n)==1)) then
            do j=1,size(out)
                if (.not. valid(j)) cycle
                if (kd(j)<=0) then
                    p=max(0.0_dp,side(j)*(f0-strike(j)))*discount
                else
                    call conditional(f(:n),sd(:n),kd(j),side(j),p,dlt(:n))
                    p=p*scale
                end if
                out(j)=choi_basket_result(p,p,qf_ok)
            end do
            stats%exact=.true.
            stats%quadrature_forward=f0
            return
        end if
        if (n==2) then
            if (c(1,2)==-1 .and. sd(1)==sd(2) .and. f(1)==f(2)) then
                ! Equal two-name rank-one cosh basket. Its weighted linear
                ! variance vanishes but the lognormal basket is not constant.
                fcap=sum(f(:2))*exp(-sd(1)**2/2)
                do j=1,size(out)
                    if (.not. valid(j)) cycle
                    val=sum(f(:2))-kd(j)
                    if (kd(j)<=fcap) then
                        p=max(0.0_dp,side(j)*val)
                    else
                        z=acosh(kd(j)/fcap)/sd(1)
                        p=sum(f(:2))*(cdf(sd(1)-z)+cdf(-sd(1)-z))-2*kd(j)*cdf(-z)
                        if (side(j)==qf_put) p=p-val
                    end if
                    p=scale*max(0.0_dp,p)
                    out(j)=choi_basket_result(p,p,qf_ok)
                end do
                stats%exact=.true.
                stats%quadrature_forward=f0
                return
            end if
        end if
        ! Cholesky in correlation units to avoid discarding low-vol names.
        ch=0
        do j=1,n
            p=c(j,j)-sum(ch(j,:j-1)**2)
            if (p<=64*epsilon(1.0_dp)) then
                stats%status=choi_singular
                where(valid) out%status=choi_singular
                return
            end if
            ch(j,j)=sqrt(p)
            do i=j+1,n
                ch(i,j)=(c(i,j)-dot_product(ch(i,:j-1),ch(j,:j-1)))/ch(j,j)
            end do
        end do
        do i=1,n
            ch(i,:n)=ch(i,:n)*sd(i)
            sig(i,:n)=sd(i)*c(i,:n)*sd(:n)
        end do
        g(:n)=f(:n)/norm2(f(:n))
        b(:n)=matmul(sig(:n,:n),g(:n))
        p=dot_product(g(:n),b(:n))
        if (p<=0) then
            stats%status=choi_singular
            where(valid) out%status=choi_singular
            return
        end if
        b(:n)=b(:n)/sqrt(p)
        flip=any(b(:n)<tol*sd(:n))
        stats%sign_repair=flip
        if (flip) then
            where (b(:n)<tol*sd(:n)) b(:n)=tol*sd(:n)
            do i=1,n
                q(i)=(b(i)-dot_product(ch(i,:i-1),q(:i-1)))/ch(i,i)
            end do
            b(:n)=b(:n)/norm2(q(:n))
        end if
        alpha=dot_product(g(:n),b(:n))
        d=n-1
        covtol=128*epsilon(1.0_dp)*maxval(abs(sig(:n,:n)))
        do i=1,n
            sig(:n,i)=sig(:n,i)-b(:n)*b(i)
        end do
        call symmetric_eigensystem(sig(:n,:n),eig(:n),u(:n,:n),good)
        stats%status=qf_no_convergence
        where(valid) out%status=qf_no_convergence
        if (.not. good .or. minval(eig(:n))< -covtol .or. alpha<=0) return
        sv(:d)=sqrt(max(0.0_dp,eig(:d)))
        do i=1,d
            fac(:n,i)=u(:n,i)*sv(i)
        end do
        shift(:n)=sum(fac(:n,:d)**2,dim=2)/2
        lam=effort
        do i=1,400
            order(:d)=nint(min(real(max_order+1,dp),1+lam*sv(:d)/alpha))
            nodes=product(real(order(:d),dp))
            if (nodes<=budget .and. all(order(:d)<=max_order)) exit
            lam=.90_dp*lam
        end do
        if (i>400) return
        stats%effective_effort=lam
        stats%order_reduced=i>1
        stats%orders(:d)=order(:d)
        stats%nodes=int(nodes)
        do i=1,d
            k=order(i)
            call hermite(k,ax(:k,i),aw(:k,i),good)
            if (.not. good) return
        end do
        raw=0
        forward_ratio=0
        hedge=0
        idx=1
        do l=1,stats%nodes
            weight=1
            do i=1,d
                x(i)=ax(idx(i),i)
                weight=weight*aw(idx(i),i)
            end do
            q(:n)=exp(matmul(fac(:n,:d),x(:d))-shift(:n))
            forward_ratio(:n)=forward_ratio(:n)+weight*q(:n)
            a(:n)=q(:n)*f(:n)
            do j=1,size(out)
                if (.not. valid(j) .or. kd(j)<=0) cycle
                call conditional(a(:n),b(:n),kd(j),side(j),p,dlt(:n))
                raw(j)=raw(j)+weight*p
                if (control_variate) hedge(:n,j)=hedge(:n,j)+weight*q(:n)*dlt(:n)
            end do
            do i=1,d
                idx(i)=idx(i)+1
                if (idx(i)<=order(i)) exit
                idx(i)=1
            end do
        end do
        stats%quadrature_forward=fixed+f0*dot_product(f(:n),forward_ratio(:n))
        stats%status=qf_ok
        do j=1,size(out)
            if (.not. valid(j)) cycle
            st=qf_ok
            if (kd(j)<=0) raw(j)=max(0.0_dp,side(j)*(f0-strike(j)))/f0
            p=raw(j)
            if (control_variate) p=p-sum(hedge(:n,j)*f(:n)*(forward_ratio(:n)-1))
            if (p<0) st=qf_no_convergence
            out(j)=choi_basket_result(scale*p,scale*raw(j),st)
        end do
    end subroutine european_choi_basket_strip
end module qf_choi_basket

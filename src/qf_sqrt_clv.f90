! SquareRootCLVModel adapted from QuantLib 1.44. Copyright (C) 2016 Klaus Spanderen.
! See licenses/quantlib-sqrt-clv.txt.
module qf_sqrt_clv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put
    use qf_cev, only: poisson_gamma
    use qf_gamma_probability, only: gamma_pair
    use qf_normal_clv, only: normal_clv_smile_cdf
    implicit none
    private
    integer, parameter :: cap=9
    type, public :: sqrt_clv_kernel
        real(dp) :: kappa,theta,sigma,x0
    end type
    type, public :: sqrt_clv_model
        private
        type(sqrt_clv_kernel) :: k
        real(dp), allocatable :: times(:),coef(:,:)
    end type
    type, public :: sqrt_clv_slice
        private
        integer :: n=0,nturn=0
        real(dp) :: df=0,ncp=0,mu=0,sd=0,lo=0,hi=0
        real(dp) :: c(0:cap-1)=0,turn(cap)=0
    end type
    type, public :: sqrt_clv_diagnostic
        real(dp) :: implied_forward,forward_gap,negative_probability,fold_probability,omitted_mass
        integer :: status
    end type
    type, public :: sqrt_clv_quote
        real(dp) :: price,tail_bound
        integer :: status
    end type
    abstract interface
        pure real(dp) function black_vol(t,k)
            import dp
            real(dp), intent(in) :: t,k
        end function black_vol
    end interface
    public :: sqrt_clv_nodes,fit_sqrt_clv,prepare_sqrt_clv,sqrt_clv_map,sqrt_clv_check,sqrt_clv_price
contains
    pure subroutine parameters(k,t,df,ncp,lambda,ok)
        type(sqrt_clv_kernel), intent(in) :: k
        real(dp), intent(in) :: t
        real(dp), intent(out) :: df,ncp,lambda
        logical, intent(out) :: ok
        real(dp) :: z,r
        ok=.false.
        df=0
        ncp=0
        lambda=0
        if (.not.all(ieee_is_finite([k%kappa,k%theta,k%sigma,k%x0,t]))) return
        if (t<1.e-7_dp.or.t>100.or.min(k%kappa,k%theta,k%sigma)<1.e-8_dp.or.k%x0<0) return
        if (max(k%kappa,k%theta,k%sigma,k%x0)>1.e4_dp) return
        z=k%kappa*t
        if (z<1.e-4_dp) then
            r=z*(1-z*(.5_dp-z*(1._dp/6-z/24)))
        else
            r=1-exp(-z)
        end if
        if (r<=0) return
        lambda=k%sigma*k%sigma*r/(4*k%kappa)
        df=4*k%theta*k%kappa/(k%sigma*k%sigma)
        ncp=k%x0*exp(-z)/lambda
        ok=df>=1._dp.and.df<=100.and.ncp<=120
    end subroutine parameters

    pure function moments(n,df,ncp,sd) result(m)
        integer, intent(in) :: n
        real(dp), intent(in) :: df,ncp,sd
        real(dp) :: m(0:n),c(0:n),fac
        integer :: i,j
        m=0
        c=0
        m(0)=1
        fac=1/sd
        do i=2,n
            fac=fac*2*(i-1)/sd
            c(i)=fac*(df+i*ncp)
            fac2: block
                real(dp) :: choose
                choose=real(i-1,dp)
                do j=2,i
                    m(i)=m(i)+choose*c(j)*m(i-j)
                    choose=choose*(i-j)/j
                end do
            end block fac2
        end do
    end function moments

    pure real(dp) function pmul(a,b,m) result(s)
        real(dp), intent(in) :: a(0:),b(0:),m(0:)
        integer :: i,j
        s=0
        do j=0,ubound(b,1)
            do i=0,ubound(a,1)
                s=s+a(i)*b(j)*m(i+j)
            end do
        end do
    end function pmul

    pure subroutine sqrt_clv_nodes(k,t,order,x,p,status,pmin,pmax)
        type(sqrt_clv_kernel), intent(in) :: k
        real(dp), intent(in) :: t
        integer, intent(in) :: order
        real(dp), allocatable, intent(out) :: x(:),p(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: pmin,pmax
        real(dp) :: df,ncp,lambda,mu,sd,m(0:2*cap),a(cap),b(cap),cur(0:cap),prev(0:cap),v(0:cap)
        real(dp) :: low,high,mid,s,pivot,bound,q,res
        integer :: i,j,it,count
        logical :: ok
        status=qf_invalid
        call parameters(k,t,df,ncp,lambda,ok)
        if (.not.ok.or.order<2.or.order>cap) return
        if (present(pmin)) then
            if (.not.ieee_is_finite(pmin)) return
            if (pmin<=0.or.pmin>=1) return
        end if
        if (present(pmax)) then
            if (.not.ieee_is_finite(pmax)) return
            if (pmax<=0.or.pmax>=1) return
        end if
        status=qf_no_convergence
        mu=df+ncp
        sd=sqrt(2*(df+2*ncp))
        m=moments(2*cap,df,ncp,sd)
        cur=0
        prev=0
        cur(0)=1
        b=0
        do i=1,order
            v=0
            v(1:i)=cur(:i-1)
            a(i)=pmul(v(:i),cur(:i-1),m)
            if (i==order) exit
            v(:i-1)=v(:i-1)-a(i)*cur(:i-1)
            if (i>1) v(:i-2)=v(:i-2)-b(i-1)*prev(:i-2)
            res=pmul(v(:i),v(:i),m)
            if (res<=0.or..not.ieee_is_finite(res)) return
            b(i)=sqrt(res)
            prev=cur
            cur=v/b(i)
        end do
        bound=maxval(abs(a(:order)))+2*maxval(abs(b(:order)))+1
        allocate(x(order),p(order))
        do j=1,order
            low=-bound
            high=bound
            do it=1,65
                mid=(low+high)/2
                pivot=a(1)-mid
                if (abs(pivot)<1.e-100_dp) pivot=-1.e-100_dp
                count=merge(1,0,pivot<0)
                do i=2,order
                    pivot=a(i)-mid-b(i-1)**2/pivot
                    if (abs(pivot)<1.e-100_dp) pivot=-1.e-100_dp
                    if (pivot<0) count=count+1
                end do
                if (count<j) then
                    low=mid
                else
                    high=mid
                end if
            end do
            x(j)=mu+sd*(low+high)/2
        end do
        if (x(1)<=0.or.any(x(2:)<=x(:order-1))) return
        low=x(1)
        high=x(order)
        if (present(pmin)) then
            call poisson_gamma(df/2,ncp/2,low/2,s,q)
            if (s<pmin) low=quantile(df,ncp,pmin)
        end if
        if (present(pmax)) then
            call poisson_gamma(df/2,ncp/2,high/2,s,q)
            if (s>pmax) high=quantile(df,ncp,pmax)
        end if
        if (low>=high) return
        ! Anchor the affine rescaling at the original lower endpoint.
        x=low+(x-x(1))*((high-low)/(x(order)-x(1)))
        do i=1,order
            call poisson_gamma(df/2,ncp/2,x(i)/2,p(i),q)
        end do
        if (p(1)<=0.or.p(order)>=1.or.any(p(2:)<=p(:order-1))) return
        status=qf_ok
    end subroutine sqrt_clv_nodes

    pure real(dp) function quantile(df,ncp,p) result(x)
        real(dp), intent(in) :: df,ncp,p
        real(dp) :: a,b,c,q
        integer :: i
        a=0
        b=df+ncp+60*sqrt(2*(df+2*ncp))+100
        do i=1,65
            x=(a+b)/2
            call poisson_gamma(df/2,ncp/2,x/2,c,q)
            if (c<p) then
                a=x
            else
                b=x
            end if
        end do
    end function quantile

    pure subroutine fit_sqrt_clv(k,times,f,lower,upper,order,vol,model,status,pmin,pmax)
        type(sqrt_clv_kernel), intent(in) :: k
        real(dp), intent(in) :: times(:),f(:),lower(:),upper(:)
        integer, intent(in) :: order
        procedure(black_vol) :: vol
        type(sqrt_clv_model), intent(out) :: model
        integer, intent(out) :: status
        real(dp), intent(in), optional :: pmin,pmax
        real(dp), allocatable :: x(:),p(:),coef(:,:)
        real(dp) :: dd,ncp,factor,a,b,e,pl,ph,y,prev,lo,hi
        real(dp) :: d(cap),grid(cap)
        integer :: n,i,j,it,st
        logical :: ok
        n=size(times)
        status=qf_invalid
        if (n<1.or.n>128.or.size(f)/=n.or.size(lower)/=n.or.size(upper)/=n.or.order<2.or.order>cap) return
        if (.not.all(ieee_is_finite([times,f,lower,upper]))) return
        if (any(times(2:)<=times(:n-1)).or.any(lower<=0).or.any(lower>=f).or.any(f>=upper)) return
        allocate(coef(0:order-1,n))
        status=qf_no_convergence
        do j=1,n
            call sqrt_clv_nodes(k,times(j),order,x,p,st,pmin,pmax)
            if (st/=qf_ok) return
            lo=log(lower(j))
            hi=log(upper(j))
            prev=-1
            do i=0,128
                e=lo+(hi-lo)*i/128
                y=normal_clv_smile_cdf(times(j),f(j),exp(e),vol)
                if (.not.ieee_is_finite(y)) return
                if (y< -1.e-8_dp.or.y>1+1.e-8_dp.or.y<prev-1.e-8_dp) return
                if (i==0) pl=y
                prev=y
            end do
            ph=prev
            do i=1,order
                if (pl>=p(i).or.ph<=p(i)) return
                a=lo
                b=hi
                do it=1,64
                    e=(a+b)/2
                    y=normal_clv_smile_cdf(times(j),f(j),exp(e),vol)
                    if (.not.ieee_is_finite(y)) return
                    if (y<p(i)) then
                        a=e
                    else
                        b=e
                    end if
                    if (b-a<2.e-14_dp) exit
                end do
                d(i)=exp((a+b)/2)
            end do
            call parameters(k,times(j),dd,ncp,factor,ok)
            factor=sqrt(2*(dd+2*ncp))
            grid(:order)=x/factor
            call polynomial(grid(:order),d(:order),coef(:,j))
            ! Store in raw chi-square coordinates for QuantLib-style date interpolation.
            do i=1,order-1
                coef(i,j)=coef(i,j)/factor**i
            end do
        end do
        model%k=k
        model%times=times
        model%coef=coef
        status=qf_ok
    end subroutine fit_sqrt_clv

    pure subroutine polynomial(x,y,c)
        real(dp), intent(in) :: x(:),y(:)
        real(dp), intent(out) :: c(0:)
        real(dp) :: d(size(y))
        integer :: i,j,n
        n=size(x)
        d=y
        do j=1,n-1
            do i=n,j+1,-1
                d(i)=(d(i)-d(i-1))/(x(i)-x(i-j))
            end do
        end do
        c=0
        c(0)=d(n)
        do i=n-1,1,-1
            c(1:n-i)=c(0:n-i-1)-x(i)*c(1:n-i)
            c(0)=d(i)-x(i)*c(0)
        end do
    end subroutine polynomial

    pure subroutine prepare_sqrt_clv(model,t,s,status)
        type(sqrt_clv_model), intent(in) :: model
        real(dp), intent(in) :: t
        type(sqrt_clv_slice), intent(out) :: s
        integer, intent(out) :: status
        real(dp) :: w,scale
        integer :: j,n,m
        logical :: ok
        status=qf_invalid
        if (.not.allocated(model%times).or..not.ieee_is_finite(t)) return
        m=size(model%times)
        if (t<model%times(1).or.t>model%times(m)) return
        call parameters(model%k,t,s%df,s%ncp,scale,ok)
        if (.not.ok) return
        n=size(model%coef,1)
        s%n=n
        s%mu=s%df+s%ncp
        s%sd=sqrt(2*(s%df+2*s%ncp))
        s%lo=0
        s%hi=(s%mu+32*s%sd+100)/s%sd
        if (m==1) then
            s%c(:n-1)=model%coef(:,1)
        else
            j=1
            do while (j<m-1)
                if (t<=model%times(j+1)) exit
                j=j+1
            end do
            w=(t-model%times(j))/(model%times(j+1)-model%times(j))
            s%c(:n-1)=(1-w)*model%coef(:,j)+w*model%coef(:,j+1)
        end if
        do j=1,n-1
            s%c(j)=s%c(j)*s%sd**j
        end do
        call isolate(derivative(s%c,n),s%lo,s%hi,s%turn,s%nturn)
        status=qf_ok
    end subroutine prepare_sqrt_clv

    pure elemental real(dp) function sqrt_clv_map(s,x) result(y)
        type(sqrt_clv_slice), intent(in) :: s
        real(dp), intent(in) :: x
        y=ieee_value(0._dp,ieee_quiet_nan)
        if (s%n<2.or..not.ieee_is_finite(x)) return
        if (x<0.or.x>1.e6_dp) return
        y=evaluate(s%c(:s%n-1),x/s%sd)
    end function sqrt_clv_map

    pure function interval(s,a,b,tail) result(m)
        type(sqrt_clv_slice), intent(in) :: s
        real(dp), intent(in) :: a,b
        logical, intent(in) :: tail
        real(dp) :: m(0:s%n-1),mu,po,shape,fac,p1,p2,q1,q2,v,l,h,total
        integer :: j,k,limit
        mu=s%ncp/2
        po=exp(-mu)
        limit=0
        if (mu>0) limit=ceiling(mu+15*sqrt(mu+1)+36)
        l=a*s%sd/2
        h=b*s%sd/2
        m=0
        total=0
        do k=0,limit
            shape=s%df/2+k
            fac=po
            total=total+po
            do j=0,s%n-1
                call gamma_pair(shape+j,l,p1,q1)
                if (tail) then
                    v=q1
                else
                    call gamma_pair(shape+j,h,p2,q2)
                    if (p1>.5_dp) then
                        v=q1-q2
                    else
                        v=p2-p1
                    end if
                end if
                m(j)=m(j)+fac*max(0._dp,v)
                fac=fac*2*(shape+j)/s%sd
            end do
            po=po*mu/(k+1)
        end do
        m=m/total
    end function interval

    pure real(dp) function probability(s,a,b) result(v)
        type(sqrt_clv_slice), intent(in) :: s
        real(dp), intent(in) :: a,b
        real(dp) :: p1,p2,q1,q2
        call poisson_gamma(s%df/2,s%ncp/2,a*s%sd/2,p1,q1)
        call poisson_gamma(s%df/2,s%ncp/2,b*s%sd/2,p2,q2)
        if (p1>.5_dp) then
            v=max(0._dp,q1-q2)
        else
            v=max(0._dp,p2-p1)
        end if
    end function probability

    pure elemental function sqrt_clv_check(s,forward) result(out)
        type(sqrt_clv_slice), intent(in) :: s
        real(dp), intent(in) :: forward
        type(sqrt_clv_diagnostic) :: out
        integer :: i,nz,n
        real(dp) :: nan,mean,neg,fold,zero(cap),edge(0:cap+1),p,q
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=sqrt_clv_diagnostic(nan,nan,nan,nan,nan,qf_invalid)
        if (s%n<2.or..not.ieee_is_finite(forward)) return
        if (forward<=0.or.forward>1.e30_dp) return
        n=s%n
        mean=dot_product(s%c(:n-1),interval(s,0._dp,0._dp,.true.))
        call crossings(s%c(:n-1),0._dp,s%hi,s%turn(:s%nturn),zero,nz)
        edge(:nz+1)=[0._dp,zero(:nz),s%hi]
        neg=0
        do i=1,nz+1
            if (evaluate(s%c(:n-1),(edge(i-1)+edge(i))/2)>=0) cycle
            neg=neg+probability(s,edge(i-1),edge(i))
        end do
        nz=s%nturn
        edge(:nz+1)=[0._dp,s%turn(:nz),s%hi]
        fold=0
        do i=1,nz+1
            if (evaluate(derivative(s%c,n),(edge(i-1)+edge(i))/2)>=0) cycle
            fold=fold+probability(s,edge(i-1),edge(i))
        end do
        call poisson_gamma(s%df/2,s%ncp/2,s%hi*s%sd/2,p,q)
        out=sqrt_clv_diagnostic(mean,mean-forward,neg,fold,q,qf_ok)
    end function sqrt_clv_check

    pure elemental function sqrt_clv_price(side,s,k,discount) result(o)
        integer, intent(in) :: side
        type(sqrt_clv_slice), intent(in) :: s
        real(dp), intent(in) :: k,discount
        type(sqrt_clv_quote) :: o
        real(dp) :: c(0:cap-1),zero(cap),edge(0:cap+1),v,p,nan
        integer :: n,nz,j
        nan=ieee_value(0._dp,ieee_quiet_nan)
        o=sqrt_clv_quote(nan,nan,qf_invalid)
        if (s%n<2.or.(side/=qf_call.and.side/=qf_put)) return
        if (.not.all(ieee_is_finite([k,discount]))) return
        if (k<0.or.k>1.e30_dp.or.discount<=0.or.discount>1.e20_dp) return
        n=s%n
        c(:n-1)=side*s%c(:n-1)
        c(0)=c(0)-side*k
        call crossings(c(:n-1),0._dp,s%hi,s%turn(:s%nturn),zero,nz)
        edge(:nz+1)=[0._dp,zero(:nz),s%hi]
        v=0
        do j=1,nz+1
            if (evaluate(c(:n-1),(edge(j-1)+edge(j))/2)<=0) cycle
            p=dot_product(c(:n-1),interval(s,edge(j-1),edge(j),.false.))
            v=v+max(0._dp,p)
        end do
        o=sqrt_clv_quote(discount*v,discount*dot_product(abs(c(:n-1)),interval(s,s%hi,0._dp,.true.)),qf_ok)
    end function sqrt_clv_price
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
        real(dp) :: critical(cap)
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

end module qf_sqrt_clv

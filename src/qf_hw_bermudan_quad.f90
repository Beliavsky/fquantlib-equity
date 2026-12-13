! Independent of LSM: exact Gaussian transitions and quadrature on the exercise dates.
module qf_hw_bermudan_quad
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,black_price
    use qf_bsm_hull_white, only: bsm_hw_parameters,kernel_moments
    implicit none
    private
    public :: hw_exercise_premium,hw_cash_bermudan
    integer, parameter :: cash_nx=400,cash_nr=100
    type :: step
        real(dp) :: decay,b,phi,variance,rate_tilt,stock_tilt,rate_sd,stock_sd,shared,var_stock,h
    end type
    real(dp), parameter :: node(40)=[ &
        -1.14533778415487308e+01_dp,-1.04815605346742657e+01_dp,-9.67355636693403120e+00_dp, &
        -8.94950454385555361e+00_dp,-8.27894062365947647e+00_dp,-7.64616376454146085e+00_dp, &
        -7.04173840645382931e+00_dp,-6.45942337758376794e+00_dp,-5.89480567537201772e+00_dp, &
        -5.34460544572008622e+00_dp,-4.80628719209387345e+00_dp,-4.27782615636274954e+00_dp, &
        -3.75755977616898607e+00_dp,-3.24408873299987022e+00_dp,-2.73620834046543093e+00_dp, &
        -2.23285921863487191e+00_dp,-1.73309059063172133e+00_dp,-1.23603200479915820e+00_dp, &
        -7.40870725285930454e-01_dp,-2.46832896022724346e-01_dp,2.46832896022724346e-01_dp, &
        7.40870725285930454e-01_dp,1.23603200479915820e+00_dp,1.73309059063172133e+00_dp, &
        2.23285921863487191e+00_dp,2.73620834046543093e+00_dp,3.24408873299987022e+00_dp, &
        3.75755977616898607e+00_dp,4.27782615636274954e+00_dp,4.80628719209387345e+00_dp, &
        5.34460544572008622e+00_dp,5.89480567537201772e+00_dp,6.45942337758376794e+00_dp, &
        7.04173840645382931e+00_dp,7.64616376454146085e+00_dp,8.27894062365947647e+00_dp, &
        8.94950454385555361e+00_dp,9.67355636693403120e+00_dp,1.04815605346742657e+01_dp, &
        1.14533778415487308e+01_dp]
    real(dp), parameter :: weight(40)=[ &
        1.46183987386955459e-29_dp,4.82046794020193964e-25_dp,1.44860943155169720e-21_dp, &
        1.12227520682718257e-18_dp,3.38985344324859865e-16_dp,4.96808852919798573e-14_dp, &
        4.03763858169534703e-12_dp,1.98911852602774213e-10_dp,6.32589718854877317e-09_dp, &
        1.36034242157484776e-07_dp,2.04889743608142231e-06_dp,2.22117714324758057e-05_dp, &
        1.77072928799241119e-04_dp,1.05587901690181092e-03_dp,4.77354488182334981e-03_dp, &
        1.65378441425694037e-02_dp,4.42745552022768205e-02_dp,9.21765791700607934e-02_dp, &
        1.49921111763570675e-01_dp,1.91059009661990464e-01_dp,1.91059009661990464e-01_dp, &
        1.49921111763570675e-01_dp,9.21765791700607934e-02_dp,4.42745552022768205e-02_dp, &
        1.65378441425694037e-02_dp,4.77354488182334981e-03_dp,1.05587901690181092e-03_dp, &
        1.77072928799241119e-04_dp,2.22117714324758057e-05_dp,2.04889743608142231e-06_dp, &
        1.36034242157484776e-07_dp,6.32589718854877317e-09_dp,1.98911852602774213e-10_dp, &
        4.03763858169534703e-12_dp,4.96808852919798573e-14_dp,3.38985344324859865e-16_dp, &
        1.12227520682718257e-18_dp,1.44860943155169720e-21_dp,4.82046794020193964e-25_dp, &
        1.46183987386955459e-29_dp]
contains
    pure function hw_exercise_premium(side,s,k,t,q,p,dates,dfs) result(v)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,q,dates(:),dfs(:)
        type(bsm_hw_parameters), intent(in) :: p
        real(dp) :: v
        integer, parameter :: nx=300,nr=96
        real(dp) :: x(0:nx),r(0:nr),premium(0:nx,0:nr),next(0:nx,0:nr),xmax,rmax,vol
        real(dp) :: d,sj,f,sdev,gap
        type(step) :: law,remain
        integer :: n,i,j,l
        n=size(dates)
        v=0
        if (n==0) return
        ! Bounded experimental deterministic comparison. No million-node
        ! rollbacks for high-frequency schedules; the strip can still report LSM.
        v=ieee_value(0._dp,ieee_quiet_nan)
        if (n>8.or.size(dfs)/=n+1) return
        vol=p%equity_vol
        xmax=max(1.25_dp,abs(log(k/s))+.9_dp,8*vol*sqrt(t)+abs(q*t)+abs(log(dfs(n+1))))
        rmax=max(.01_dp,9*p%rate_vol*sqrt(max(t,1.e-9_dp)),.25_dp)
        do i=0,nx
            x(i)=xmax*real(2*i-nx,dp)/nx
        end do
        do j=0,nr
            r(j)=rmax*real(2*j-nr,dp)/nr
        end do
        next=0
        do l=n,1,-1
            remain=make_step(dates(l),t,dfs(l),dfs(n+1),p)
            sdev=sqrt(remain%var_stock)
            if (l<n) law=make_step(dates(l),dates(l+1),dfs(l),dfs(l+1),p)
            do j=0,nr
                d=exp(-remain%phi-remain%b*r(j)+.5_dp*remain%variance)
                do i=0,nx
                    sj=s*exp(x(i))
                    f=sj*exp(-q*remain%h)/d
                    gap=max(0._dp,side*(sj-k))-black_price(side,f,k,d,sdev)
                    premium(i,j)=max(0._dp,gap)
                    if (l<n) premium(i,j)=max(premium(i,j),advance(x(i),r(j),xmax,rmax,q,p,law,next))
                end do
            end do
            next=premium
        end do
        law=make_step(0._dp,dates(1),1._dp,dfs(1),p)
        v=advance(0._dp,0._dp,xmax,rmax,q,p,law,next)
    end function

    ! Full European and Bermudan values share the same Gaussian rollback.
    ! Cash is a spot jump, not a subtraction from the European baseline.
    pure subroutine hw_cash_bermudan(side,s,k,t,q,p,dates,dfs,jumps,decisions,before,value)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,q,dates(:),dfs(:),jumps(:)
        type(bsm_hw_parameters), intent(in) :: p
        integer, intent(in) :: decisions(:)
        logical, intent(in) :: before
        real(dp), intent(out) :: value(2)
        real(dp), allocatable :: prev(:,:,:),curr(:,:,:),zprev(:,:),zcurr(:,:)
        real(dp) :: xmax,rmax,kn,stock,r,after,ex,df,fx,edge,cv(2)
        integer :: n,j,i,l
        type(step) :: law
        n=size(dates)
        kn=k/s
        xmax=max(2._dp,abs(log(kn))+1._dp,8*sqrt(t)*p%equity_vol+abs(q*t)+abs(log(dfs(n+1))))
        rmax=max(.12_dp,8*p%rate_vol*sqrt(bkernel(2*p%mean_reversion,t)))
        allocate(prev(2,0:cash_nx,0:cash_nr),curr(2,0:cash_nx,0:cash_nr), &
                 zprev(2,0:cash_nr),zcurr(2,0:cash_nr))
        do l=n,1,-1
            law=make_step(dates(l),t,dfs(l),dfs(n+1),p)
            if (l<n) law=make_step(dates(l),dates(l+1),dfs(l),dfs(l+1),p)
            ! When there is only one event, integrate its exact local value at
            ! time zero directly rather than interpolate an exercise kink.
            if (n==1) then
                value=s*initial_last(side,kn,q,p,make_step(0._dp,dates(1),1._dp,dfs(1),p), &
                                     law,jumps(1)/s,decisions(1)>0,before)
                return
            end if
            edge=jumps(l)/s
            do j=0,cash_nr
                r=rmax*real(2*j-cash_nr,dp)/cash_nr
                df=exp(-law%phi-law%b*r+.5_dp*law%variance)
                if (l==n) then
                    zcurr(:,j)=0
                    if (side<0) zcurr(:,j)=kn*df
                else
                    zcurr(:,j)=advance_zero(r,rmax,law,zprev)
                end if
                if (decisions(l)>0.and.side<0) zcurr(2,j)=max(kn,zcurr(2,j))
                do i=0,cash_nx
                    fx=xmax*real(2*i-cash_nx,dp)/cash_nx
                    stock=exp(fx)
                    if (l==n) then
                        cv=last_cash_value(side,kn,stock,edge,q,df,sqrt(law%var_stock),law%h,decisions(l)>0,before)
                    else
                        after=max(0._dp,stock-edge)
                        if (after==0) then
                            cv=advance_zero(r,rmax,law,zprev)
                        else
                            cv=cash_advance(log(after),r,xmax,rmax,q,p,law,prev,zprev,jumps(l+1)/s,kn,.false.)
                        end if
                        if (decisions(l)>0) then
                            ex=merge(stock,after,before)
                            cv(2)=max(cv(2),side*(ex-kn))
                        end if
                    end if
                    curr(:,i,j)=cv
                end do
            end do
            prev=curr
            zprev=zcurr
        end do
        law=make_step(0._dp,dates(1),1._dp,dfs(1),p)
        value=s*cash_advance(0._dp,0._dp,xmax,rmax,q,p,law,prev,zprev,jumps(1)/s,kn,.true.)
    end subroutine

    pure function last_cash_value(side,k,stock,cash,q,df,sd,h,decision,before) result(v)
        integer, intent(in) :: side
        real(dp), intent(in) :: k,stock,cash,q,df,sd,h
        logical, intent(in) :: decision,before
        real(dp) :: v(2),after,ex
        after=max(0._dp,stock-cash)
        if (after>0) then
            v=black_price(side,after*exp(-q*h)/df,k,df,sd)
        else
            v=merge(k*df,0._dp,side<0)
        end if
        if (decision) then
            ex=merge(stock,after,before)
            v(2)=max(v(2),side*(ex-k))
        end if
    end function

    ! Four-point Gauss-Legendre on normal-coordinate panels, split at
    ! the cash floor and both payoff kinks. Weights include the density.
    pure subroutine normal_rule(mu,sigma,cash,k,panels,z,w,n)
        real(dp), intent(in) :: mu,sigma,cash,k
        integer, intent(in) :: panels
        real(dp), intent(out) :: z(:),w(:)
        integer, intent(out) :: n
        real(dp), parameter :: gl(4)=[-.8611363115940526_dp,-.3399810435848563_dp,.3399810435848563_dp,.8611363115940526_dp]
        real(dp), parameter :: gw(4)=[.3478548451374539_dp,.6521451548625461_dp,.6521451548625461_dp,.3478548451374539_dp]
        real(dp) :: cuts(5),c,next,start,mid,half,key,stock(3)
        integer :: i,j,m,a,b
        n=1
        if (sigma<=0) then
            z(1)=0
            w(1)=1
            return
        end if
        stock=[cash,k,k+cash]
        cuts(1)=-9
        m=1
        do i=1,3
            if (stock(i)<=0) cycle
            c=(log(stock(i))-mu)/sigma
            if (abs(c)>=9) cycle
            m=m+1
            j=m
            do while (j>1)
                if (cuts(j-1)<=c) exit
                cuts(j)=cuts(j-1)
                j=j-1
            end do
            cuts(j)=c
        end do
        m=m+1
        cuts(m)=9
        n=0
        a=1
        start=-9
        do b=1,panels
            key=-9+18._dp*b/panels
            do
                next=min(key,cuts(a+1))
                if (next>start) then
                    mid=.5_dp*(start+next)
                    half=.5_dp*(next-start)
                    z(n+1:n+4)=mid+half*gl
                    w(n+1:n+4)=half*gw*exp(-.5_dp*z(n+1:n+4)**2)/sqrt(2._dp*acos(-1._dp))
                    n=n+4
                end if
                start=next
                if (next>=key) exit
                a=a+1
            end do
        end do
    end subroutine

    pure function initial_last(side,k,q,p,first,last,cash,decision,before) result(v)
        integer, intent(in) :: side
        real(dp), intent(in) :: k,q,cash
        type(bsm_hw_parameters), intent(in) :: p
        type(step), intent(in) :: first,last
        logical, intent(in) :: decision,before
        real(dp) :: v(2),zr(256),wr(256),zx(272),wx(272),r,mx,df,sd,s
        integer :: i,j,m,n
        call normal_rule(0._dp,first%rate_sd,0._dp,huge(1._dp),48,zr,wr,m)
        sd=sqrt(last%var_stock)
        v=0
        do j=1,m
            r=first%rate_sd*zr(j)-first%rate_tilt
            df=exp(-last%phi-last%b*r+.5_dp*last%variance)
            mx=first%phi-(q+.5_dp*p%equity_vol**2)*first%h-first%stock_tilt+first%shared*zr(j)
            call normal_rule(mx,first%stock_sd,cash,k,60,zx,wx,n)
            do i=1,n
                s=exp(mx+first%stock_sd*zx(i))
                v=v+wr(j)*wx(i)*last_cash_value(side,k,s,cash,q,df,sd,last%h,decision,before)
            end do
        end do
        v=v*exp(-first%phi+.5_dp*first%variance)
    end function

    pure function cash_advance(x,r,xmax,rmax,q,p,law,u,zero,cash,k,initial) result(v)
        real(dp), intent(in) :: x,r,xmax,rmax,q,u(:,0:,0:),zero(:,0:),cash,k
        type(bsm_hw_parameters), intent(in) :: p
        type(step), intent(in) :: law
        logical, intent(in) :: initial
        real(dp) :: v(2),mx,mr,rr,ss,df,zr(256),wr(256),zx(272),wx(272),zv(2),tmp(2)
        integer :: i,j,m,n,np
        if (law%h==0) then
            v=cash_sample(x,r,xmax,rmax,u,sample_zero(r,rmax,zero))
            return
        end if
        df=exp(-law%phi-law%b*r+.5_dp*law%variance)
        mx=x+law%phi+law%b*r-(q+.5_dp*p%equity_vol**2)*law%h-law%stock_tilt
        mr=law%decay*r-law%rate_tilt
        if (initial) then
            call normal_rule(0._dp,law%rate_sd,0._dp,huge(1._dp),32,zr,wr,m)
        else if (law%rate_sd>0) then
            zr(:size(node))=node
            wr(:size(node))=weight
            m=size(node)
        else
            zr(1)=0
            wr(1)=1
            m=1
        end if
        np=merge(48,12,initial)
        v=0
        do j=1,m
            rr=mr+law%rate_sd*zr(j)
            ss=mx+law%shared*zr(j)
            zv=sample_zero(rr,rmax,zero)
            call normal_rule(ss,law%stock_sd,cash,k,np,zx,wx,n)
            tmp=0
            do i=1,n
                tmp=tmp+wx(i)*cash_sample(ss+law%stock_sd*zx(i),rr,xmax,rmax,u,zv)
            end do
            v=v+wr(j)*tmp
        end do
        v=df*v
    end function

    pure function advance_zero(r,rmax,law,u) result(v)
        real(dp), intent(in) :: r,rmax,u(:,0:)
        type(step), intent(in) :: law
        real(dp) :: v(2),mr,df
        integer :: i
        mr=law%decay*r-law%rate_tilt
        df=exp(-law%phi-law%b*r+.5_dp*law%variance)
        if (law%rate_sd==0) then
            v=sample_zero(mr,rmax,u)
        else
            v=0
            do i=1,size(node)
                v=v+weight(i)*sample_zero(mr+law%rate_sd*node(i),rmax,u)
            end do
        end if
        v=df*v
    end function

    pure function sample_zero(r,rmax,u) result(v)
        real(dp), intent(in) :: r,rmax,u(:,0:)
        real(dp) :: v(2),y
        integer :: j,m
        m=ubound(u,2)
        y=.5_dp*m*(1+min(1._dp,max(-1._dp,r/rmax)))
        j=min(m-1,int(y))
        v=max(0._dp,cubic(u(:,max(0,j-1)),u(:,j),u(:,j+1),u(:,min(m,j+2)),y-j))
    end function

    pure function cash_sample(x,r,xmax,rmax,u,zero) result(v)
        real(dp), intent(in) :: x,r,xmax,rmax,u(:,0:,0:),zero(2)
        real(dp) :: v(2),y,z,w,c(2,4),a(2),b(2)
        integer :: i,j,n,m,k,jj
        n=ubound(u,2)
        m=ubound(u,3)
        y=.5_dp*n*(1+min(1._dp,max(-1._dp,x/xmax)))
        z=.5_dp*m*(1+min(1._dp,max(-1._dp,r/rmax)))
        i=min(n-1,int(y))
        j=min(m-1,int(z))
        w=y-i
        do k=1,4
            jj=max(0,min(m,j+k-2))
            if (x>=xmax) then
                a=u(:,n,jj)
                b=u(:,n-1,jj)
                c(:,k)=a+(a-b)*(exp(x-xmax)-1)/(1-exp(-2*xmax/n))
            else
                c(:,k)=cubic(u(:,max(0,i-1),jj),u(:,i,jj),u(:,i+1,jj),u(:,min(n,i+2),jj),w)
                c(:,k)=min(max(c(:,k),min(u(:,i,jj),u(:,i+1,jj))),max(u(:,i,jj),u(:,i+1,jj)))
            end if
        end do
        v=max(0._dp,cubic(c(:,1),c(:,2),c(:,3),c(:,4),z-j))
        if (x < -xmax) v=zero+exp(x+xmax)*(v-zero)
    end function

    pure function make_step(i,j,di,dj,p) result(o)
        real(dp), intent(in) :: i,j,di,dj
        type(bsm_hw_parameters), intent(in) :: p
        type(step) :: o
        real(dp) :: a,h,e,c,m1,m2,v1,v2,js,varx
        a=p%mean_reversion
        c=p%correlation*p%equity_vol
        e=p%rate_vol
        h=j-i
        o%h=h
        o%decay=exp(-a*h)
        o%b=bkernel(a,h)
        call kernel_moments(a*i,m1,m2)
        v1=i**3*m2
        call kernel_moments(a*j,m1,m2)
        v2=j**3*m2
        call kernel_moments(a*h,m1,m2)
        js=h*h*m1
        o%variance=e**2*h**3*m2
        o%phi=log(di/dj)+.5_dp*e**2*(v2-v1)
        o%rate_tilt=.5_dp*(e*o%b)**2
        o%stock_tilt=o%variance+c*e*js
        varx=e*e*bkernel(2*a,h)
        o%rate_sd=sqrt(varx)
        o%var_stock=max(0._dp,h*p%equity_vol**2+o%variance+2*c*e*js)
        o%shared=0
        if (varx>0) o%shared=(o%rate_tilt+c*e*o%b)/o%rate_sd
        o%stock_sd=sqrt(max(0._dp,o%var_stock-o%shared**2))
    end function

    pure elemental function bkernel(a,h) result(b)
        real(dp), intent(in) :: a,h
        real(dp) :: b,z
        z=a*h
        if (z<1.e-4_dp) then
            b=h*(1-z*(.5_dp-z*(1._dp/6-z*(1._dp/24-z/120))))
        else
            b=(1-exp(-z))/a
        end if
    end function

    pure function advance(x,r,xmax,rmax,q,p,law,u) result(v)
        real(dp), intent(in) :: x,r,xmax,rmax,q,u(0:,0:)
        type(bsm_hw_parameters), intent(in) :: p
        type(step), intent(in) :: law
        real(dp) :: v,mx,mr,df,sum_j,ss,rr
        integer :: i,j
        df=exp(-law%phi-law%b*r+.5_dp*law%variance)
        mx=x+law%phi+law%b*r-(q+.5_dp*p%equity_vol**2)*law%h-law%stock_tilt
        mr=law%decay*r-law%rate_tilt
        if (law%h==0) then
            v=sample(x,r,xmax,rmax,u)
        else if (law%rate_sd==0) then
            v=0
            do j=1,size(node)
                v=v+weight(j)*sample(mx+law%stock_sd*node(j),mr,xmax,rmax,u)
            end do
            v=df*v
        else
            v=0
            do i=1,size(node)
                rr=mr+law%rate_sd*node(i)
                ss=mx+law%shared*node(i)
                sum_j=0
                do j=1,size(node)
                    sum_j=sum_j+weight(j)*sample(ss+law%stock_sd*node(j),rr,xmax,rmax,u)
                end do
                v=v+weight(i)*sum_j
            end do
            v=df*v
        end if
    end function

    pure function sample(xx,rr,xmax,rmax,u) result(v)
        real(dp), intent(in) :: xx,rr,xmax,rmax,u(0:,0:)
        real(dp) :: v,x,r,w,z,c(4)
        integer :: i,j,n,m,k,jj
        n=ubound(u,1)
        m=ubound(u,2)
        x=.5_dp*n*(1+min(1._dp,max(-1._dp,xx/xmax)))
        r=.5_dp*m*(1+min(1._dp,max(-1._dp,rr/rmax)))
        i=min(n-1,int(x))
        j=min(m-1,int(r))
        w=x-i
        z=r-j
        do k=1,4
            jj=max(0,min(m,j+k-2))
            c(k)=cubic(u(max(0,i-1),jj),u(i,jj),u(i+1,jj),u(min(n,i+2),jj),w)
        end do
        v=max(0._dp,cubic(c(1),c(2),c(3),c(4),z))
    end function

    pure elemental function cubic(a,b,c,d,x) result(v)
        real(dp), intent(in) :: a,b,c,d,x
        real(dp) :: v
        v=b+.5_dp*x*(c-a+x*(2*a-5*b+4*c-d+x*(3*(b-c)+d-a)))
    end function
end module

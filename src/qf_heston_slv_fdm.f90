! Targeted adaptation of QuantLib 1.44 HestonSLVFDMModel's Log predictor-corrector.
! The conservative discretization, grid and startup are native to qf-equity.
! See licenses/quantlib-heston-slvfdm.txt.
module qf_heston_slv_fdm
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface, make_heston_leverage, &
        valid_heston_leverage, heston_leverage_value
    implicit none
    private
    real(dp), parameter :: lev_min=.01_dp, lev_max=3._dp
    type, public :: slv_fdm_result
        type(heston_leverage_surface) :: leverage
        real(dp), allocatable :: times(:), spots(:), factors(:,:), spot_mass(:,:)
        real(dp), allocatable :: raw_mass(:), negative_mass(:), stock_mean(:)
        real(dp), allocatable :: variance_mean(:), variance_second(:), variance_laplace10(:), variance_edge_mass(:)
        integer :: status=qf_invalid, completed_points=0, extended_nodes=0, clipped_nodes=0
    end type
    public :: project_heston_leverage_fdm
contains
    pure function project_heston_leverage_fdm(spot,r,q,p,target,times,nx,nv,log_width,vmin,vmax, &
                                             correctors,tail_mass) result(out)
        real(dp), intent(in) :: spot,r,q,times(:),log_width,vmin,vmax
        type(heston_parameters), intent(in) :: p
        type(heston_leverage_surface), intent(in) :: target
        integer, intent(in) :: nx,nv,correctors
        real(dp), optional, intent(in) :: tail_mass
        type(slv_fdm_result) :: out
        real(dp), allocatable :: mass(:,:), pn(:,:), ax(:,:), bx(:,:), wk(:,:), fy(:,:), corr(:,:)
        real(dp), allocatable :: f(:), fp(:), lm(:), xl(:), xr(:), yl(:), yr(:), v(:), marg(:), mom(:)
        real(dp) :: dx,dy,h,cut,k,dt,sig2,w,ell,u,start_v,shape,rate
        integer :: i,j,n,is,iv,it,lo,hi
        logical :: deterministic

        if (.not.valid_heston_leverage(target)) return
        if (.not.all(ieee_is_finite([spot,r,q,p%v0,p%kappa,p%theta,p%sigma,p%rho,log_width,vmin,vmax]))) return
        n=size(times)
        if (n<2.or.n>1000.or.nx<21.or.nx>401.or.mod(nx,2)==0.or.nv<21.or.nv>401) return
        if (.not.all(ieee_is_finite(times))) return
        if (times(1)/=0.or.times(n)>5.or.any(times(2:)-times(:n-1)<1.e-7_dp)) return
        if (spot<1.e-12_dp.or.spot>1.e12_dp.or.max(abs(r),abs(q))>1) return
        if (p%v0<1.e-6_dp.or.p%v0>2.or.p%theta<1.e-6_dp.or.p%theta>2.or.p%kappa<0.or.p%kappa>20) return
        if (p%sigma<0.or.p%sigma>3.or.abs(p%rho)>=1) return
        if (log_width<.1_dp.or.log_width>5.or.vmin<1.e-12_dp.or.vmax>25.or.vmin>=p%v0.or.vmax<=p%v0) return
        if (correctors<1.or.correctors>6.or.log(vmax/vmin)<.01_dp) return
        if (p%sigma>=1.e-10_dp.and.times(2)>.025_dp) return
        cut=1.e-5_dp
        if (present(tail_mass)) cut=tail_mass
        if (.not.ieee_is_finite(cut)) return
        if (cut<1.e-9_dp.or.cut>.025_dp) return
        out%status=qf_no_convergence
        k=p%kappa
        sig2=p%sigma**2
        deterministic=p%sigma<1.e-10_dp
        dx=2*log_width/real(nx-1,dp)
        dy=log(vmax/vmin)/real(nv-1,dp)
        is=(nx+1)/2
        out%times=times
        allocate(out%spots(nx),out%factors(n,nx),out%spot_mass(n,nx),out%raw_mass(n),out%negative_mass(n))
        allocate(out%stock_mean(n),out%variance_mean(n),out%variance_second(n),out%variance_laplace10(n))
        allocate(out%variance_edge_mass(n))
        out%spots=spot*exp(dx*[(real(i-is,dp),i=1,nx)])
        allocate(v(nv),f(nx),fp(nx),lm(nx),xl(nx),xr(nx),yl(nv),yr(nv),marg(nx),mom(nx))
        allocate(mass(nx,nv),pn(nx,nv),ax(nx,nv),bx(nx,nv),wk(nx,nv),fy(nx,nv),corr(nx,nv))
        v=vmin*exp(dy*[(real(j-1,dp),j=1,nv)])
        iv=count(v<=p%v0)
        ! Deposit the initial point mass. The variance barycentric weights preserve its mean.
        w=(p%v0-v(iv))/(v(iv+1)-v(iv))
        mass=0
        mass(is,iv)=1-w
        mass(is,iv+1)=w
        f=heston_leverage_value(target,0._dp,spot)/sqrt(p%v0)
        if (any(f<lev_min).or.any(f>lev_max)) return
        out%factors(1,:)=f
        out%spot_mass(1,:)=0
        out%spot_mass(1,is)=1
        out%raw_mass(1)=1
        out%negative_mass(1)=0
        out%stock_mean(1)=spot
        out%variance_mean(1)=p%v0
        out%variance_second(1)=p%v0**2
        out%variance_laplace10(1)=exp(-10*p%v0)
        out%variance_edge_mass(1)=0
        out%completed_points=1
        if (.not.deterministic) then
            ! In log variance, stationary log-density has derivative alpha - beta*exp(y).
            ! Exponential fitting at cell faces preserves the discrete CIR invariant weights.
            shape=2*k*p%theta/sig2
            rate=2*k/sig2
            yl=0
            yr=0
            do j=1,nv-1
                ell=shape*dy-rate*(v(j+1)-v(j))
                u=.5_dp*sig2/(sqrt(v(j)*v(j+1))*dy**2)
                yr(j)=u*bernoulli(-ell)
                yl(j+1)=u*bernoulli(ell)
            end do
        end if
        do it=2,n
            dt=times(it)-times(it-1)
            h=times(it)
            start_v=p%theta+(p%v0-p%theta)*exp(-k*h)
            if (deterministic) then
                ! The spot equation then reduces exactly to the one-dimensional local-volatility PDE.
                fp=heston_leverage_value(target,h,out%spots)/sqrt(start_v)
                if (any(fp<lev_min).or.any(fp>lev_max)) return
                lm=heston_leverage_value(target,h-dt/2,out%spots)
                marg=sum(mass,dim=2)
                call stock_rates(lm**2,r-q,dx,xl,xr)
                if (it<=3) then
                    call solve_line(marg,xl,xr,dt/2)
                    call solve_line(marg,xl,xr,dt/2)
                else
                    mom=marg
                    call direction(mom,xl,xr,marg)
                    marg=mom+dt/2*marg
                    call solve_line(marg,xl,xr,dt/2)
                end if
                mass=0
                mass(:,iv)=marg
                out%variance_mean(it)=start_v
                out%variance_second(it)=start_v**2
                out%variance_laplace10(it)=exp(-10*start_v)
                out%variance_edge_mass(it)=0
            else if (it==2) then
                call start_density(mass,v,is,dx,dy,r-q,p,f(is),dt)
                fp=f
                call project_slice(mass,v,h,out%spots,target,cut,start_v,fp,lo,hi,out%clipped_nodes)
                out%extended_nodes=out%extended_nodes+lo-1+nx-hi
                out%variance_mean(it)=sum(matmul(mass,v))
                out%variance_second(it)=sum(matmul(mass,v**2))
                out%variance_laplace10(it)=sum(matmul(mass,exp(-10*v)))
                out%variance_edge_mass(it)=sum(abs(mass(:,1)))+sum(abs(mass(:,nv)))
            else
                fp=f
                ! Each attempt starts at the same previous-time distribution.
                do i=0,correctors
                    lm=(f+fp)/2
                    do j=1,nv
                        call stock_rates(v(j)*lm**2,r-q,dx,ax(:,j),bx(:,j))
                    end do
                    if (it<=3) then
                        pn=mass
                        do j=1,4
                            wk=pn
                            call advance(wk,pn,ax,bx,yl,yr,lm,p%rho*p%sigma/(dx*dy),dt/4,1._dp,fy,corr)
                        end do
                    else
                        call advance(mass,pn,ax,bx,yl,yr,lm,p%rho*p%sigma/(dx*dy),dt,1._dp/3,fy,corr)
                    end if
                    if (.not.all(ieee_is_finite(pn))) return
                    if (i==correctors) exit
                    j=0
                    call project_slice(pn,v,h,out%spots,target,cut,start_v,fp,lo,hi,j)
                    if (i==correctors-1) then
                        out%clipped_nodes=out%clipped_nodes+j
                        out%extended_nodes=out%extended_nodes+lo-1+nx-hi
                    end if
                end do
                mass=pn
                out%variance_mean(it)=sum(matmul(mass,v))
                out%variance_second(it)=sum(matmul(mass,v**2))
                out%variance_laplace10(it)=sum(matmul(mass,exp(-10*v)))
                out%variance_edge_mass(it)=sum(abs(mass(:,1)))+sum(abs(mass(:,nv)))
            end if
            f=fp
            marg=sum(mass,dim=2)
            out%raw_mass(it)=sum(marg)
            out%negative_mass(it)=-sum(min(0._dp,mass))
            out%stock_mean(it)=dot_product(marg,out%spots)
            out%spot_mass(it,:)=marg
            out%factors(it,:)=f
            ! Do not renormalize or silently discard negative mass.
            out%completed_points=it
            if (abs(out%raw_mass(it)-1)>1.e-7_dp.or.out%negative_mass(it)>5.e-3_dp) return
            if (abs(out%stock_mean(it)/(spot*exp((r-q)*h))-1)>5.e-3_dp) return
        end do
        out%leverage=make_heston_leverage(times,out%spots,out%factors)
        if (valid_heston_leverage(out%leverage)) out%status=qf_ok
    end function

    pure subroutine project_slice(m,v,t,spots,target,cut,start_v,fp,lo,hi,clamps)
        real(dp), intent(in) :: m(:,:),v(:),t,spots(:),cut,start_v
        type(heston_leverage_surface), intent(in) :: target
        real(dp), intent(inout) :: fp(:)
        integer, intent(out) :: lo,hi
        integer, intent(inout) :: clamps
        real(dp) :: marg(size(spots)),mom(size(spots)),ell
        integer :: j
        marg=sum(m,dim=2)
        call interior(marg,cut,lo,hi)
        if (lo>=hi) then
            hi=lo
            fp=heston_leverage_value(target,t,spots((size(spots)+1)/2))/sqrt(start_v)
            fp=max(lev_min,min(lev_max,fp))
            return
        end if
        mom=matmul(m,v)
        do j=lo,hi
            if (marg(j)>1.e-11_dp.and.mom(j)>1.e-14_dp) then
                ell=heston_leverage_value(target,t,spots(j))*sqrt(marg(j)/mom(j))
                if (ell<lev_min.or.ell>lev_max) clamps=clamps+1
                fp(j)=max(lev_min,min(lev_max,ell))
            else if (j>lo) then
                fp(j)=fp(j-1)
            else
                fp(j)=heston_leverage_value(target,t,spots((size(spots)+1)/2))/sqrt(start_v)
                fp(j)=max(lev_min,min(lev_max,fp(j)))
            end if
        end do
        fp(:lo-1)=fp(lo)
        fp(hi+1:)=fp(hi)
    end subroutine

    pure elemental function normal_cdf(z) result(p)
        real(dp), intent(in) :: z
        real(dp) :: p
        p=.5_dp*erfc(-z/sqrt(2._dp))
    end function

    pure subroutine start_density(m,v,is,dx,dy,carry,p,l,dt)
        real(dp), intent(out) :: m(:,:)
        real(dp), intent(in) :: v(:),dx,dy,carry,l,dt
        type(heston_parameters), intent(in) :: p
        integer, intent(in) :: is
        real(dp), parameter :: gn(4)=[-.8611363115940526_dp,-.3399810435848563_dp, &
                                       .3399810435848563_dp,.8611363115940526_dp]
        real(dp), parameter :: gw(4)=[.3478548451374539_dp,.6521451548625461_dp, &
                                      .6521451548625461_dp,.3478548451374539_dp]
        real(dp) :: decay,gap,mv,vv,xsd,ysd,ym,xm,sd,ya,yb,y,w,mu,grid(size(m,1)+1),g,vt(size(m,2),size(m,1))
        integer :: i,j,h
        decay=exp(-p%kappa*dt)
        gap=dt
        if(p%kappa*dt>1.e-5_dp) gap=(1-decay)/p%kappa
        mv=p%v0*decay+p%kappa*p%theta*gap
        vv=p%sigma**2*gap*(p%v0*decay+.5_dp*p%kappa*p%theta*gap)
        ysd=sqrt(log(1+vv/mv**2))
        ysd=max(ysd,1.e-7_dp)
        ym=log(mv)-.5_dp*ysd**2
        xsd=l*sqrt(.5_dp*(p%v0+mv)*dt)
        xm=carry*dt-.5_dp*xsd**2
        sd=xsd*sqrt((1-p%rho)*(1+p%rho))
        grid=[(dx*(real(i-is,dp)-.5_dp),i=1,size(grid))]
        m=0
        do j=1,size(v)
            ya=max(-10._dp,(log(v(j))-dy/2-ym)/ysd)
            yb=min(10._dp,(log(v(j))+dy/2-ym)/ysd)
            if(yb<=ya) cycle
            ! Integrate the joint lognormal startup over each log-variance cell.
            ! Subdivide broad cells so the narrow normal peak is resolved.
            do h=1,max(1,ceiling(yb-ya))
                g=(yb-ya)/max(1,ceiling(yb-ya))
                do i=1,4
                    y=ya+g*(h-.5_dp+.5_dp*gn(i))
                    w=.5_dp*g*gw(i)*exp(-.5_dp*y*y)/sqrt(2*acos(-1._dp))
                    mu=xm+p%rho*xsd*y
                    m(:,j)=m(:,j)+w*(normal_cdf((grid(2:)-mu)/sd)-normal_cdf((grid(:size(m,1))-mu)/sd))
                end do
            end do
        end do
        ! Restore the exact first moments lost by rounding continuous mass
        ! to cell centers, via conservative transfers to adjacent cells.
        call shift_mean(m,exp(dx*[(real(i-is,dp),i=1,size(m,1))]),exp(carry*dt))
        vt=transpose(m)
        call shift_mean(vt,v,mv)
        m=transpose(vt)

    end subroutine

    pure subroutine shift_mean(m,nodes,target)
        real(dp), intent(inout) :: m(:,:)
        real(dp), intent(in) :: nodes(:),target
        real(dp) :: marginal(size(nodes)),current,change,fraction,old(size(m,1),size(m,2))
        integer :: n
        n=size(nodes)
        old=m
        marginal=sum(m,dim=2)
        current=dot_product(nodes,marginal)
        if (target>current) then
            change=dot_product(nodes(2:)-nodes(:n-1),marginal(:n-1))
            if (change<=0) return
            fraction=min(1._dp,(target-current)/change)
            m(:n-1,:)=(1-fraction)*old(:n-1,:)
            m(2:,:)=m(2:,:)+fraction*old(:n-1,:)
        else
            change=dot_product(nodes(2:)-nodes(:n-1),marginal(2:))
            if (change<=0) return
            fraction=min(1._dp,(current-target)/change)
            ! Use an array temporary so transfers do not cascade.
            m(2:,:)=(1-fraction)*old(2:,:)
            m(:n-1,:)=m(:n-1,:)+fraction*old(2:,:)
        end if
    end subroutine

    pure elemental function bernoulli(x) result(b)
        real(dp), intent(in) :: x
        real(dp) :: b
        if (abs(x)<1.e-3_dp) then
            b=1-x/2+x*x*(1._dp/12-x*x/720)
        else if(x>50) then
            b=x*exp(-x)
        else if (x< -50) then
            b=-x
        else
            b=x/(exp(x)-1)
        end if
    end function

    pure subroutine stock_rates(var,carry,dx,left,right)
        real(dp), intent(in) :: var(:),carry,dx
        real(dp), intent(out) :: left(:),right(:)
        real(dp) :: e,a
        e=exp(dx)
        a=dx*dx*(1+e)
        ! Fit the generator to the stock forward: down=e*up at zero carry.
        right=max(max(0._dp,carry)/(e-1), var/a + carry/((e-1)*(1+1/e)))
        left=e*(right-carry/(e-1))
        left(1)=0
        right(size(var))=0
    end subroutine

    pure subroutine interior(m,cut,lo,hi)
        real(dp), intent(in) :: m(:),cut
        integer, intent(out) :: lo,hi
        real(dp) :: s
        integer :: i
        s=0
        do i=1,size(m)-1
            s=s+max(0._dp,m(i))
            if (s>=cut) exit
        end do
        lo=i
        s=0
        do i=size(m),2,-1
            s=s+max(0._dp,m(i))
            if (s>=cut) exit
        end do
        hi=i
    end subroutine

    pure subroutine direction(x,left,right,out)
        real(dp), intent(in) :: x(:),left(:),right(:)
        real(dp), intent(out) :: out(:)
        integer :: i,m
        m=size(x)
        out=-(left+right)*x
        do i=1,m-1
            out(i+1)=out(i+1)+right(i)*x(i)
            out(i)=out(i)+left(i+1)*x(i+1)
        end do
    end subroutine

    pure subroutine solve_line(x,left,right,h)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: left(:),right(:),h
        real(dp) :: c(size(x)),pivot
        integer :: i,m
        m=size(x)
        pivot=1+h*(left(1)+right(1))
        c(1)=-h*left(2)/pivot
        x(1)=x(1)/pivot
        do i=2,m
            pivot=1+h*(left(i)+right(i)+right(i-1)*c(i-1))
            x(i)=(x(i)+h*right(i-1)*x(i-1))/pivot
            if (i<m) c(i)=-h*left(i+1)/pivot
        end do
        do i=m-1,1,-1
            x(i)=x(i)-c(i)*x(i+1)
        end do
    end subroutine

    pure subroutine mixed(m,lev,coef,work,out)
        real(dp), intent(in) :: m(:,:),lev(:),coef
        real(dp), intent(out) :: work(:,:),out(:,:)
        integer :: i,j,nx,nv
        nx=size(m,1)
        nv=size(m,2)
        work=0
        out=0
        if (coef==0) return
        ! Differentiate face averages, with zero flux at the exterior faces.
        do j=1,nv-1
            work(:,j)=work(:,j)+.5_dp*coef*lev*(m(:,j)+m(:,j+1))
            work(:,j+1)=work(:,j+1)-.5_dp*coef*lev*(m(:,j)+m(:,j+1))
        end do
        do j=1,nv
            do i=1,nx-1
                out(i,j)=out(i,j)+.5_dp*(work(i,j)+work(i+1,j))
                out(i+1,j)=out(i+1,j)-.5_dp*(work(i,j)+work(i+1,j))
            end do
        end do
    end subroutine

    pure subroutine advance(m,z,xl,xr,yl,yr,l,coef,dt,theta,work,mix0)
        real(dp), intent(in) :: m(:,:),xl(:,:),xr(:,:),yl(:),yr(:),l(:),coef,dt,theta
        real(dp), intent(out) :: z(:,:),work(:,:),mix0(:,:)
        real(dp) :: a(size(m,1),size(m,2)),b(size(m,1),size(m,2)),predict(size(m,1),size(m,2))
        integer :: i,j
        real(dp) :: h
        h=theta*dt
        call mixed(m,l,coef,work,mix0)
        do j=1,size(m,2)
            call direction(m(:,j),xl(:,j),xr(:,j),a(:,j))
        end do
        do i=1,size(m,1)
            call direction(m(i,:),yl,yr,b(i,:))
        end do
        predict=m+dt*(a+b+mix0)
        z=predict-h*a
        do j=1,size(m,2)
            call solve_line(z(:,j),xl(:,j),xr(:,j),h)
        end do
        z=z-h*b
        do i=1,size(m,1)
            call solve_line(z(i,:),yl,yr,h)
        end do
        if (theta==1._dp) return
        ! Modified Craig-Sneyd correction of the mixed and total increment.
        z=z-m
        call mixed(z,l,coef,work,mix0)
        do j=1,size(m,2)
            call direction(z(:,j),xl(:,j),xr(:,j),work(:,j))
        end do
        predict=predict+dt*(.5_dp*mix0+(.5_dp-theta)*work)
        do i=1,size(m,1)
            call direction(z(i,:),yl,yr,work(i,:))
        end do
        z=predict+dt*(.5_dp-theta)*work-h*a
        do j=1,size(m,2)
            call solve_line(z(:,j),xl(:,j),xr(:,j),h)
        end do
        z=z-h*b
        do i=1,size(m,1)
            call solve_line(z(i,:),yl,yr,h)
        end do
    end subroutine
end module

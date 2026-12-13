! Driftless forward SABR finite differences, adapted from QuantLib 1.41
! FdmSabrOp and FdSabrVanillaEngine. See licenses/quantlib-sabr.txt.
module qf_sabr
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put
    use qf_cev, only: cev_result,cev_european
    use qf_cev_fd, only: cev_grid_result,cev_fd_strip
    use qf_exercise, only: exercise_schedule,exercise_event_grid
    implicit none
    private
    real(dp), parameter :: theta_hv=.5_dp+sqrt(3._dp)/6
    type, public :: sabr_parameters
        real(dp) :: alpha,beta,nu,rho
    end type
    type, public :: sabr_result
        real(dp) :: price,forward_max
        integer :: status
    end type
    public :: sabr_vanilla_price
contains
    pure elemental function sabr_vanilla_price(side,forward,strike,t,rate,model,forward_steps,vol_steps, &
        time_steps,exercise,domain_sd) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: forward,strike,t,rate
        type(sabr_parameters), intent(in) :: model
        integer, intent(in), optional :: forward_steps,vol_steps,time_steps
        type(exercise_schedule), intent(in), optional :: exercise
        real(dp), intent(in), optional :: domain_sd
        type(sabr_result) :: out
        type(cev_result) :: limit
        type(cev_grid_result) :: grid_limit(1)
        integer :: nx,ny,nt,i,j,ic,jc,st,n,seg,k
        real(dp) :: xhi,ylo,yhi,tail,dvol,scale,lnw,kn,df,nan,dt,h,part,tau,edge,p,th
        real(dp), allocatable :: ev(:),x(:),y(:),xb(:,:),yb(:,:),xd(:,:),yd(:,:),cr(:,:), &
            u(:,:),a(:,:),b(:,:),zz(:,:),op(:,:),pay(:)
        logical :: berm,call_rollback
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=sabr_result(nan,nan,qf_invalid)
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([forward,strike,t,rate,model%alpha,model%beta,model%nu,model%rho]))) return
        if (min(forward,strike)<1.e-30_dp.or.max(forward,strike)>1.e30_dp.or.t<0.or.t>20.or.abs(rate)>1) return
        if (min(model%alpha,model%beta,model%nu)<0.or.model%beta>=1.or.abs(model%rho)>=1.or.model%alpha>1.e30_dp) return
        if (model%nu>10) return
        nx=240
        ny=64
        nt=200
        tail=5
        if (present(forward_steps)) nx=forward_steps
        if (present(vol_steps)) ny=vol_steps
        if (present(time_steps)) nt=time_steps
        if (present(domain_sd)) tail=domain_sd
        if (.not.ieee_is_finite(tail)) return
        if (nx<40.or.nx>1200.or.ny<16.or.ny>400.or.nt<8.or.nt>8000.or.tail<4.or.tail>8) return
        if (present(exercise)) then
            call exercise_event_grid(exercise,t,ev,st)
            if (st/=qf_ok.or.size(ev)>1024) return
        else
            allocate(ev(0))
        end if
        berm=size(ev)>0
        df=exp(-rate*t)
        kn=strike/forward
        if (kn<.01_dp.or.kn>10) return
        if (t==0.or.model%alpha==0) then
            p=df*max(0._dp,side*(forward-strike))
            if (berm) p=max(p,exp(-rate*(t-maxval(ev)))*max(0._dp,side*(forward-strike)))
            out=sabr_result(p,forward,qf_ok)
            return
        end if
        if (model%nu==0) then
            if (berm) then
                grid_limit=cev_fd_strip([side],forward,[strike],t,model%alpha,model%beta,rate,nx,nt,exercise_times=t-ev)
                out=sabr_result(grid_limit(1)%price,nan,grid_limit(1)%status)
            else
                limit=cev_european(side,forward,strike,t,model%alpha,model%beta,df)
                out=sabr_result(limit%price,nan,limit%status)
            end if
            return
        end if
        scale=model%alpha*exp((model%beta-1)*log(forward))
        dvol=model%nu*sqrt(t)
        if (scale*sqrt(t)<1.e-8_dp.or.scale*sqrt(t)>2.or.dvol<1.e-8_dp.or.dvol>2) return
        ylo=-tail*dvol-.5_dp*dvol*dvol
        yhi=tail*dvol-.5_dp*dvol*dvol
        lnw=1-model%beta
        h=tail*scale*sqrt(t)*exp(.675_dp*dvol)
        ! Lamperti-distance upper wing, using the 75%-ish alpha scale.
        if (lnw*h<1.e-5_dp) then
            edge=h*(1-lnw*h*(.5_dp-lnw*h/3))
        else
            edge=log(1+lnw*h)/lnw
        end if
        xhi=max(1.35_dp,kn*1.12_dp,exp(edge))
        if (xhi>350) return
        allocate(x(0:nx),y(0:ny),xb(0:nx,3),yb(0:ny,3),xd(0:nx,3),yd(0:ny,3),cr(0:nx,0:ny), &
            u(0:nx,0:ny),a(0:nx,0:ny),b(0:nx,0:ny),zz(0:nx,0:ny),op(0:nx,0:ny),pay(0:nx))
        call grid(0._dp,xhi,1._dp,max(.025_dp,min(.3_dp,scale*sqrt(t))),x,ic)
        call grid(ylo,yhi,0._dp,max(.1_dp*dvol,.001_dp),y,jc)
        call stencil(x,xb,xd)
        call stencil(y,yb,yd)
        do j=0,ny
            cr(0,j)=0
            do i=1,nx
                cr(i,j)=scale*(x(i)**model%beta)*exp(y(j))
            end do
        end do
        ! Split diffusion/drift by dimension. Keep the stochastic cross
        ! derivative explicit; the factor array supplies the two x operators.
        call_rollback=side==qf_call.or..not.berm
        do i=0,nx
            p=merge(x(i)-kn,kn-x(i),call_rollback)
            pay(i)=max(0._dp,p)
            u(i,:)=pay(i)
            if (i==0.or.i==nx) cycle
            h=(x(i+1)+x(i))/2
            edge=(x(i-1)+x(i))/2
            if (edge<kn.and.kn<h) then
                if (call_rollback) then
                    u(i,:)=(h-kn)**2/(2*(h-edge))
                else
                    u(i,:)=(kn-edge)**2/(2*(h-edge))
                end if
            end if
        end do
        yb=.5_dp*model%nu**2*(yb-yd)
        do j=1,ny-1
            if (min(yb(j,1),yb(j,3))>=0) cycle
            call monotone_y_row(y(j)-y(j-1),y(j+1)-y(j),model%nu,yb(j,:))
        end do
        ! Reflect at the remote alpha boundaries. F=0 is absorbing;
        ! keep the last forward edge at intrinsic continuation.
        yb(0,3)=model%nu**2/(y(1)-y(0))**2
        yb(0,2)=-yb(0,3)
        yb(ny,1)=model%nu**2/(y(ny)-y(ny-1))**2
        yb(ny,2)=-yb(ny,1)
        out%status=qf_no_convergence
        tau=0
        do seg=size(ev),0,-1
            part=t
            if (seg>0) part=ev(seg)
            n=max(1,ceiling((part-tau)*nt/t))
            dt=(part-tau)/n
            do k=1,n
                call operator(u,cr,xb,xd,yb,yd,model%rho*model%nu,op)
                if (seg==size(ev).and.k==1) then
                    ! Two half Douglas steps damp the terminal kink.
                    h=dt/2
                    b=u+h*op
                    call sweeps(b,u,cr,xb,yb,h)
                    call operator(b,cr,xb,xd,yb,yd,model%rho*model%nu,op)
                    a=b+h*op
                    call sweeps(a,b,cr,xb,yb,h)
                    u=a
                else
                    th=dt*theta_hv
                    a=u+dt*op
                    b=a
                    call sweeps(b,u,cr,xb,yb,th)
                    zz=b-u
                    call operator(zz,cr,xb,xd,yb,yd,model%rho*model%nu,op)
                    a=a+.5_dp*dt*op
                    call sweeps(a,b,cr,xb,yb,th)
                    u=a
                end if
                if (.not.all(ieee_is_finite(u))) return
                if (maxval(abs(u))>4*max(xhi,kn)*exp(max(0._dp,rate*t))) return
            end do
            tau=part
            if (seg>0) then
                do j=0,ny
                    u(:,j)=max(u(:,j),pay*exp(rate*tau))
                end do
            end if
        end do
        p=u(ic,jc)
        if (.not.berm.and.side==qf_put) p=p+kn-1
        if (p< -1.e-8_dp) return
        out=sabr_result(forward*df*max(0._dp,p),xhi*forward,qf_ok)
    end function

    pure subroutine grid(lo,hi,center,width,x,ic)
        real(dp), intent(in) :: lo,hi,center,width
        real(dp), intent(out) :: x(0:)
        integer, intent(out) :: ic
        real(dp) :: a,b,w
        integer :: i,n
        a=asinh((lo-center)/width)
        b=asinh((hi-center)/width)
        n=ubound(x,1)
        ic=min(n-1,max(1,nint(n*(-a)/(b-a))))
        do i=0,n
            if (i<=ic) then
                w=a*(ic-i)/ic
            else
                w=b*(i-ic)/(n-ic)
            end if
            x(i)=center+width*sinh(w)
        end do
        x(0)=lo
        x(n)=hi
        x(ic)=center
    end subroutine

    pure subroutine stencil(z,d2,d1)
        real(dp), intent(in) :: z(0:)
        real(dp), intent(out) :: d2(0:,:),d1(0:,:)
        real(dp) :: hm,hp
        integer :: i
        d2=0
        d1=0
        do i=1,ubound(z,1)-1
            hm=z(i)-z(i-1)
            hp=z(i+1)-z(i)
            d2(i,:)=[2/(hm*(hm+hp)),-2/(hm*hp),2/(hp*(hm+hp))]
            d1(i,:)=[-hp/(hm*(hm+hp)),(hp-hm)/(hp*hm),hm/(hp*(hm+hp))]
        end do
    end subroutine

    pure subroutine monotone_y_row(hm,hp,nu,r)
        real(dp), intent(in) :: hm,hp,nu
        real(dp), intent(out) :: r(3)
        r(1)=nu**2*(1/(hm*(hm+hp))+.5_dp/hm)
        r(3)=nu**2/(hp*(hm+hp))
        r(2)=-r(1)-r(3)
    end subroutine

    pure subroutine operator(u,coef,xb,xd,yb,yd,cross,v)
        real(dp), intent(in) :: u(0:,0:),coef(0:,0:),xb(0:,:),xd(0:,:),yb(0:,:),yd(0:,:),cross
        real(dp), intent(out) :: v(0:,0:)
        real(dp) :: z,h
        integer :: i,j,k,nx,ny,j0,j1
        nx=ubound(u,1)
        ny=ubound(u,2)
        v=0
        do j=0,ny
            j0=max(0,j-1)
            j1=min(ny,j+1)
            do i=1,nx-1
                z=.5_dp*coef(i,j)**2*dot_product(xb(i,:),u(i-1:i+1,j))
                z=z+yb(j,1)*u(i,j0)+yb(j,2)*u(i,j)+yb(j,3)*u(i,j1)
                if (j>0.and.j<ny.and.cross/=0) then
                    h=0
                    do k=-1,1
                        h=h+yd(j,k+2)*dot_product(xd(i,:),u(i-1:i+1,j+k))
                    end do
                    z=z+cross*coef(i,j)*h
                end if
                v(i,j)=z
            end do
        end do
    end subroutine

    pure subroutine sweeps(a,ref,coef,xb,yb,h)
        real(dp), intent(inout) :: a(0:,0:)
        real(dp), intent(in) :: ref(0:,0:),coef(0:,0:),xb(0:,:),yb(0:,:),h
        real(dp) :: temp(0:max(ubound(a,1),ubound(a,2))),l,d,r,p,v
        integer :: i,j,nx,ny,j0,j1
        nx=ubound(a,1)
        ny=ubound(a,2)
        do j=0,ny
            temp(0)=0
            do i=1,nx-1
                v=.5_dp*h*coef(i,j)**2
                l=v*xb(i,1)
                d=v*xb(i,2)
                r=v*xb(i,3)
                p=1-d-l*temp(i-1)
                temp(i)=r/p
                a(i,j)=(a(i,j)-v*dot_product(xb(i,:),ref(i-1:i+1,j))+l*a(i-1,j))/p
            end do
            do i=nx-1,1,-1
                a(i,j)=a(i,j)+temp(i)*a(i+1,j)
            end do
        end do
        do i=1,nx-1
            do j=0,ny
                j0=max(0,j-1)
                j1=min(ny,j+1)
                l=h*yb(j,1)
                d=h*yb(j,2)
                r=h*yb(j,3)
                p=1-d
                if (j>0) p=p-l*temp(j-1)
                temp(j)=r/p
                v=a(i,j)-l*ref(i,j0)-d*ref(i,j)-r*ref(i,j1)
                if (j>0) v=v+l*a(i,j-1)
                a(i,j)=v/p
            end do
            do j=ny-1,0,-1
                a(i,j)=a(i,j)+temp(j)*a(i,j+1)
            end do
        end do
    end subroutine
end module

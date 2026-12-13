! ZabrModel::fullFdPrice, FdmZabrOp and HundsdorferScheme, QuantLib 1.44.
! Copyright (C) 2012, 2014 Peter Caspers and 2026 Aaditya Panikath;
! Copyright (C) 2008 Andreas Gaida, Ralph Schreyer and Klaus Spanderen.
! See licenses/quantlib-zabr-fd.txt.
module qf_zabr_fd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence
    use qf_zabr, only: zabr_parameters
    use qf_cev, only: cev_result,cev_european
    implicit none
    private
    public :: zabr_fd_price
    real(dp), parameter :: hv=.5_dp+sqrt(3._dp)/6
    type, public :: zabr_fd_result
        real(dp) :: price
        integer :: status
    end type
    type :: split_op
        real(dp), allocatable :: bx(:,:),by(:,:),dx(:,:),dy(:,:),cross(:,:),ysq(:)
    end type
    type :: factor
        real(dp), allocatable :: left(:,:),inv(:,:),upper(:,:)
    end type
contains
    pure elemental function zabr_fd_price(side,f,k,t,discount,m,forward_nodes,vol_nodes,time_steps, &
                                           reference_grid,domain_sd) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k,t,discount
        type(zabr_parameters), intent(in) :: m
        integer, intent(in), optional :: forward_nodes,vol_nodes,time_steps
        logical, intent(in), optional :: reference_grid
        real(dp), intent(in), optional :: domain_sd
        type(zabr_fd_result) :: out
        type(cev_result) :: cev
        type(split_op) :: op
        type(factor) :: x0,y0,xt,yt
        real(dp), allocatable :: x(:),y(:),u(:,:),old(:,:),a(:,:),e(:,:),w(:,:)
        real(dp) :: sd,flo,fhi,vlo,vhi,atm,v,k0,xlow,xhigh,mid,step,theta,price,pay,volsd
        integer :: nx,ny,nt,i,j,ic,jc,il,ir,nleft,nright
        logical :: ref,ok
        out=zabr_fd_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid)
        if (side/=qf_put.and.side/=qf_call) return
        if (.not.all(ieee_is_finite([f,k,t,discount,m%alpha,m%beta,m%nu,m%rho,m%gamma]))) return
        if (min(f,k)<1.e-30_dp.or.max(f,k)>1.e30_dp.or.t<0.or.t>10) return
        if (discount<1.e-20_dp.or.discount>1.e20_dp.or.m%alpha<1.e-30_dp.or.m%alpha>1.e30_dp) return
        if (m%beta<0.or.m%beta>1.or.m%gamma<.25_dp.or.m%gamma>1.5_dp) return
        if (m%nu<0.or.m%nu>8.or.abs(m%rho)>=.999_dp) return
        ref=.false.
        if (present(reference_grid)) ref=reference_grid
        nx=161
        ny=81
        nt=max(80,ceiling(96*t))
        if (ref) then
            nx=100
            ny=100
            nt=int(24*t+1)
        end if
        if (present(forward_nodes)) nx=forward_nodes
        if (present(vol_nodes)) ny=vol_nodes
        if (present(time_steps)) nt=time_steps
        if (nx<25.or.nx>801.or.ny<17.or.ny>401.or.nt<1.or.nt>4096) return
        if (t==0.or.m%nu==0) then
            cev=cev_european(side,f,k,t,m%alpha,m%beta,discount)
            out=zabr_fd_result(cev%price,cev%status)
            return
        end if
        ! Avoid imposing stock-model parity on lognormal-forward positive
        ! correlation, where a strict-local-martingale issue can arise.
        if (.not.ref.and.m%beta==1.and.m%rho>0) return
        k0=k/f
        atm=m%alpha*f**(m%beta-1)
        v=atm*sqrt(t)
        volsd=m%nu*sqrt(t)
        if (v<1.e-7_dp.or.v>1.5_dp.or.volsd>1.5_dp.or.k0<.05_dp.or.k0>5) return
        out%status=qf_no_convergence
        if (ref) then
            sd=1.5_dp*2.3263478740408408_dp
            volsd=volsd*m%alpha**(1-m%gamma)
            if (volsd>16) return
            flo=min(k0/2,exp(-sd*v))
            fhi=max(1.5_dp*k0,min(exp(sd*v),max(2/f,1.5_dp*k0)))
            vlo=exp(-sd*volsd)
            vhi=min(2/m%alpha,exp(sd*volsd))
        else
            sd=6
            if (present(domain_sd)) sd=domain_sd
            if (.not.ieee_is_finite(sd)) return
            if (sd<4.or.sd>9) return
            flo=0
            fhi=max(1.6_dp*k0,exp(min(3._dp,sd*v*exp(.6_dp*volsd))))
            vlo=0
            vhi=max(1.25_dp,exp(min(4._dp,sd*volsd)))
        end if
        xlow=min(1._dp,k0)
        xhigh=max(1._dp,k0)
        if (abs(k0-1)<1.e-10_dp) then
            xlow=1
            xhigh=1
        end if
        mid=(xlow+xhigh)/2
        if (fhi<xhigh.or.flo>=xlow.or.vhi<=1.or.vlo>=1) return
        allocate(x(nx),y(ny),u(nx,ny),old(nx,ny),a(nx,ny),e(nx,ny),w(nx,ny))
        nleft=max(4,min(nx-3,ceiling(nx*(mid-flo)/(fhi-flo))))
        nright=nx-nleft+1
        call concentrate(flo,mid,xlow,.1_dp,x(:nleft),il)
        call concentrate(mid,fhi,xhigh,.1_dp,x(nleft:),ir)
        ir=ir+nleft-1
        ic=merge(il,ir,k0>=1)
        call concentrate(vlo,vhi,1._dp,.1_dp,y,jc)
        if (nright<4.or.any(x(2:)<=x(:nx-1)).or.any(y(2:)<=y(:ny-1))) return
        call make_operator(x,y,atm,m,ref,op)
        ! Both strips use direct calls (QuantLib terminal condition) and
        ! put-call parity. With fixed payoff at the upper edge this imposes
        ! the usual martingale option boundary convention.
        do i=1,nx
            pay=max(x(i)-k0,0._dp)
            u(i,:)=pay
        end do
        step=t/(nt+5)
        theta=hv*step
        call build_factor(op%bx,op%ysq,step,x0)
        call build_factor(op%by,[1._dp],step,y0)
        call build_factor(op%bx,op%ysq,theta,xt)
        call build_factor(op%by,[1._dp],theta,yt)
        do i=1,5
            old=u
            call damp(old,step,op,x0,y0,u,ok)
            if (.not.ok) return
        end do
        do i=1,nt
            old=u
            call apply_op(old,op,e)
            a=old+step*e
            w=a
            call sweep(w,old,op,xt,yt,theta)
            u=w-old
            call apply_op(u,op,e)
            u=a+.5_dp*step*e
            call sweep(u,w,op,xt,yt,theta)
            if (.not.all(ieee_is_finite(u))) return
            if (maxval(abs(u))>8*fhi) return
        end do
        price=u(ic,jc)
        if (price<max(1-k0,0._dp)-5.e-8_dp.or.price>1+5.e-8_dp) return
        if (side==qf_put) price=price+k0-1
        if (price< -5.e-8_dp) return
        out=zabr_fd_result(discount*f*max(0._dp,price),qf_ok)
    end function zabr_fd_price

    pure subroutine concentrate(lo,hi,c,density,z,node)
        real(dp), intent(in) :: lo,hi,c,density
        real(dp), intent(out) :: z(:)
        integer, intent(out) :: node
        real(dp) :: d,l,r,w
        integer :: i,n
        n=size(z)-1
        d=density*(hi-lo)
        l=asinh((lo-c)/d)
        r=asinh((hi-c)/d)
        if (c==lo.or.c==hi) then
            node=merge(1,n+1,c==lo)
            do i=0,n
                w=l+(r-l)*i/n
                z(i+1)=c+d*sinh(w)
            end do
        else
            node=1+max(1,min(n-1,nint(-n*l/(r-l))))
            do i=1,n+1
                if (i<=node) then
                    w=l*(node-i)/(node-1)
                else
                    w=r*(i-node)/(n+1-node)
                end if
                z(i)=c+d*sinh(w)
            end do
            z(node)=c
        end if
        z(1)=lo
        z(n+1)=hi
    end subroutine concentrate

    pure subroutine make_operator(x,y,atm,m,ref,op)
        real(dp), intent(in) :: x(:),y(:),atm
        type(zabr_parameters), intent(in) :: m
        logical, intent(in) :: ref
        type(split_op), intent(out) :: op
        real(dp) :: fx(size(x)),vy(size(y)),d2(3),hm,hp
        integer :: i,j,nx,ny
        nx=size(x)
        ny=size(y)
        allocate(op%bx(3,nx),op%by(3,ny),op%dx(3,nx),op%dy(3,ny),op%cross(nx,ny))
        op%bx=0
        op%by=0
        op%dx=0
        op%dy=0
        fx=atm*x**m%beta
        vy=m%nu*y**m%gamma
        do i=2,nx-1
            call stencil(x(i)-x(i-1),x(i+1)-x(i),d2,op%dx(:,i))
            op%bx(:,i)=.5_dp*fx(i)**2*d2
        end do
        do j=2,ny-1
            call stencil(y(j)-y(j-1),y(j+1)-y(j),d2,op%dy(:,j))
            op%by(:,j)=.5_dp*vy(j)**2*d2
        end do
        if (ref) then
            hp=1/(x(2)-x(1))
            hm=1/(x(nx)-x(nx-1))
            op%dx(:,1)=[0._dp,-hp,hp]
            op%dx(:,nx)=[-hm,hm,0._dp]
            hp=1/(y(2)-y(1))
            hm=1/(y(ny)-y(ny-1))
            op%dy(:,1)=[0._dp,-hp,hp]
            op%dy(:,ny)=[-hm,hm,0._dp]
        else
            ! Absorption at alpha=0 and reflecting remote upper alpha.
            hm=vy(ny)**2/(y(ny)-y(ny-1))**2
            op%by(:,ny)=[hm,-hm,0._dp]
        end if
        do j=1,ny
            op%cross(:,j)=m%rho*fx*y(j)*vy(j)
            ! x-direction coefficient multiplies y(j)**2, saved below.
        end do
        ! The x direction depends on y while the y direction is separable.
        op%ysq=y*y
    end subroutine make_operator

    pure subroutine stencil(hm,hp,d2,d1)
        real(dp), intent(in) :: hm,hp
        real(dp), intent(out) :: d2(3),d1(3)
        d2=[2/(hm*(hm+hp)),-2/(hm*hp),2/(hp*(hm+hp))]
        d1=[-hp/(hm*(hm+hp)),(hp-hm)/(hp*hm),hm/(hp*(hm+hp))]
    end subroutine stencil

    pure subroutine apply_op(u,op,v)
        real(dp), intent(in) :: u(:,:)
        type(split_op), intent(in) :: op
        real(dp), intent(out) :: v(:,:)
        integer :: i,j,nx,ny,il,ir,jl,jr
        real(dp) :: xm(size(u,1),size(u,2)),scale
        nx=size(u,1)
        ny=size(u,2)
        do j=1,ny
            scale=op%ysq(j)
            jl=max(1,j-1)
            jr=min(ny,j+1)
            do i=1,nx
                il=max(1,i-1)
                ir=min(nx,i+1)
                xm(i,j)=op%dx(1,i)*u(il,j)+op%dx(2,i)*u(i,j)+op%dx(3,i)*u(ir,j)
                v(i,j)=scale*(op%bx(1,i)*u(il,j)+op%bx(2,i)*u(i,j)+op%bx(3,i)*u(ir,j))+ &
                    op%by(1,j)*u(i,jl)+op%by(2,j)*u(i,j)+op%by(3,j)*u(i,jr)
            end do
        end do
        do j=1,ny
            jl=max(1,j-1)
            jr=min(ny,j+1)
            v(:,j)=v(:,j)+op%cross(:,j)*(op%dy(1,j)*xm(:,jl)+op%dy(2,j)*xm(:,j)+op%dy(3,j)*xm(:,jr))
        end do
    end subroutine apply_op

    pure subroutine build_factor(b,s,h,f)
        real(dp), intent(in) :: b(:,:),s(:),h
        type(factor), intent(out) :: f
        integer :: i,j,n,m
        real(dp) :: c,den
        n=size(b,2)
        m=size(s)
        allocate(f%left(n,m),f%inv(n,m),f%upper(n,m))
        do j=1,m
            c=h*s(j)
            do i=1,n
                f%left(i,j)=c*b(1,i)
                den=1-c*b(2,i)
                if (i>1) den=den-f%left(i,j)*f%upper(i-1,j)
                f%inv(i,j)=1/den
                f%upper(i,j)=c*b(3,i)*f%inv(i,j)
            end do
        end do
    end subroutine build_factor

    pure subroutine solve_x(a,f)
        real(dp), intent(inout) :: a(:,:)
        type(factor), intent(in) :: f
        integer :: i,j,n
        n=size(a,1)
        do j=1,size(a,2)
            a(1,j)=a(1,j)*f%inv(1,j)
            do i=2,n
                a(i,j)=(a(i,j)+f%left(i,j)*a(i-1,j))*f%inv(i,j)
            end do
            do i=n-1,1,-1
                a(i,j)=a(i,j)+f%upper(i,j)*a(i+1,j)
            end do
        end do
    end subroutine solve_x

    pure subroutine solve_y(a,f)
        real(dp), intent(inout) :: a(:,:)
        type(factor), intent(in) :: f
        integer :: j,n
        n=size(a,2)
        a(:,1)=a(:,1)*f%inv(1,1)
        do j=2,n
            a(:,j)=(a(:,j)+f%left(j,1)*a(:,j-1))*f%inv(j,1)
        end do
        do j=n-1,1,-1
            a(:,j)=a(:,j)+f%upper(j,1)*a(:,j+1)
        end do
    end subroutine solve_y

    pure subroutine sweep(a,ref,op,fx,fy,h)
        real(dp), intent(inout) :: a(:,:)
        real(dp), intent(in) :: ref(:,:),h
        type(split_op), intent(in) :: op
        type(factor), intent(in) :: fx,fy
        integer :: i,j,nx,ny
        nx=size(a,1)
        ny=size(a,2)
        do j=1,ny
            do i=2,nx-1
                a(i,j)=a(i,j)-h*op%ysq(j)*dot_product(op%bx(:,i),ref(i-1:i+1,j))
            end do
        end do
        call solve_x(a,fx)
        do j=2,ny-1
            a(:,j)=a(:,j)-h*(op%by(1,j)*ref(:,j-1)+op%by(2,j)*ref(:,j)+op%by(3,j)*ref(:,j+1))
        end do
        a(:,ny)=a(:,ny)-h*(op%by(1,ny)*ref(:,ny-1)+op%by(2,ny)*ref(:,ny))
        call solve_y(a,fy)
    end subroutine sweep

    pure subroutine damp(rhs,h,op,fx,fy,x,ok)
        real(dp), intent(in) :: rhs(:,:),h
        type(split_op), intent(in) :: op
        type(factor), intent(in) :: fx,fy
        real(dp), intent(out) :: x(:,:)
        logical, intent(out) :: ok
        real(dp), allocatable :: r(:,:),r0(:,:),p(:,:),v(:,:),s(:,:),q(:,:),z(:,:),a(:,:)
        real(dp) :: goal,rho,oldrho,alpha,omega,den,beta
        integer :: nx,ny,i
        nx=size(x,1)
        ny=size(x,2)
        allocate(r(nx,ny),r0(nx,ny),p(nx,ny),v(nx,ny),s(nx,ny),q(nx,ny),z(nx,ny),a(nx,ny))
        x=rhs
        call apply_op(x,op,r)
        r=h*r
        r0=r
        goal=1.e-12_dp*max(1._dp,sqrt(sum(rhs*rhs)))
        ok=.true.
        if (sqrt(sum(r*r))<=goal) return
        ok=.false.
        p=0
        v=0
        oldrho=1
        omega=1
        alpha=1
        do i=1,400
            rho=sum(r0*r)
            if (abs(rho)<tiny(1._dp).or.abs(omega)<tiny(1._dp)) return
            beta=(rho/oldrho)*(alpha/omega)
            p=r+beta*(p-omega*v)
            q=p
            call solve_x(q,fx)
            call solve_y(q,fy)
            call apply_op(q,op,v)
            v=q-h*v
            den=sum(r0*v)
            if (abs(den)<tiny(1._dp)) return
            alpha=rho/den
            s=r-alpha*v
            x=x+alpha*q
            if (sqrt(sum(s*s))<=goal) exit
            z=s
            call solve_x(z,fx)
            call solve_y(z,fy)
            call apply_op(z,op,a)
            a=z-h*a
            den=sum(a*a)
            if (den<tiny(1._dp)) return
            omega=sum(a*s)/den
            x=x+omega*z
            r=s-omega*a
            if (.not.all(ieee_is_finite(x))) return
            if (sqrt(sum(r*r))<=goal) exit
            oldrho=rho
        end do
        call apply_op(x,op,a)
        a=rhs-x+h*a
        ok=sqrt(sum(a*a))<=8*goal
    end subroutine damp
end module qf_zabr_fd

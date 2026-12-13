! QuantLib 1.44 ZabrModel::fdPrice, FdmDupire1dOp and monotone spline.
! See licenses/quantlib-zabr-lv.txt.
module qf_zabr_lv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence
    use qf_zabr, only: zabr_parameters,zabr_local_normal_vol
    use qf_cev, only: cev_european,cev_result
    implicit none
    private
    type, public :: zabr_lv_result
        real(dp) :: price
        integer :: status
    end type
    public :: zabr_lv_price,zabr_lv_strip
    type :: tri_factors
        real(dp), allocatable :: lower(:),inv(:),upper(:)
    end type
contains
    pure elemental function zabr_lv_price(side,f,k,t,discount,m,nodes,time_steps,reference_grid,domain_sd) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k,t,discount
        type(zabr_parameters), intent(in) :: m
        integer, intent(in), optional :: nodes,time_steps
        logical, intent(in), optional :: reference_grid
        real(dp), intent(in), optional :: domain_sd
        type(zabr_lv_result) :: out,rows(1)
        call zabr_lv_strip([side],f,[k],t,discount,m,rows,nodes,time_steps,reference_grid,domain_sd)
        out=rows(1)
    end function zabr_lv_price

    pure subroutine zabr_lv_strip(side,f,strike,t,discount,m,out,nodes,time_steps,reference_grid,domain_sd)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: f,strike(:),t,discount
        type(zabr_parameters), intent(in) :: m
        type(zabr_lv_result), intent(out) :: out(:)
        integer, intent(in), optional :: nodes,time_steps
        logical, intent(in), optional :: reference_grid
        real(dp), intent(in), optional :: domain_sd
        real(dp), allocatable :: x(:),b(:,:),v(:),rhs(:),dx(:),sec(:),grad(:)
        integer, allocatable :: valid(:)
        type(cev_result) :: cev
        type(tri_factors) :: damped,cn
        real(dp) :: nan,kn,lo,hi,sd,atm,lv,hm,hp,h,time_value,p,il,ir,kmin,kmax,bs
        integer :: n,nt,i,j,k,left,right,mid
        logical :: ref
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=zabr_lv_result(nan,qf_invalid)
        if (size(side)/=size(strike).or.size(out)/=size(strike)) return
        if (.not.all(ieee_is_finite([f,t,discount,m%alpha,m%beta,m%nu,m%rho,m%gamma]))) return
        if (f<1.e-30_dp.or.f>1.e30_dp.or.t<0.or.t>10.or.discount<1.e-20_dp.or.discount>1.e20_dp) return
        if (m%alpha<1.e-30_dp.or.m%alpha>1.e30_dp.or.m%beta<0.or.m%beta>1) return
        if (m%nu<0.or.m%nu>8.or.abs(m%rho)>=.999_dp.or.m%gamma<.25_dp.or.m%gamma>1.5_dp) return
        ref=.false.
        if (present(reference_grid)) ref=reference_grid
        n=801
        nt=max(120,ceiling(120*t))
        if (ref) then
            n=500
            nt=max(1,ceiling(24*t))
        end if
        if (present(nodes)) n=nodes
        if (present(time_steps)) nt=time_steps
        if (n<32.or.n>12001.or.nt<1.or.nt>8192) return
        sd=6
        if (.not.ref.and.present(domain_sd)) sd=domain_sd
        if (.not.ieee_is_finite(sd)) return
        if (sd<4.or.sd>9) return
        valid=pack([(i,i=1,size(strike))],valid_rows(side,f,strike))
        if (size(valid)==0) return
        if (t==0.or.m%nu==0) then
            do j=1,size(valid)
                i=valid(j)
                cev=cev_european(side(i),f,strike(i),t,m%alpha,m%beta,discount)
                out(i)=zabr_lv_result(cev%price,cev%status)
            end do
            return
        end if
        if (t<1.e-10_dp) return
        atm=m%alpha*f**(m%beta-1)
        if (atm*sqrt(t)<1.e-7_dp.or.atm*sqrt(t)>1.5_dp.or.m%nu*sqrt(t)>1.5_dp) return
        out(valid)%status=qf_no_convergence
        kmin=minval(strike(valid))/f
        kmax=maxval(strike(valid))/f
        if (ref) then
            lo=min(1.e-5_dp/f,kmin/2)
            hi=max(.1_dp/f,1.5_dp*kmax)
        else
            lo=0
            hi=max(1.6_dp*kmax,exp(min(3._dp,sd*atm*sqrt(t)*exp(.6_dp*m%nu*sqrt(t)))))
        end if
        if (lo>=1.or.hi<=1.or.hi>1.e6_dp) return
        allocate(x(n),b(3,n),v(n),rhs(n),dx(n-1),sec(n-1),grad(n))
        call concentrate(lo,hi,x)
        dx=x(2:)-x(:n-1)
        if (any(dx<=0)) return
        b=0
        do i=2,n-1
            lv=zabr_local_normal_vol(f,f*x(i),m)/f
            if (.not.ieee_is_finite(lv)) return
            hm=dx(i-1)
            hp=dx(i)
            b(1,i)=lv**2/(hm*(hm+hp))
            b(3,i)=lv**2/(hp*(hm+hp))
            b(2,i)=-b(1,i)-b(3,i)
        end do
        v=max(0._dp,1-x)
        h=t/(nt+5)
        call factorize(b,h,damped)
        call factorize(b,.5_dp*h,cn)
        do k=1,5
            ! Implicit Euler damping with frozen boundary payoffs.
            rhs=v
            call solve_factors(damped,rhs,v)
        end do
        do k=1,nt
            ! The one-direction Douglas update reduces to Crank–Nicolson.
            rhs=v
            rhs(2:n-1)=rhs(2:n-1)+.5_dp*h*(b(1,2:n-1)*v(:n-2)+b(2,2:n-1)*v(2:n-1)+b(3,2:n-1)*v(3:))
            call solve_factors(cn,rhs,v)
        end do
        if (.not.all(ieee_is_finite(v))) return
        sec=(v(2:)-v(:n-1))/dx
        if (ref) then
            call natural_monotone(dx,sec,grad)
        else
            ! Linear interpolation introduces no new arbitrage between
            ! nodes. Reject an unresolved grid, rather than smoothing it.
            if (any(sec>1.e-7_dp).or.any(sec< -1-1.e-7_dp)) return
            if (any(sec(2:)<sec(:n-2)-1.e-7_dp)) return
        end if
        do j=1,size(valid)
            i=valid(j)
            kn=strike(i)/f
            if (kn<x(1).or.kn>x(n)) cycle
            left=1
            right=n
            do while (right-left>1)
                mid=(right+left)/2
                if (kn<x(mid)) then
                    right=mid
                else
                    left=mid
                end if
            end do
            bs=kn-x(left)
            if (ref) then
                il=(3*sec(left)-grad(right)-2*grad(left))/dx(left)
                ir=(grad(right)+grad(left)-2*sec(left))/dx(left)**2
                p=v(left)+bs*(grad(left)+bs*(il+bs*ir))
            else
                p=v(left)+bs*sec(left)
            end if
            time_value=p-max(1-kn,0._dp)
            if (time_value< -1.e-8_dp.or.p>1+1.e-8_dp) cycle
            p=max(0._dp,time_value)+max(real(side(i),dp)*(1-kn),0._dp)
            out(i)=zabr_lv_result(discount*f*p,qf_ok)
        end do
    end subroutine zabr_lv_strip

    pure elemental logical function valid_rows(side,f,k) result(ok)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k
        ok=.false.
        if ((side/=qf_call.and.side/=qf_put).or..not.ieee_is_finite(k)) return
        ok=k>=.015_dp*f.and.k<=8*f
    end function valid_rows

    pure subroutine concentrate(lo,hi,z)
        real(dp), intent(in) :: lo,hi
        real(dp), intent(out) :: z(:)
        real(dp) :: d,l,r,w
        integer :: i,n,j
        n=size(z)-1
        d=.1_dp*(hi-lo)
        l=asinh((lo-1)/d)
        r=asinh((hi-1)/d)
        j=max(1,min(n-1,nint(-n*l/(r-l))))
        do i=0,n
            if (i<=j) then
                w=l*(j-i)/j
            else
                w=r*(i-j)/(n-j)
            end if
            z(i+1)=1+d*sinh(w)
        end do
        z(1)=lo
        z(j+1)=1
        z(n+1)=hi
    end subroutine concentrate

    pure subroutine factorize(b,h,fact)
        real(dp), intent(in) :: b(:,:),h
        type(tri_factors), intent(out) :: fact
        real(dp) :: den
        integer :: i,n
        n=size(b,2)
        allocate(fact%lower(n),fact%inv(n),fact%upper(n))
        fact%lower=-h*b(1,:)
        do i=1,n
            den=1-h*b(2,i)
            if (i>1) den=den-fact%lower(i)*fact%upper(i-1)
            fact%inv(i)=1/den
            fact%upper(i)=-h*b(3,i)*fact%inv(i)
        end do
    end subroutine factorize

    pure subroutine solve_factors(fact,rhs,u)
        type(tri_factors), intent(in) :: fact
        real(dp), intent(in) :: rhs(:)
        real(dp), intent(out) :: u(:)
        integer :: i,n
        n=size(u)
        u(1)=rhs(1)*fact%inv(1)
        do i=2,n
            u(i)=(rhs(i)-fact%lower(i)*u(i-1))*fact%inv(i)
        end do
        do i=n-1,1,-1
            u(i)=u(i)-fact%upper(i)*u(i+1)
        end do
    end subroutine solve_factors

    pure subroutine tridiag(a,b,c,rhs,u)
        real(dp), intent(in) :: a(:),b(:),c(:),rhs(:)
        real(dp), intent(out) :: u(:)
        real(dp) :: cc(size(b)),den
        integer :: n,i
        n=size(b)
        cc(1)=c(1)/b(1)
        u(1)=rhs(1)/b(1)
        do i=2,n
            den=b(i)-a(i)*cc(i-1)
            cc(i)=c(i)/den
            u(i)=(rhs(i)-a(i)*u(i-1))/den
        end do
        do i=n-1,1,-1
            u(i)=u(i)-cc(i)*u(i+1)
        end do
    end subroutine tridiag

    pure subroutine natural_monotone(dx,s,g)
        real(dp), intent(in) :: dx(:),s(:)
        real(dp), intent(out) :: g(:)
        real(dp) :: a(size(g)),b(size(g)),c(size(g)),rhs(size(g)),pm,tmp,lim,change
        integer :: n,i
        n=size(g)
        a(1)=0
        a(n)=1
        b(1)=2
        b(n)=2
        c(1)=1
        c(n)=0
        rhs(1)=3*s(1)
        rhs(n)=3*s(n-1)
        do i=2,n-1
            a(i)=dx(i)
            c(i)=dx(i-1)
            b(i)=2*(a(i)+c(i))
            rhs(i)=3*(a(i)*s(i-1)+c(i)*s(i))
        end do
        call tridiag(a,b,c,rhs,g)
        g(1)=limited(g(1),s(1),3*abs(s(1)))
        g(n)=limited(g(n),s(n-1),3*abs(s(n-1)))
        ! Hyman filter for the reference cubic used by QuantLib.
        do i=2,n-1
            pm=(s(i-1)*dx(i)+s(i)*dx(i-1))/(dx(i)+dx(i-1))
            lim=3*min(abs(s(i-1)),abs(s(i)),abs(pm))
            change=s(i)-s(i-1)
            if (i>2) then
                if ((s(i-1)-s(i-2))*change>0) then
                    tmp=s(i-1)+dx(i-1)*(s(i-1)-s(i-2))/(dx(i-1)+dx(i-2))
                    if (pm*tmp>0.and.pm*(s(i-1)-s(i-2))>0) lim=max(lim,1.5_dp*min(abs(pm),abs(tmp)))
                end if
            end if
            if (i<n-1) then
                if (change*(s(i+1)-s(i))>0) then
                    tmp=s(i)+dx(i)*(s(i)-s(i+1))/(dx(i)+dx(i+1))
                    if (pm*tmp>0.and.-pm*change>0) lim=max(lim,1.5_dp*min(abs(pm),abs(tmp)))
                end if
            end if
            g(i)=limited(g(i),pm,lim)
        end do
    end subroutine natural_monotone

    pure elemental real(dp) function limited(s,m,b) result(v)
        real(dp), intent(in) :: s,m,b
        v=0
        if (s*m>0) v=sign(min(abs(s),b),s)
    end function limited
end module qf_zabr_lv

! QuantLib 1.44 SmileSectionRNDCalculator, two-pass log-strike/normal-quantile table.
! Copyright (C) 2026 Yassine Idyiahia. See licenses/quantlib-smile-rnd.txt.
module qf_smile_rnd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_outside_bounds,qf_no_convergence,normal_quantile
    implicit none
    private
    real(dp), parameter :: root2=sqrt(2._dp)
    abstract interface
        pure real(dp) function rnd_premium(side,k)
            import dp
            integer, intent(in) :: side
            real(dp), intent(in) :: k
        end function rnd_premium
    end interface
    type, public :: smile_rnd
        private
        real(dp) :: f=0
        real(dp), allocatable :: z(:),x(:),d(:)
    end type
    type, public :: rnd_result
        real(dp) :: value
        integer :: status
    end type
    type, public :: rnd_probability
        real(dp) :: cdf,survival
        integer :: status
    end type
    public :: fit_smile_rnd,smile_rnd_range,smile_rnd_quantile,smile_rnd_probability,smile_rnd_density
    public :: smile_rnd_tail_quantile
contains
    pure elemental real(dp) function ncdf(z) result(p)
        real(dp), intent(in) :: z
        p=.5_dp*erfc(-z/root2)
    end function ncdf

    pure real(dp) function digital(premium,side,k,gap) result(p)
        procedure(rnd_premium) :: premium
        integer, intent(in) :: side
        real(dp), intent(in) :: k,gap
        real(dp) :: a,b
        a=premium(side,k-gap/2)
        b=premium(side,k+gap/2)
        p=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([a,b]))) return
        if (min(a,b)<0.or.max(a,b)>1.e100_dp) return
        p=side*(a-b)/gap
    end function digital

    pure function smile_rnd_probability(premium,f,k) result(r)
        procedure(rnd_premium) :: premium
        real(dp), intent(in) :: f,k
        type(rnd_probability) :: r
        real(dp) :: p,nan
        integer :: s
        nan=ieee_value(0._dp,ieee_quiet_nan)
        r=rnd_probability(nan,nan,qf_invalid)
        if (.not.all(ieee_is_finite([f,k]))) return
        if (min(f,k)<1.e-60_dp.or.max(f,k)>1.e60_dp) return
        s=merge(qf_put,qf_call,k<=f)
        p=digital(premium,s,k,2.e-6_dp*k)
        r%status=qf_no_convergence
        if (.not.ieee_is_finite(p)) return
        if (p< -1.e-8_dp.or.p>1+1.e-8_dp) return
        p=max(0._dp,min(1._dp,p))
        r=rnd_probability(merge(p,1-p,s==qf_put),merge(1-p,p,s==qf_put),qf_ok)
    end function smile_rnd_probability

    pure function smile_rnd_density(premium,k) result(r)
        ! Density per unit of strike. Multiply by k for log-price density.
        procedure(rnd_premium) :: premium
        real(dp), intent(in) :: k
        type(rnd_result) :: r
        real(dp) :: a,b,g
        r=rnd_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid)
        if (.not.ieee_is_finite(k)) return
        if (k<1.e-60_dp.or.k>1.e60_dp) return
        g=max(1.e-4_dp,k*1.e-6_dp)
        ! Keep the whole centered stencil inside positive support.
        g=min(g,.25_dp*k)
        a=digital(premium,qf_call,k-g/2,g)
        b=digital(premium,qf_call,k+g/2,g)
        r%status=qf_no_convergence
        if (.not.all(ieee_is_finite([a,b]))) return
        if (a<b) return
        r=rnd_result((a-b)/g,qf_ok)
    end function smile_rnd_density

    pure subroutine fit_smile_rnd(premium,f,atm_stddev,low_strike,high_strike,model,status,nodes,n_std)
        procedure(rnd_premium) :: premium
        real(dp), intent(in) :: f,atm_stddev,low_strike,high_strike
        type(smile_rnd), intent(out) :: model
        integer, intent(out) :: status
        integer, intent(in), optional :: nodes
        real(dp), intent(in), optional :: n_std
        real(dp), allocatable :: xx(:),zz(:),x1(:),z1(:),d(:),targets(:)
        real(dp) :: lo,hi,nstd,xmin,xmax,z0
        integer :: n,nc,i,m
        logical :: ok
        status=qf_invalid
        if (.not.all(ieee_is_finite([f,atm_stddev,low_strike,high_strike]))) return
        if (low_strike<1.e-60_dp.or.low_strike>=f.or.f>=high_strike.or.high_strike>1.e60_dp) return
        if (atm_stddev<1.e-8_dp.or.atm_stddev>8) return
        n=200
        nstd=8
        if (present(nodes)) n=nodes
        if (present(n_std)) nstd=n_std
        if (.not.ieee_is_finite(nstd)) return
        if (n<4.or.n>4096.or.nstd<1.or.nstd>12) return
        lo=log(low_strike/f)
        hi=log(high_strike/f)
        status=qf_no_convergence
        call z_at(0._dp,z0,ok)
        if (.not.ok) return
        if (abs(z0)>=nstd) return
        call edge(-1,lo,-nstd,xmin)
        call edge(1,hi,nstd,xmax)
        if (xmin>=0.or.xmax<=0) return

        nc=min(n,100)
        allocate(xx(n),zz(n),targets(n),x1(n),z1(n),d(n))
        do i=1,nc
            targets(i)=xmin+(xmax-xmin)*(i-1)/(nc-1)
        end do
        call sample(targets(:nc),xx,zz,m,ok)
        if (.not.ok.or.m<4) return
        call natural_monotone(zz(2:m)-zz(:m-1),(xx(2:m)-xx(:m-1))/(zz(2:m)-zz(:m-1)),d(:m))
        do i=1,n
            targets(i)=interp(zz(:m),xx(:m),d(:m),zz(1)+(zz(m)-zz(1))*(i-1)/(n-1))
        end do
        call sample(targets,x1,z1,m,ok)
        if (.not.ok.or.m<4) return
        call natural_monotone(z1(2:m)-z1(:m-1),(x1(2:m)-x1(:m-1))/(z1(2:m)-z1(:m-1)),d(:m))
        model%f=f
        model%z=z1(:m)
        model%x=x1(:m)
        model%d=d(:m)
        status=qf_ok
    contains
        pure subroutine z_at(x,z,valid)
            real(dp), intent(in) :: x
            real(dp), intent(out) :: z
            logical, intent(out) :: valid
            real(dp) :: k,p
            integer :: s
            k=f*exp(x)
            s=merge(qf_put,qf_call,x<=0)
            p=digital(premium,s,k,2.e-6_dp*k)
            z=0
            valid=.false.
            if (.not.ieee_is_finite(p)) return
            if (p<=0.or.p>=1) return
            z=-s*normal_quantile(p)
            valid=ieee_is_finite(z)
        end subroutine z_at

        pure subroutine edge(direction,limit,target,x)
            integer, intent(in) :: direction
            real(dp), intent(in) :: limit,target
            real(dp), intent(out) :: x
            real(dp) :: h,try,z,a,b,mid
            logical :: valid
            integer :: it,j
            x=0
            h=.5_dp*atm_stddev
            do it=1,200
                try=direction*min(abs(limit),abs(x)+h)
                if (try==x) return
                call z_at(try,z,valid)
                if (.not.valid) then
                    h=h/2
                    if (h<1.e-12_dp) return
                    cycle
                end if
                if (direction*(z-target)>=0) then
                    a=x
                    b=try
                    do j=1,55
                        mid=(a+b)/2
                        if (abs(a-b)<1.e-12_dp) exit
                        call z_at(mid,z,valid)
                        if (.not.valid) return
                        if (direction*(z-target)<0) then
                            a=mid
                        else
                            b=mid
                        end if
                    end do
                    x=(a+b)/2
                    return
                end if
                x=try
                h=h*2
            end do
        end subroutine edge

        pure subroutine sample(grid,x,z,m,valid)
            real(dp), intent(in) :: grid(:)
            real(dp), intent(out) :: x(:),z(:)
            integer, intent(out) :: m
            logical, intent(out) :: valid
            real(dp) :: u
            integer :: j
            m=0
            valid=.false.
            do j=1,size(grid)
                call z_at(grid(j),u,valid)
                if (.not.valid) return
                if (m>0) then
                    ! Reject real reversals; deduplicate only roundoff flats.
                    if (u<z(m)-1.e-8_dp) then
                        valid=.false.
                        return
                    end if
                    if (u<=z(m)+1.e-12_dp) cycle
                end if
                m=m+1
                x(m)=grid(j)
                z(m)=u
            end do
        end subroutine sample
    end subroutine fit_smile_rnd

    pure subroutine smile_rnd_range(model,klo,khi,pmin,pmax,status)
        type(smile_rnd), intent(in) :: model
        real(dp), intent(out) :: klo,khi,pmin,pmax
        integer, intent(out) :: status
        integer :: n
        klo=ieee_value(0._dp,ieee_quiet_nan)
        khi=klo
        pmin=klo
        pmax=klo
        status=qf_invalid
        if (.not.allocated(model%x)) return
        n=size(model%x)
        klo=model%f*exp(model%x(1))
        khi=model%f*exp(model%x(n))
        pmin=ncdf(model%z(1))
        pmax=ncdf(model%z(n))
        status=qf_ok
    end subroutine smile_rnd_range

    pure elemental function smile_rnd_quantile(model,p,allow_saturation) result(r)
        type(smile_rnd), intent(in) :: model
        real(dp), intent(in) :: p
        logical, intent(in), optional :: allow_saturation
        type(rnd_result) :: r
        r=rnd_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid)
        if (.not.allocated(model%z).or..not.ieee_is_finite(p)) return
        if (p<=0.or.p>=1) return
        r=query_z(model,normal_quantile(p),allow_saturation)
    end function smile_rnd_quantile

    pure elemental function smile_rnd_tail_quantile(model,p,side,allow_saturation) result(r)
        ! qf_put: p=P(S<=strike); qf_call: p=P(S>strike).
        type(smile_rnd), intent(in) :: model
        real(dp), intent(in) :: p
        integer, intent(in) :: side
        logical, intent(in), optional :: allow_saturation
        type(rnd_result) :: r
        r=rnd_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid)
        if (.not.allocated(model%z).or..not.ieee_is_finite(p)) return
        if (p<=0.or.p>=1.or.(side/=qf_put.and.side/=qf_call)) return
        r=query_z(model,-side*normal_quantile(p),allow_saturation)
    end function smile_rnd_tail_quantile

    pure elemental function query_z(model,z,allow_saturation) result(r)
        type(smile_rnd), intent(in) :: model
        real(dp), intent(in) :: z
        logical, intent(in), optional :: allow_saturation
        type(rnd_result) :: r
        integer :: n
        real(dp) :: zz
        r=rnd_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid)
        n=size(model%z)
        if (z<model%z(1)-1.e-12_dp.or.z>model%z(n)+1.e-12_dp) then
            r%status=qf_outside_bounds
            if (.not.present(allow_saturation)) return
            if (.not.allow_saturation) return
        else
            r%status=qf_ok
        end if
        zz=max(model%z(1),min(model%z(n),z))
        r%value=model%f*exp(interp(model%z,model%x,model%d,zz))
    end function query_z

    pure real(dp) function interp(x,v,d,z) result(y)
        real(dp), intent(in) :: x(:),v(:),d(:),z
        integer :: lo,hi,m
        real(dp) :: h,s,u
        lo=1
        hi=size(x)
        if (z<=x(1)) then
            y=v(1)
            return
        else if (z>=x(hi)) then
            y=v(hi)
            return
        end if
        do while (hi-lo>1)
            m=(hi+lo)/2
            if (z<x(m)) then
                hi=m
            else
                lo=m
            end if
        end do
        h=x(hi)-x(lo)
        s=(v(hi)-v(lo))/h
        u=(z-x(lo))/h
        y=v(lo)+u*h*(d(lo)+u*(3*s-d(hi)-2*d(lo)+u*(d(hi)+d(lo)-2*s)))
    end function interp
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
        ! Hyman filter for the monotonic cubic used by QuantLib.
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
end module qf_smile_rnd

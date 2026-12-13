! Piecewise-constant Andreasen-Huge implicit calibration, adapted from
! QuantLib v1.41. Native grid, interpolation and least squares.
module qf_andreasen_huge
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put
    use qf_fd_mesh, only: local_generator
    use qf_fit_linalg, only: solve
    implicit none
    private
    integer, parameter, public :: ah_max_expiries=32,ah_max_strikes=64,ah_max_nodes=8193
    real(dp), parameter :: low_var=0._dp,high_var=16._dp
    type, public :: ah_slice
        real(dp) :: time,forward,discount
        real(dp), allocatable :: strikes(:),calls(:)
    end type
    type, public :: ah_surface
        private
        real(dp), allocatable :: x(:),k(:),down(:),up(:),times(:),prices(:,:),variance(:,:)
        logical, allocatable :: linearly_usable(:)
        integer :: status=qf_invalid
    end type
    type, public :: ah_fit
        type(ah_surface) :: surface
        real(dp), allocatable :: rms(:)
        integer, allocatable :: iterations(:)
        logical, allocatable :: converged(:),at_bound(:)
        integer :: status=qf_invalid
    end type
    type, public :: ah_price
        real(dp) :: call,put,local_vol
        integer :: status,local_status
    end type
    type, public :: ah_interpolated_price
        real(dp) :: call,put
        integer :: status
    end type
    public :: fit_andreasen_huge, evaluate_andreasen_huge, ah_build, evaluate_ah_linear, ah_local_vol_row
contains
    ! Build a surface from specified slab coefficients. Calibration prices
    ! are not needed by this entry point; strikes locate the discontinuities.
    pure function ah_build(slices,vols,nodes) result(out)
        type(ah_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: vols(:,:)
        integer, optional, intent(in) :: nodes
        type(ah_surface) :: out
        integer :: i,n
        integer, allocatable :: buckets(:)
        real(dp), allocatable :: row(:),c(:)
        n=1025
        if (present(nodes)) n=nodes
        if (.not.valid(slices,n)) return
        if (size(vols,2)/=size(slices)) return
        if (.not.all(ieee_is_finite(vols))) return
        if (minval(vols)<0 .or. maxval(vols)>4) return
        call initialize(slices,n,out)
        allocate(buckets(n),row(n),c(n))
        do i=1,size(slices)
            if (size(vols,1)<size(slices(i)%strikes)) return
            call label(out%x,log(slices(i)%strikes/slices(i)%forward),buckets)
            row=vols(buckets,i)**2
            out%variance(:,i)=row
            call implicit_row(out,row,out%times(i)-out%times(i-1),out%prices(:,i-1),c)
            out%prices(:,i)=c
        end do
        call validate_linear_slabs(out)
        out%status=qf_ok
    end function

    pure function fit_andreasen_huge(slices,nodes) result(out)
        type(ah_slice), intent(in) :: slices(:)
        integer, optional, intent(in) :: nodes
        type(ah_fit) :: out
        real(dp), allocatable :: rel(:),target(:),var(:),row(:),c(:)
        integer, allocatable :: buckets(:),ix(:)
        real(dp), allocatable :: w(:)
        integer :: ne,i,n,l
        n=1025
        if (present(nodes)) n=nodes
        if (.not.valid(slices,n)) return
        ne=size(slices)
        do i=1,ne
            if (.not.allocated(slices(i)%calls)) return
            if (size(slices(i)%calls)/=size(slices(i)%strikes)) return
            if (.not.all(ieee_is_finite(slices(i)%calls))) return
            if (minval(slices(i)%calls)<0 .or. maxval(slices(i)%calls)>slices(i)%forward*slices(i)%discount) return
            if (any(slices(i)%calls/(slices(i)%forward*slices(i)%discount)< &
                max(0._dp,1-slices(i)%strikes/slices(i)%forward)-1.e-10_dp)) return
        end do
        call initialize(slices,n,out%surface)
        allocate(out%rms(ne),out%iterations(ne),out%converged(ne),out%at_bound(ne),buckets(n),row(n),c(n))
        do i=1,ne
            rel=slices(i)%strikes/slices(i)%forward
            target=slices(i)%calls/(slices(i)%forward*slices(i)%discount)
            l=size(rel)
            allocate(var(l),ix(l),w(l))
            call label(out%surface%x,log(rel),buckets)
            call weights_at(out%surface%k,rel,ix,w)
            call fit_slab(out%surface,out%surface%times(i)-out%surface%times(i-1),out%surface%prices(:,i-1), &
                buckets,ix,w,target,var,c,out%iterations(i),out%converged(i),out%rms(i))
            out%at_bound(i)=any(var<=low_var+1.e-10_dp.or.var>=high_var-1.e-9_dp)
            out%rms(i)=out%rms(i)*(slices(i)%forward*slices(i)%discount)
            row=var(buckets)
            out%surface%variance(:,i)=row
            out%surface%prices(:,i)=c
            deallocate(var,ix,w)
        end do
        call validate_linear_slabs(out%surface)
        out%surface%status=qf_ok
        out%status=qf_ok
    end function

    pure function evaluate_andreasen_huge(surface,t,forward,discount,strike) result(out)
        type(ah_surface), intent(in) :: surface
        real(dp), intent(in) :: t,forward,discount,strike
        type(ah_price) :: out
        real(dp) :: xq,rel,w(1),nan,a,dt,pv,nt,prod
        integer :: i,j,n,ix(1)
        real(dp), allocatable :: c(:),curvature(:),derivative(:),v(:)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=ah_price(nan,nan,nan,qf_invalid,qf_invalid)
        if (surface%status/=qf_ok) return
        if (.not.all(ieee_is_finite([t,forward,discount,strike]))) return
        if (min(forward,discount,strike)<1.e-60_dp .or. max(forward,discount,strike)>1.e60_dp) return
        n=size(surface%x)
        nt=surface%times(ubound(surface%times,1))
        if (t<0.or.t>nt) return
        rel=strike/forward
        xq=log(rel)
        if (rel<surface%k(1).or.rel>surface%k(n)) return
        i=1
        do while(i<ubound(surface%times,1))
            if (t<surface%times(i)) exit
            i=i+1
        end do
        dt=t-surface%times(i-1)
        v=surface%variance(:,i)
        allocate(c(n),derivative(n),curvature(n))
        call implicit_row(surface,v,dt,surface%prices(:,i-1),c)
        call weights_at(surface%k,[rel],ix,w)
        j=ix(1)
        a=(1-w(1))*c(j)+w(1)*c(j+1)
        if (a<max(1-rel,0._dp)-1.e-9_dp.or.a>1+1.e-9_dp) return
        prod=discount*forward
        out%call=max(max(1-rel,0._dp),a)*prod
        out%put=max(0._dp,a+rel-1)*prod
        out%status=qf_ok
        out%local_status=qf_no_convergence
        ! dc/dt = R(dt) A c, not A c. In particular v is not the
        ! local variance returned by the adapter between fitted expiries.
        call apply_generator(surface,c,curvature)
        call implicit_row(surface,v,dt,v*curvature,derivative)
        if (j<=1.or.j>=n-1) return
        if (minval(curvature(j:j+1))<=2.e-12_dp.or.minval(derivative(j:j+1))<0) return
        w(1)=(xq-surface%x(j))/(surface%x(j+1)-surface%x(j))
        pv=(1-w(1))*sqrt(derivative(j)/curvature(j))+w(1)*sqrt(derivative(j+1)/curvature(j+1))
        out%local_vol=pv
        out%local_status=qf_ok
    end function

    ! Efficient sampling of the native AH local-vol adapter at one time.
    ! knot_side=-1 takes the left limit at an internal calibrated expiry.
    pure subroutine ah_local_vol_row(surface,t,logk,vol,status,knot_side)
        type(ah_surface), intent(in) :: surface
        real(dp), intent(in) :: t,logk(:)
        real(dp), intent(out) :: vol(size(logk))
        integer, intent(out) :: status(size(logk))
        integer, intent(in), optional :: knot_side
        real(dp), allocatable :: c(:),curvature(:),derivative(:),v(:)
        real(dp) :: dt,w,nan
        integer :: i,j,n,ne,b,side,ix(1)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        vol=nan
        status=qf_invalid
        if (surface%status/=qf_ok.or..not.ieee_is_finite(t)) return
        ne=ubound(surface%times,1)
        if (t<0.or.t>surface%times(ne)) return
        n=size(surface%x)
        side=0
        if (present(knot_side)) side=knot_side
        if (side< -1.or.side>1) return
        b=1
        do while(b<ne)
            if (t<surface%times(b).or.(side==-1.and.t==surface%times(b))) exit
            b=b+1
        end do
        dt=t-surface%times(b-1)
        v=surface%variance(:,b)
        allocate(c(n),derivative(n),curvature(n))
        call implicit_row(surface,v,dt,surface%prices(:,b-1),c)
        call apply_generator(surface,c,curvature)
        call implicit_row(surface,v,dt,v*curvature,derivative)
        do i=1,size(logk)
            if (.not.ieee_is_finite(logk(i))) cycle
            if (logk(i)<surface%x(2).or.logk(i)>=surface%x(n-1)) cycle
            status(i)=qf_no_convergence
            ! Match the scalar adapter's strike-to-grid mapping and
            ! interpolate linear in log moneyness, not price units.
            call weights_at(surface%x,[logk(i)],ix)
            j=ix(1)
            if (minval(curvature(j:j+1))<=2.e-12_dp.or.minval(derivative(j:j+1))<0) cycle
            w=(logk(i)-surface%x(j))/(surface%x(j+1)-surface%x(j))
            vol(i)=(1-w)*sqrt(derivative(j)/curvature(j))+w*sqrt(derivative(j+1)/curvature(j+1))
            status(i)=qf_ok
        end do
    end subroutine

    ! Price-only alternative between calibrated expiries. Compute both
    ! endpoint prices at the same query K/F, not at the same absolute K.
    pure elemental function evaluate_ah_linear(surface,t,forward,discount,strike) result(out)
        type(ah_surface), intent(in) :: surface
        real(dp), intent(in) :: t,forward,discount,strike
        type(ah_interpolated_price) :: out
        real(dp) :: nan,rel,w(1),left,right,alpha,a,prod
        integer :: j,i,n,ne,ix(1)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=ah_interpolated_price(nan,nan,qf_invalid)
        if (surface%status/=qf_ok) return
        if (.not.all(ieee_is_finite([t,forward,discount,strike]))) return
        if (min(forward,discount,strike)<1.e-60_dp .or. max(forward,discount,strike)>1.e60_dp) return
        ne=ubound(surface%times,1)
        if (t<surface%times(1).or.t>surface%times(ne)) return
        n=size(surface%k)
        rel=strike/forward
        if (rel<surface%k(1).or.rel>surface%k(n)) return
        i=1
        do while(i<ne)
            if (t<=surface%times(i)) exit
            i=i+1
        end do
        call weights_at(surface%k,[rel],ix,w)
        j=ix(1)
        right=(1-w(1))*surface%prices(j,i)+w(1)*surface%prices(j+1,i)
        if (t==surface%times(i)) then
            a=right
        else
            if (.not.surface%linearly_usable(i)) then
                out%status=qf_no_convergence
                return
            end if
            left=(1-w(1))*surface%prices(j,i-1)+w(1)*surface%prices(j+1,i-1)
            alpha=(t-surface%times(i-1))/(surface%times(i)-surface%times(i-1))
            a=(1-alpha)*left+alpha*right
        end if
        if (a<max(1-rel,0._dp)-1.e-9_dp.or.a>1+1.e-9_dp) return
        prod=discount*forward
        out=ah_interpolated_price(max(max(1-rel,0._dp),a)*prod,max(0._dp,a+rel-1)*prod,qf_ok)
    end function

    pure subroutine validate_linear_slabs(surface)
        type(ah_surface), intent(inout) :: surface
        logical :: previous,present_slice
        integer :: ne,n,i
        real(dp) :: slopes(size(surface%k)-1)
        ! Shape checks allow numerical noise at the finite grid boundaries.
        real(dp), parameter :: tol_slope=1.e-7_dp,tol_price=2.e-9_dp
        ne=ubound(surface%times,1)
        n=size(surface%k)
        allocate(surface%linearly_usable(ne))
        surface%linearly_usable=.false.
        previous=.false.
        do i=1,ne
            slopes=(surface%prices(2:n,i)-surface%prices(:n-1,i))/(surface%k(2:n)-surface%k(:n-1))
            present_slice=all(slopes<=tol_slope).and.all(slopes>=-1-tol_slope).and. &
                all(slopes(2:)-slopes(:n-2)>=-tol_slope)
            if (i>1) surface%linearly_usable(i)=present_slice.and.previous.and. &
                all(surface%prices(:,i)-surface%prices(:,i-1)>=-tol_price)
            previous=present_slice
        end do
    end subroutine

    pure logical function valid(s,n) result(ok)
        type(ah_slice), intent(in) :: s(:)
        integer, intent(in) :: n
        integer :: i,l
        real(dp) :: previous
        ok=.false.
        if (size(s)<1.or.size(s)>ah_max_expiries.or.n<129.or.n>ah_max_nodes) return
        previous=0
        do i=1,size(s)
            if (.not.allocated(s(i)%strikes)) return
            l=size(s(i)%strikes)
            if (l<1.or.l>ah_max_strikes) return
            if (.not.all(ieee_is_finite([s(i)%time,s(i)%forward,s(i)%discount,s(i)%strikes]))) return
            if (s(i)%time<=previous.or.s(i)%time>50) return
            if (min(s(i)%forward,s(i)%discount,minval(s(i)%strikes))<1.e-60_dp) return
            if (max(s(i)%forward,s(i)%discount,maxval(s(i)%strikes))>1.e60_dp) return
            if (any(s(i)%strikes(2:)<=s(i)%strikes(:l-1))) return
            if (maxval(abs(log(s(i)%strikes/s(i)%forward)))>3) return
            previous=s(i)%time
        end do
        ok=.true.
    end function

    pure subroutine initialize(s,n,out)
        type(ah_slice), intent(in) :: s(:)
        integer, intent(in) :: n
        type(ah_surface), intent(out) :: out
        real(dp) :: left,right,lo,hi,center,weight,h
        integer :: i,j,ne
        logical :: one
        ne=size(s)
        left=-2.5_dp
        right=2.5_dp
        do i=1,ne
            left=min(left,log(s(i)%strikes(1)/s(i)%forward)-2)
            right=max(right,log(s(i)%strikes(size(s(i)%strikes))/s(i)%forward)+2)
        end do
        allocate(out%x(n),out%k(n),out%down(n),out%up(n),out%times(0:ne),out%prices(n,0:ne),out%variance(n,ne))
        ! Asinh grid concentrated at the forward kink, with zero as a node.
        h=.05_dp
        lo=asinh(left/h)
        hi=asinh(right/h)
        center=-lo/(hi-lo)
        j=1+nint(center*(n-1))
        do i=1,n
            if (i<=j) then
                weight=lo*(j-i)/(j-1)
            else
                weight=hi*(i-j)/(n-j)
            end if
            out%x(i)=h*sinh(weight)
        end do
        out%k=exp(out%x)
        out%times=[0._dp,s%time]
        out%prices(:,0)=max(0._dp,1-out%k)
        out%down=0
        out%up=0
        do i=2,n-1
            ! Exponentially fitted half-generator for dxx-dx. It annihilates
            ! affine functions of normalized strike exactly, preserving parity.
            call local_generator(out%x(i)-out%x(i-1),out%x(i+1)-out%x(i),1._dp,0._dp,out%down(i),out%up(i),one)
        end do
    end subroutine

    pure subroutine label(grid,knots,buckets)
        real(dp), intent(in) :: grid(:),knots(:)
        integer, intent(out) :: buckets(:)
        integer :: i,j
        j=1
        do i=1,size(grid)
            do while(j<size(knots))
                if (grid(i)<=(knots(j)+knots(j+1))/2) exit
                j=j+1
            end do
            buckets(i)=j
        end do
    end subroutine

    pure subroutine weights_at(grid,queries,ix,w)
        real(dp), intent(in) :: grid(:),queries(:)
        integer, intent(out) :: ix(:)
        real(dp), intent(out), optional :: w(:)
        integer :: lo,hi,mid,i
        do i=1,size(queries)
            lo=1
            hi=size(grid)
            do while(hi-lo>1)
                mid=(lo+hi)/2
                if (queries(i)<grid(mid)) then
                    hi=mid
                else
                    lo=mid
                end if
            end do
            ix(i)=lo
            if (present(w)) w(i)=(queries(i)-grid(lo))/(grid(hi)-grid(lo))
        end do
    end subroutine

    pure subroutine apply_generator(s,c,z)
        type(ah_surface), intent(in) :: s
        real(dp), intent(in) :: c(:)
        real(dp), intent(out) :: z(:)
        integer :: n
        n=size(c)
        z=0
        z(2:n-1)=s%down(2:n-1)*(c(:n-2)-c(2:n-1))+s%up(2:n-1)*(c(3:)-c(2:n-1))
    end subroutine

    pure subroutine factor(s,vol,dt,lower,upper,pinv)
        type(ah_surface), intent(in) :: s
        real(dp), intent(in) :: vol(:),dt
        real(dp), intent(out) :: lower(:),upper(:),pinv(:)
        real(dp) :: sumrow,left,right
        integer :: i
        upper(1)=0
        lower(1)=0
        pinv(1)=1
        do i=2,size(vol)
            left=dt*vol(i)*s%down(i)
            right=dt*vol(i)*s%up(i)
            ! The factored row still has strictly positive sum.
            sumrow=1+right+left*(1+upper(i-1))
            pinv(i)=1/sumrow
            lower(i)=-left
            upper(i)=-right*pinv(i)
        end do
    end subroutine

    pure subroutine solve_row(lower,upper,pinv,b,c)
        real(dp), intent(in) :: lower(:),upper(:),pinv(:),b(:)
        real(dp), intent(out) :: c(:)
        integer :: i
        c(1)=b(1)
        do i=2,size(c)
            c(i)=(b(i)-lower(i)*c(i-1))*pinv(i)
        end do
        do i=size(c)-1,1,-1
            c(i)=c(i)-upper(i)*c(i+1)
        end do
    end subroutine

    pure subroutine implicit_row(s,v,dt,b,c)
        type(ah_surface), intent(in) :: s
        real(dp), intent(in) :: v(:),dt,b(:)
        real(dp), intent(out) :: c(:)
        real(dp) :: l(size(b)),u(size(b)),p(size(b))
        ! Generator has zero boundary rows; a derivative RHS therefore
        ! already has zero boundaries. No special boundary reset needed.
        call factor(s,v,dt,l,u,p)
        call solve_row(l,u,p,b,c)
    end subroutine

    pure subroutine fit_slab(s,dt,prior,bucket,ix,w,target,v,c,iterations,converged,rms)
        type(ah_surface), intent(in) :: s
        real(dp), intent(in) :: dt,prior(:),w(:),target(:)
        integer, intent(in) :: bucket(:),ix(:)
        real(dp), intent(out) :: v(:),c(:),rms
        integer, intent(out) :: iterations
        logical, intent(out) :: converged
        real(dp) :: l(size(c)),u(size(c)),p(size(c)),der(size(c)),rough(size(c)),rhs(size(c)),cand(size(c))
        real(dp) :: jac(size(v),size(v)),mat(size(v),size(v)),normal(size(v),size(v))
        real(dp) :: g(size(v)),step(size(v)),trial(size(v)),resid(size(v)),newres(size(v))
        real(dp) :: cost,newcost,lambda,normal_scale
        integer :: i,j
        logical :: ok,accepted,active(size(v))
        v=.25_dp**2
        call factor(s,v(bucket),dt,l,u,p)
        call solve_row(l,u,p,prior,c)
        resid=(1-w)*c(ix)+w*c(ix+1)-target
        cost=dot_product(resid,resid)
        lambda=1.e-5_dp
        converged=.false.
        do iterations=1,80
            if (cost<=1.e-22_dp*size(v)) then
                converged=.true.
                exit
            end if
            call apply_generator(s,c,rough)
            do i=1,size(v)
                rhs=merge(dt*rough,0._dp,bucket==i)
                call solve_row(l,u,p,rhs,der)
                jac(:,i)=(1-w)*der(ix)+w*der(ix+1)
            end do
            normal=matmul(transpose(jac),jac)
            g=matmul(transpose(jac),resid)
            active=(v<=low_var.and.g>0).or.(v>=high_var.and.g<0)
            where(active) g=0
            normal_scale=max(1.e-12_dp,maxval(abs(normal)))
            if (maxval(abs(g))<=1.e-11_dp*sqrt(normal_scale)) then
                converged=.true.
                exit
            end if
            accepted=.false.
            do j=1,16
                mat=normal
                do i=1,size(v)
                    if (active(i)) then
                        mat(i,:)=0
                        mat(:,i)=0
                        mat(i,i)=normal_scale
                    else
                        mat(i,i)=mat(i,i)+lambda*max(mat(i,i),1.e-6_dp*normal_scale)
                    end if
                end do
                step=-g
                call solve(mat,step,ok)
                if (ok) then
                    trial=max(low_var,min(high_var,v+step))
                    call implicit_row(s,trial(bucket),dt,prior,cand)
                    newres=(1-w)*cand(ix)+w*cand(ix+1)-target
                    newcost=dot_product(newres,newres)
                    if (newcost<cost) then
                        v=trial
                        c=cand
                        resid=newres
                        cost=newcost
                        lambda=max(1.e-11_dp,lambda/3)
                        call factor(s,v(bucket),dt,l,u,p)
                        accepted=.true.
                        exit
                    end if
                end if
                lambda=10*lambda
            end do
            if (.not.accepted) exit
        end do
        iterations=min(iterations,80)
        rms=sqrt(cost/size(v))
    end subroutine
end module

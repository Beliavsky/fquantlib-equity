! Discrete strike no-arbitrage fit at a fixed forward and discount factor.
module qf_call_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_dense_projection, only: project_polytope
    implicit none
    private
    integer, parameter, public :: call_fit_infeasible = 30
    real(dp), parameter :: tol = 128*epsilon(1._dp)
    integer, parameter :: iteration_limit = 100000
    type, public :: call_fit_result
        real(dp), allocatable :: price(:)
        real(dp) :: relaxation
        integer :: status,iterations
    end type call_fit_result
    public :: fit_call_prices
contains
    pure function fit_call_prices(k,bid,ask,mid) result(out)
        ! k = K/F; all prices and relaxation are in units of D*F.
        real(dp), intent(in) :: k(:),bid(:),ask(:),mid(:)
        type(call_fit_result) :: out
        real(dp), allocatable :: x(:),bottom(:),top(:),lo(:),hi(:),z(:),box(:),dual(:),coef(:,:),bound(:)
        integer, allocatable :: ind(:,:)
        real(dp) :: left,right,d,u,largest,w,delta,q,old(3),a(3)
        integer :: n,i,j,h,pass,rows
        logical :: feasible
        out%status = qf_invalid
        out%iterations = 0
        out%relaxation = ieee_value(0._dp,ieee_quiet_nan)
        n = size(k)
        if (n < 1 .or. size(bid) /= n .or. size(ask) /= n .or. size(mid) /= n) return
        if (.not. all(ieee_is_finite(k))) return
        if (.not. all(ieee_is_finite(bid)) .or. .not. all(ieee_is_finite(ask)) .or. .not. all(ieee_is_finite(mid))) return
        if (k(1) < 1.e-8_dp .or. maxval(k) > 1.e6_dp) return
        if (any(k(2:)-k(:n-1) < 1.e-8_dp*max(1._dp,k(2:)))) return
        if (max(maxval(abs(bid)),maxval(abs(ask)),maxval(abs(mid))) > 1.e6_dp) return
        ! A crossed intersection of translated call/put ranges is allowed
        ! as input: feasibility (and relaxation) must detect it.
        x = [0._dp,k]
        bottom = [1._dp,max(0._dp,1-k)]
        top = spread(1._dp,1,n+1)
        lo = max(bottom,[1._dp,bid])
        hi = min(top,[1._dp,ask])
        feasible = feasible_box(x,lo,hi)
        if (.not. feasible) then
            left = 0
            ! Intrinsic is feasible after widening by at most this amount.
            right = max(0._dp,maxval(bid-bottom(2:)),maxval(bottom(2:)-ask))
            do i = 1,80
                d = left+(right-left)/2
                if (d == left .or. d == right) exit
                lo(2:) = max(bottom(2:),bid-d)
                hi(2:) = min(top(2:),ask+d)
                if (feasible_box(x,lo,hi)) then
                    right = d
                else
                    left = d
                end if
            end do
            out%relaxation = right
            out%status = call_fit_infeasible
            return
        end if
        out%relaxation = 0
        ! Resolve tiny reversed bounds, which the feasibility test accepts
        ! only within its floating-point tolerance.
        where (lo > hi) lo = hi+(lo-hi)/2
        hi = max(lo,hi)
        z = [1._dp,mid]
        if (all(z >= lo-tol .and. z <= hi+tol)) then
            if (strike_error(x,min(hi,max(lo,z))) <= tol) then
                out%price = min(hi(2:),max(lo(2:),z(2:)))
                out%status = qf_ok
                return
            end if
        end if

        ! Dykstra's projection onto the box and sparse strike halfspaces.
        ! The dual correction for a halfspace is along its unit normal.
        rows = 3*n-1
        allocate(ind(3,rows),coef(3,rows),bound(rows),dual(rows),box(n+1))
        box = 0
        dual = 0
        do i = 1,n
            j = 2*i-1
            ind(:,j) = [i,i+1,i]
            coef(:,j) = [-1._dp,1._dp,0._dp]/sqrt(2._dp)
            bound(j) = 0
            ind(:,j+1) = ind(:,j)
            coef(:,j+1) = -coef(:,j)
            bound(j+1) = (x(i+1)-x(i))/sqrt(2._dp)
        end do
        do i = 1,n-1
            j = 2*n+i
            ind(:,j) = [i,i+1,i+2]
            w = (x(i+1)-x(i))/(x(i+2)-x(i))
            a = [w-1,1._dp,-w]
            coef(:,j) = a/sqrt(sum(a*a))
            bound(j) = 0
        end do
        if (n <= 192) then
            call active_projection(x,lo,hi,mid,ind,coef,bound,z,out%iterations,feasible)
            if (feasible) then
                out%price = z(2:)
                out%status = qf_ok
                return
            end if
            z = [1._dp,mid]
        end if
        do pass = 1,iteration_limit
            largest = 0
            do i = 1,n+1
                u = z(i)+box(i)
                d = min(hi(i),max(lo(i),u))
                box(i) = u-d
                largest = max(largest,abs(d-z(i)))
                z(i) = d
            end do
            do j = 1,rows
                old = z(ind(:,j))
                a = coef(:,j)
                q = max(0._dp,dot_product(a,old)+dual(j)-bound(j))
                delta = dual(j)-q
                dual(j) = q
                do h = 1,3
                    if (a(h) /= 0) z(ind(h,j)) = old(h)+delta*a(h)
                end do
                largest = max(largest,abs(delta))
            end do
            out%iterations = pass
            if (largest <= 4*tol) then
                if (strike_error(x,min(hi,max(lo,z))) <= 16*tol) then
                    out%price = min(hi(2:),max(lo(2:),z(2:)))
                    out%status = qf_ok
                    return
                end if
            end if
        end do
        out%status = qf_no_convergence
    end function fit_call_prices

    pure subroutine active_projection(x,lo,hi,mid,ind,coef,bound,z,iterations,ok)
        real(dp), intent(in) :: x(:),lo(:),hi(:),mid(:),coef(:,:),bound(:)
        integer, intent(in) :: ind(:,:)
        real(dp), intent(out) :: z(:)
        integer, intent(out) :: iterations
        logical, intent(out) :: ok
        real(dp), allocatable :: a(:,:),b(:),c(:),projected(:)
        integer :: n,rows,total,i,j,h
        n = size(mid)
        rows = size(bound)
        total = rows+2*n
        iterations = 0
        call box_hull(x,lo,hi,ok,z)
        if (.not. ok) return
        ok = .false.
        allocate(a(n,total),b(total),c(n),projected(n))
        a = 0
        b(:rows) = bound
        do i = 1,rows
            do h = 1,3
                j = ind(h,i)-1
                if (j == 0) then
                    b(i) = b(i)-coef(h,i)    ! c(0)=1 fixed
                else
                    a(j,i) = a(j,i)+coef(h,i)
                end if
            end do
        end do
        do j = 1,n
            i = rows+2*j-1
            a(j,i) = 1
            a(j,i+1) = -1
            b(i) = hi(j+1)
            b(i+1) = -lo(j+1)
        end do
        c = z(2:)
        call project_polytope(a,b,mid,c,projected,iterations,ok)
        if (ok) then
            z = [1._dp,min(hi(2:),max(lo(2:),projected))]
            ok = maxval(matmul(z(2:),a)-b) <= 32*tol .and. strike_error(x,z) <= 32*tol
        end if
    end subroutine active_projection

    pure function strike_error(x,c) result(err)
        real(dp), intent(in) :: x(:),c(:)
        real(dp) :: err,d,w
        integer :: i
        err = 0
        do i = 1,size(c)-1
            d = c(i+1)-c(i)
            err = max(err,d,-d-(x(i+1)-x(i)))
            if (i == size(c)-1) exit
            w = (x(i+1)-x(i))/(x(i+2)-x(i))
            err = max(err,c(i+1)-((1-w)*c(i)+w*c(i+2)))
        end do
    end function strike_error

    pure subroutine box_hull(x,lo,hi,ok,point)
        real(dp), intent(in) :: x(:),lo(:),hi(:)
        logical, intent(out) :: ok
        real(dp), intent(out) :: point(:)
        real(dp) :: y(size(hi)),w
        integer :: hull(size(hi)),m,i,j,a,b
        ok = .false.
        if (any(lo > hi+tol)) return
        y = hi
        ! Tighten uppers by the slope bounds, then take the lower convex
        ! hull. All chords of the tightened uppers have slope in [-1,0],
        ! so this is the greatest feasible convex minorant of the uppers.
        do i = 2,size(y)
            y(i) = min(y(i),y(i-1))
        end do
        do i = size(y)-1,1,-1
            y(i) = min(y(i),y(i+1)+(x(i+1)-x(i)))
        end do
        m = 0
        do i = 1,size(y)
            do while (m >= 2)
                a = hull(m-1)
                b = hull(m)
                if ((y(b)-y(a))*(x(i)-x(b)) < (y(i)-y(b))*(x(b)-x(a))) exit
                m = m-1
            end do
            m = m+1
            hull(m) = i
        end do
        do j = 1,m-1
            a = hull(j)
            b = hull(j+1)
            do i = a,b
                w = (x(i)-x(a))/(x(b)-x(a))
                point(i) = (1-w)*y(a)+w*y(b)
                if (point(i) < lo(i)-tol) return
            end do
        end do
        ok = .true.
    end subroutine box_hull

    pure function feasible_box(x,lo,hi) result(ok)
        real(dp), intent(in) :: x(:),lo(:),hi(:)
        logical :: ok
        real(dp) :: point(size(x))
        call box_hull(x,lo,hi,ok,point)
    end function feasible_box
end module qf_call_fit

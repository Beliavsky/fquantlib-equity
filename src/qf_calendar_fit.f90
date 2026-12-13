! Joint strike and calendar repair on the observed piecewise-linear price grids.
module qf_calendar_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_dense_projection, only: project_polytope
    use qf_feasible_lp, only: feasible_lp_max
    implicit none
    private
    integer, parameter, public :: calendar_fit_infeasible = 31, calendar_fit_limit = 32
    integer, parameter, public :: max_joint_knots = 192, max_joint_expiries = 32
    type, public :: calendar_fit_result
        real(dp), allocatable :: price(:)
        real(dp) :: relaxation
        integer :: status,iterations,overlap_pairs,uncovered_pairs,calendar_constraints
    end type calendar_fit_result
    public :: fit_calendar_prices, calendar_fit_status_name
contains
    pure function fit_calendar_prices(counts,k,bid,ask,mid,pv) result(out)
        ! counts indexes ascending expiry slices; k=K/F, prices in D*F
        ! units. pv=D*F by knot, used for a uniform *currency* relaxation.
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: k(:),bid(:),ask(:),mid(:),pv(:)
        type(calendar_fit_result) :: out
        real(dp), allocatable :: a(:,:),b(:),d(:,:),rhs(:),obj(:),sol(:),seed(:),z(:)
        integer :: n,ne,cap,m,i,j,h,first,last,start(size(counts)+1),u,v,lft,rgt,base
        real(dp) :: left,right,x,w,scale,rmax,slack
        logical :: ok
        out%status = qf_invalid
        out%iterations = 0
        out%relaxation = ieee_value(0._dp,ieee_quiet_nan)
        out%overlap_pairs = 0
        out%uncovered_pairs = 0
        out%calendar_constraints = 0
        ne = size(counts)
        n = size(k)
        if (ne < 2 .or. any(counts < 2)) return
        if (ne > max_joint_expiries .or. n > max_joint_knots) then
            out%status = calendar_fit_limit
            return
        end if
        if (any(counts > n) .or. sum(counts) /= n) return
        if (size(bid) /= n .or. size(ask) /= n .or. size(mid) /= n .or. size(pv) /= n) return
        if (.not. all(ieee_is_finite(k)) .or. .not. all(ieee_is_finite(pv))) return
        if (.not. all(ieee_is_finite(bid)) .or. .not. all(ieee_is_finite(ask)) .or. .not. all(ieee_is_finite(mid))) return
        if (minval(k) < 1.e-8_dp .or. maxval(k) > 1.e6_dp) return
        if (minval(pv) < 1.e-100_dp .or. maxval(pv) > 1.e100_dp) return
        if (minval(pv)/maxval(pv) < 1.e-8_dp) return
        if (max(maxval(abs(bid)),maxval(abs(ask)),maxval(abs(mid))) > 1.e6_dp) return

        cap = (ne+6)*n
        allocate(a(n,cap),b(cap),seed(n),z(n))
        a = 0
        m = 0
        start(1) = 1
        do h = 1,ne
            start(h+1) = start(h)+counts(h)
            first = start(h)
            last = start(h+1)-1
            if (any(k(first+1:last)-k(first:last-1) < 1.e-8_dp*max(1._dp,k(first+1:last)))) return
            do i = first,last
                m = m+1; a(i,m) = 1; b(m) = 1
                m = m+1; a(i,m) = -1; b(m) = -max(0._dp,1-k(i))
                if (i > first) then
                    m = m+1
                    a(i,m) = 1; a(i-1,m) = -1; b(m) = 0
                    m = m+1
                    a(i,m) = -1; a(i-1,m) = 1; b(m) = k(i)-k(i-1)
                end if
                if (i == last) cycle
                m = m+1
                a(i,m) = 1
                if (i == first) then
                    w = k(i)/k(i+1)
                    b(m) = 1-w   ! C(0)/(D*F)=1
                else
                    w = (k(i)-k(i-1))/(k(i+1)-k(i-1))
                    a(i-1,m) = w-1
                    b(m) = 0
                end if
                a(i+1,m) = -w
            end do
        end do
        do i = 1,ne-1
            do j = i+1,ne
                u = start(i); v = start(j)
                lft = start(i+1)-1; rgt = start(j+1)-1
                left = max(k(u),k(v))
                right = min(k(lft),k(rgt))
                if (left > right) then
                    out%uncovered_pairs = out%uncovered_pairs+1
                    cycle
                end if
                out%overlap_pairs = out%overlap_pairs+1
                u = u+count(k(u:lft) < left)
                v = v+count(k(v:rgt) < left)
                do while (u <= lft .or. v <= rgt)
                    x = huge(0._dp)
                    if (u <= lft) x = k(u)
                    if (v <= rgt) x = min(x,k(v))
                    if (x > right) exit
                    m = m+1
                    call interp_row(k,x,start(i),lft,1._dp,a(:,m))
                    call interp_row(k,x,start(j),rgt,-1._dp,a(:,m))
                    b(m) = 0
                    out%calendar_constraints = out%calendar_constraints+1
                    if (u <= lft) then
                        if (k(u) == x) u = u+1
                    end if
                    if (v <= rgt) then
                        if (k(v) == x) v = v+1
                    end if
                end do
            end do
        end do
        base = m
        do i = 1,n
            m = m+1; a(i,m) = 1; b(m) = ask(i)
            m = m+1; a(i,m) = -1; b(m) = -bid(i)
        end do
        if (maxval(matmul(mid,a(:,:m))-b(:m)) <= 128*epsilon(1._dp)) then
            out%price = mid
            out%relaxation = 0
            out%status = qf_ok
            return
        end if

        ! Known feasible start is c=1 and relaxation=rmax. LP variables are
        ! y=1-c and t=rmax-relaxation. Maximize t, without artificial variables.
        scale = maxval(pv)
        rmax = max(0._dp,maxval((1-ask)*(pv/scale)),maxval((bid-1)*(pv/scale)))+1.e-12_dp
        allocate(d(m+1,n+1),rhs(m+1),obj(n+1),sol(n+1))
        d = 0
        d(:m,:n) = -transpose(a(:,:m))
        rhs(:m) = b(:m)-sum(a(:,:m),dim=1)
        do i = 1,n
            h = base+2*i-1
            w = scale/pv(i)
            d(h:h+1,n+1) = w
            rhs(h:h+1) = rhs(h:h+1)+w*rmax
            ! Keep quote rows of the tableau on a common numerical scale.
            d(h:h+1,:) = d(h:h+1,:)/w
            rhs(h:h+1) = rhs(h:h+1)/w
        end do
        d(m+1,n+1) = 1
        rhs(m+1) = rmax
        obj = 0
        obj(n+1) = 1
        out%status = qf_no_convergence
        call feasible_lp_max(d,rhs,obj,sol,ok)
        if (.not. ok) return
        seed = 1-sol(:n)
        slack = max(0._dp,rmax-sol(n+1))
        if (slack > 5.e-11_dp) then
            out%relaxation = scale*slack
            out%status = calendar_fit_infeasible
            return
        end if
        if (maxval(matmul(seed,a(:,:m))-b(:m)) > 2.e-11_dp) return
        out%relaxation = 0
        call project_polytope(a(:,:m),b(:m),mid,seed,z,out%iterations,ok)
        if (.not. ok) call fallback(a(:,:m),b(:m),mid,z,out%iterations,ok)
        if (.not. ok) return
        out%price = z
        out%status = qf_ok
    end function fit_calendar_prices

    pure subroutine interp_row(k,x,first,last,sign,a)
        real(dp), intent(in) :: k(:),x,sign
        integer, intent(in) :: first,last
        real(dp), intent(inout) :: a(:)
        integer :: i
        real(dp) :: w
        if (x == k(last)) then
            a(last) = sign
            return
        end if
        i = first+count(k(first:last) <= x)-1
        w = (x-k(i))/(k(i+1)-k(i))
        a(i) = sign*(1-w)
        a(i+1) = sign*w
    end subroutine interp_row

    pure subroutine fallback(a,b,mid,z,iterations,ok)
        real(dp), intent(in) :: a(:,:),b(:),mid(:)
        real(dp), intent(out) :: z(:)
        integer, intent(out) :: iterations
        logical, intent(out) :: ok
        real(dp) :: dual(size(b)),norm2a(size(b)),q,d,max_move
        integer :: i,j
        norm2a = sum(a*a,dim=1)
        dual = 0
        z = mid
        ok = .false.
        do i = 1,100000
            max_move = 0
            do j = 1,size(b)
                if (norm2a(j) == 0) cycle
                q = max(0._dp,dual(j)+(dot_product(z,a(:,j))-b(j))/norm2a(j))
                d = dual(j)-q
                z = z+d*a(:,j)
                dual(j) = q
                max_move = max(max_move,abs(d))
            end do
            iterations = i
            if (max_move > 2.e-13_dp) cycle
            if (maxval(matmul(z,a)-b) > 2.e-12_dp) cycle
            ok = .true.
            return
        end do
    end subroutine fallback

    pure function calendar_fit_status_name(status) result(name)
        use qf_discount, only: curve_status_name
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(calendar_fit_infeasible)
            name = 'joint_fit_infeasible'
        case(calendar_fit_limit)
            name = 'joint_fit_limit'
        case default
            name = curve_status_name(status)
        end select
    end function calendar_fit_status_name
end module qf_calendar_fit

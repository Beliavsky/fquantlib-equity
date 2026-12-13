! One-expiry model-free bounds on a strict lower-tail probability.
module qf_tail_bounds
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_outside_bounds, qf_no_convergence
    use qf_feasible_lp, only: feasible_lp_max
    implicit none
    private
    integer, parameter, public :: tail_max_quotes = 256
    real(dp), parameter :: feas_tol = 3.e-10_dp, witness_tol = 2.e-11_dp
    type, public :: tail_quote
        integer :: side
        real(dp) :: strike, bid, ask
    end type
    type, public :: tail_bounds_result
        real(dp) :: lower, upper, width
        integer :: status
    end type
    public :: risk_neutral_tail_bounds
contains
    pure function risk_neutral_tail_bounds(forward, discount, threshold, quotes) result(out)
        real(dp), intent(in) :: forward, discount, threshold
        type(tail_quote), intent(in) :: quotes(:)
        type(tail_bounds_result) :: out
        real(dp), allocatable :: knots(:), a(:,:), b(:), obj(:), feasible(:)
        real(dp) :: strike, scale, premium_unit, witness, lo, hi, nan
        logical, allocatable :: keep(:)
        logical :: removed, ok
        integer :: nq, nk, n, i, j, cut, row, status
        nan = ieee_value(0._dp, ieee_quiet_nan)
        out = tail_bounds_result(nan,nan,nan,qf_invalid)
        nq = size(quotes)
        if (nq > tail_max_quotes) return
        if (.not. all(ieee_is_finite([forward,discount,threshold]))) return
        if (min(forward,discount) < 1.e-100_dp .or. max(forward,discount) > 1.e100_dp) return
        if (threshold < 0 .or. threshold > 1.e6_dp*forward) return
        premium_unit = discount*forward
        allocate(knots(nq+3))
        knots(1:2) = [0._dp,threshold]
        nk = 2
        if (threshold == 0) nk = 1
        do i = 1,nq
            if (quotes(i)%side /= qf_call .and. quotes(i)%side /= qf_put) return
            if (.not. all(ieee_is_finite([quotes(i)%strike,quotes(i)%bid,quotes(i)%ask]))) return
            strike = quotes(i)%strike
            if (strike <= 0 .or. strike > 1.e6_dp*forward) return
            if (quotes(i)%bid < 0 .or. quotes(i)%ask < quotes(i)%bid) return
            ! Clip a loose ask later; reject an impossible bid without overflowing scale products.
            if (any(knots(:nk) == strike)) cycle
            nk = nk+1
            knots(nk) = strike
        end do
        do i = 2,nk
            strike = knots(i)
            j = i-1
            do while (j >= 1)
                if (knots(j) <= strike) exit
                knots(j+1) = knots(j)
                j = j-1
            end do
            knots(j+1) = strike
        end do
        cut = 0
        if (threshold > 0) then
            cut = findloc(knots(:nk),threshold,dim=1)
            ! The first copy is the left-hand limit, the second is the actual threshold.
            knots(cut+1:nk+1) = knots(cut:nk)
            nk = nk+1
        end if
        knots(:nk) = knots(:nk)/forward
        n = nk+1                 ! Final column is first-moment excess, not probability mass.
        allocate(a(4+2*nq,n), b(4+2*nq), obj(n), feasible(n), keep(n))
        a = 0
        a(1,:nk) = 1
        a(2,:) = -a(1,:)
        a(3,:nk) = knots(:nk)
        a(3,n) = 1
        a(4,:) = -a(3,:)
        b(:4) = [1._dp,-1._dp,1._dp,-1._dp]
        do i = 1,nq
            strike = quotes(i)%strike/forward
            row = 4+2*i
            if (quotes(i)%side == qf_call) then
                a(row-1,:nk) = max(knots(:nk)-strike,0._dp)
                a(row-1,n) = 1
                scale = 1._dp
            else
                a(row-1,:nk) = max(strike-knots(:nk),0._dp)
                scale = strike
            end if
            if (quotes(i)%bid > premium_unit*scale) then
                out%status = qf_outside_bounds
                return
            end if
            b(row-1) = min(quotes(i)%ask,premium_unit*scale)/premium_unit
            b(row) = -quotes(i)%bid/premium_unit
            a(row,:) = -a(row-1,:)
        end do

        keep = .true.
        do
            call find_feasible(a,b,keep,feasible,status)
            if (status /= qf_ok) then
                out%status = status
                return
            end if
            out%status = qf_no_convergence
            removed = .false.
            ! Left-limit mass can be moved just below the threshold while
            ! preserving each payoff if there is also mass at the preceding knot.
            if (cut > 0) then
                if (keep(cut)) then
                    obj = 0
                    obj(cut-1) = 1
                    call optimize(a,b,keep,feasible,obj,witness,ok)
                    if (.not. ok) return
                    if (witness <= witness_tol) then
                        keep(cut) = .false.
                        cycle
                    end if
                end if
            end if
            ! Positive excess moment can be carried by a finite upper-tail
            ! atom only if the last ordinary knot can carry positive mass.
            if (keep(n)) then
                obj = 0
                obj(nk) = 1
                call optimize(a,b,keep,feasible,obj,witness,ok)
                if (.not. ok) return
                if (witness <= witness_tol) then
                    keep(n) = .false.
                    removed = .true.
                end if
            end if
            if (.not. removed) exit
        end do
        obj = 0
        obj(:cut) = 1
        call optimize(a,b,keep,feasible,obj,hi,ok)
        if (.not. ok) return
        call optimize(a,b,keep,feasible,-obj,lo,ok)
        if (.not. ok) return
        lo = max(0._dp,min(1._dp,-lo))
        hi = max(0._dp,min(1._dp,hi))
        if (lo > hi+feas_tol) return
        out = tail_bounds_result(min(lo,hi),max(lo,hi),abs(hi-lo),qf_ok)
    end function

    pure subroutine find_feasible(a,b,keep,x,status)
        real(dp), intent(in) :: a(:,:), b(:)
        logical, intent(in) :: keep(:)
        real(dp), intent(out) :: x(:)
        integer, intent(out) :: status
        real(dp) :: phase(size(b)+1,count(keep)+1), rhs(size(b)+1), obj(count(keep)+1), z(count(keep)+1), offset
        logical :: ok
        integer :: m, n, i, j
        m = size(b)
        n = size(obj)-1
        offset = max(0._dp,-minval(b))
        phase = 0
        j = 0
        do i = 1,size(x)
            if (.not. keep(i)) cycle
            j = j+1
            phase(:m,j) = a(:,i)
        end do
        phase(:,n+1) = 1
        rhs(:m) = b+offset
        rhs(m+1) = offset
        obj = 0
        obj(n+1) = 1
        call feasible_lp_max(phase,rhs,obj,z,ok)
        status = qf_no_convergence
        if (.not. ok) return
        if (offset-z(n+1) > feas_tol) then
            status = qf_outside_bounds
            return
        end if
        x = unpack(z(:n),keep,0._dp)
        if (maxval(matmul(a,x)-b) > feas_tol) return
        status = qf_ok
    end subroutine

    pure subroutine optimize(a,b,keep,x0,objective,value,ok)
        real(dp), intent(in) :: a(:,:), b(:), x0(:), objective(:)
        logical, intent(in) :: keep(:)
        real(dp), intent(out) :: value
        logical, intent(out) :: ok
        real(dp) :: constraints(size(b)+count(x0>0),count(keep)+count(x0>0))
        real(dp) :: rhs(size(constraints,1)), obj(size(constraints,2)), z(size(obj)), x(size(x0))
        integer :: m, n, i, j, k
        m = size(b)
        n = count(keep)
        constraints = 0
        rhs(:m) = max(0._dp,b-matmul(a,x0))
        obj(:n) = pack(objective,keep)
        j = 0
        k = 0
        do i = 1,size(x0)
            if (.not. keep(i)) cycle
            j = j+1
            constraints(:m,j) = a(:,i)
            if (x0(i) <= 0) cycle
            k = k+1
            constraints(:m,n+k) = -a(:,i)
            constraints(m+k,n+k) = 1
            rhs(m+k) = x0(i)
            obj(n+k) = -objective(i)
        end do
        call feasible_lp_max(constraints,rhs,obj,z,ok)
        value = 0
        if (.not. ok) return
        x = x0+unpack(z(:n),keep,0._dp)
        k = 0
        do i = 1,size(x0)
            if (x0(i) <= 0) cycle
            k = k+1
            x(i) = x(i)-z(n+k)
        end do
        ok = minval(x) >= -feas_tol .and. maxval(matmul(a,x)-b) <= 2*feas_tol
        value = dot_product(objective,x)
    end subroutine
end module

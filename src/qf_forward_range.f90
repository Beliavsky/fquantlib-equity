! Single-expiry forward feasibility and minimum widening in discounted cash units.
module qf_forward_range
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_discount, only: curve_status_name
    use qf_parity, only: parity_pair,valid_parity_pair,parity_no_positive_forward
    use qf_feasible_lp, only: feasible_lp_max
    implicit none
    private
    integer, parameter, public :: forward_range_infeasible = 33, forward_range_limit = 34, max_forward_knots = 192
    integer, parameter, public :: forward_zero_infimum = 35
    real(dp), parameter :: feasibility_tol = 2.e-10_dp
    type, public :: forward_range_result
        real(dp) :: lower,upper
        integer :: status
        real(dp) :: minimum_widening = 0
    end type forward_range_result
    public :: fit_forward_range,fit_forward_widening,forward_range_status_name
contains
    pure function fit_forward_range(discount,pairs) result(out)
        real(dp), intent(in) :: discount
        type(parity_pair), intent(in) :: pairs(:)
        type(forward_range_result) :: out
        out = solve_forward_range(discount,pairs,.false.)
    end function fit_forward_range

    pure function fit_forward_widening(discount,pairs) result(out)
        real(dp), intent(in) :: discount
        type(parity_pair), intent(in) :: pairs(:)
        type(forward_range_result) :: out
        out = solve_forward_range(discount,pairs,.true.)
    end function fit_forward_widening

    pure function solve_forward_range(discount,pairs,allow_widening) result(out)
        real(dp), intent(in) :: discount
        type(parity_pair), intent(in) :: pairs(:)
        logical, intent(in) :: allow_widening
        type(forward_range_result) :: out
        real(dp), allocatable :: a(:,:),b(:),k(:),phase(:,:),rhs(:),objective(:),solution(:),seed(:),split(:,:)
        real(dp) :: nan,scale,rmax,lo,hi,w,needed,witness
        integer :: n,p,m,i,quotes
        logical :: ok

        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = forward_range_result(nan,nan,qf_invalid,nan)
        if (.not. ieee_is_finite(discount)) return
        if (discount < 1.e-100_dp .or. discount > 1.e100_dp) return
        n = size(pairs)
        if (n == 0) return
        if (n > max_forward_knots) then
            out%status = forward_range_limit
            return
        end if
        if (.not. all(valid_parity_pair(pairs))) return
        k = discount*pairs%strike
        scale = max(maxval(k),maxval(pairs%call_ask),maxval(pairs%put_ask))
        k = k/scale
        if (k(1) < 1.e-8_dp) return
        if (any(k(2:)-k(:n-1) < 1.e-8_dp)) return

        ! x consists of n discounted call prices and the prepaid forward P.
        ! Put prices are C-P+D*K. All monetary variables are divided by scale.
        p = n+1
        allocate(a(8*n+2,p),b(8*n+2))
        a = 0
        b = 0
        m = 0
        do i = 1,n
            m = m+1; a(m,i) = 1; a(m,p) = -1             ! C <= P
            m = m+1; a(m,i) = -1; a(m,p) = 1; b(m) = k(i) ! Put >= 0
            if (i < n) then
                m = m+1; a(m,i+1) = 1; a(m,i) = -1      ! nonincreasing
            end if
            if (i == n) cycle
            m = m+1; a(m,i) = 1                        ! convexity
            if (i == 1) then                            ! anchor C(0)=P
                w = k(i)/k(i+1)
                a(m,p) = w-1
            else
                w = (k(i)-k(i-1))/(k(i+1)-k(i-1))
                a(m,i-1) = w-1
            end if
            a(m,i+1) = -w
        end do
        ! Convexity from the origin plus the intrinsic and upper bounds
        ! imply strike slopes >= -1. Nonnegative calls are LP variables.
        quotes = m+1
        do i = 1,n
            m = m+1; a(m,i) = -1; b(m) = -pairs(i)%call_bid/scale
            m = m+1; a(m,i) =  1; b(m) =  pairs(i)%call_ask/scale
            m = m+1; a(m,i) = -1; a(m,p) =  1; b(m) = k(i)-pairs(i)%put_bid/scale
            m = m+1; a(m,i) =  1; a(m,p) = -1; b(m) = pairs(i)%put_ask/scale-k(i)
        end do

        ! Phase I: x=0 satisfies every structural row. Widen only quote
        ! rows by rmax to get a feasible start, then maximize the amount
        ! of widening we can remove. Quote prices are never returned.
        rmax = max(0._dp,-minval(b(quotes:m)))
        allocate(phase(m+1,p+1),rhs(m+1),objective(p+1),solution(p+1))
        phase = 0
        phase(:m,:p) = a(:m,:)
        phase(quotes:m+1,p+1) = 1
        rhs(:m) = b(:m)
        rhs(quotes:m) = rhs(quotes:m)+rmax
        rhs(m+1) = rmax
        objective = 0
        objective(p+1) = 1
        out%status = qf_no_convergence
        call feasible_lp_max(phase,rhs,objective,solution,ok)
        if (.not. ok) return
        needed = max(0._dp,rmax-solution(p+1))
        seed = solution(:p)
        if (allow_widening) then
            ! Keep the objective value backed by the phase-I primal witness
            ! despite roundoff in the subtraction from rmax. Never relax
            ! the structural constraints.
            if (maxval(matmul(a(:quotes-1,:),seed)-b(:quotes-1)) > feasibility_tol) return
            witness = maxval(matmul(a(quotes:m,:),seed)-b(quotes:m))
            if (max(needed,witness) <= 128*epsilon(1._dp)) then
                needed = 0
            else
                needed = max(needed,witness)
            end if
            b(quotes:m) = b(quotes:m)+needed
        else
            if (needed > feasibility_tol) then
                out%status = forward_range_infeasible
                return
            end if
            needed = 0
        end if
        if (maxval(matmul(a(:m,:),seed)-b(:m)) > feasibility_tol) return

        ! Phase II: hold widening fixed. Project the feasible set onto P.
        ! Split signed changes from the witness and enforce x >= 0.
        allocate(split(m+p,2*p))
        split = 0
        split(:m,:p) = a(:m,:)
        do i = 1,p
            split(m+i,i) = -1
        end do
        split(:,p+1:) = -split(:,:p)
        rhs = [b(:m)-matmul(a(:m,:),seed),seed]
        objective = [(0._dp,i=1,2*p)]
        solution = objective
        objective(p) = 1
        objective(2*p) = -1
        call projected_endpoint(split,rhs,objective,seed,solution,hi,ok)
        if (.not. ok) return
        if (hi <= 0._dp) then
            if (allow_widening) then
                ! At this lower bound, only F=0 is feasible; a strictly
                ! positive forward requires strictly more widening.
                out%status = forward_zero_infimum
                out%minimum_widening = needed*scale
            else
                out%status = parity_no_positive_forward
            end if
            return
        end if
        ! The LP uses the closure P>=0; tiny positive upper bounds are
        ! numerically indistinguishable from a zero-only solution.
        if (hi <= feasibility_tol) return
        call projected_endpoint(split,rhs,-objective,seed,solution,lo,ok)
        if (.not. ok) return
        if (lo-hi > feasibility_tol) return
        out%upper = hi*(scale/discount)
        out%lower = max(0._dp,min(lo,hi))*(scale/discount)
        out%minimum_widening = needed*scale
        out%status = qf_ok
    end function solve_forward_range

    pure subroutine projected_endpoint(a,b,obj,seed,delta,endpoint,ok)
        real(dp), intent(in) :: a(:,:),b(:),obj(:),seed(:)
        real(dp), intent(out) :: delta(:),endpoint
        logical, intent(out) :: ok
        integer :: p
        p = size(seed)
        endpoint = 0
        call feasible_lp_max(a,b,obj,delta,ok)
        if (.not. ok) return
        endpoint = seed(p)+delta(p)-delta(2*p)
    end subroutine projected_endpoint

    pure function forward_range_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(forward_range_infeasible)
            name = 'no_feasible_forward'
        case(forward_range_limit)
            name = 'forward_range_limit'
        case(forward_zero_infimum)
            name = 'zero_forward_infimum'
        case(parity_no_positive_forward)
            name = 'no_positive_forward'
        case default
            name = curve_status_name(status)
        end select
    end function forward_range_status_name
end module qf_forward_range

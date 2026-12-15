! Revised simplex for maximize c.x subject to A x = b, x >= 0, with A sparse by
! columns (compressed sparse column, 1-based) and few rows. The basis inverse is
! kept dense and updated by row operations, with a fresh inverse every
! refactor_every pivots. lp_start runs phase I (one artificial per row) once;
! lp_maximize then optimizes any objective from the current basis, so a
! sequence of objectives over the same constraints (Frank-Wolfe) warm-starts.
! Redundant rows are allowed: their artificials stay basic at zero and block
! any step that would move them. Pricing is Devex; the ratio test is Harris's
! two-pass test with a relative pivot tolerance; columns with only unusable
! pivots are set aside until the next pivot; Bland's rule takes over after a
! run of degenerate pivots. A reported optimum is recomputed from a fresh
! inverse and must satisfy A x = b to 1e-7 relative, else status lp_singular.
module qf_sparse_lp
    use qf_equity, only: dp
    implicit none
    private
    integer, parameter, public :: lp_optimal = 0, lp_infeasible = 1, lp_unbounded = 2, lp_iteration_limit = 3, &
        lp_bad_input = 4, lp_singular = 5
    integer, parameter :: refactor_every = 300, bland_after = 60
    real(dp), parameter :: pivot_tol = 1.0e-7_dp, feasibility_tol = 1.0e-9_dp, tiny_alpha = 1.0e-11_dp

    type, public :: sparse_lp
        integer :: m = 0, n = 0
        integer, allocatable :: colptr(:), rowind(:)
        real(dp), allocatable :: val(:), b(:), row_sign(:)
        integer, allocatable :: basis(:)      ! 1..n structural, n + r artificial of row r
        logical, allocatable :: basic(:)      ! structural columns only
        real(dp), allocatable :: binv(:,:), xb(:)
        integer :: pivots = 0                 ! all pivots so far
        integer :: status = lp_bad_input
    end type sparse_lp

    public :: lp_start, lp_maximize
contains
    ! Phase I. status lp_optimal means a feasible basis was found.
    subroutine lp_start(lp, m, colptr, rowind, val, b, max_pivots)
        type(sparse_lp), intent(out) :: lp
        integer, intent(in) :: m, colptr(:), rowind(:)
        real(dp), intent(in) :: val(:), b(:)
        integer, intent(in), optional :: max_pivots
        real(dp), allocatable :: c(:)
        integer :: n, r, j, k, limit, best
        real(dp) :: big, t

        n = size(colptr) - 1
        lp%status = lp_bad_input
        if (m < 1 .or. n < 1 .or. size(b) /= m) return
        if (colptr(1) /= 1 .or. colptr(n+1) - 1 > size(rowind) .or. size(rowind) /= size(val)) return
        if (any(colptr(2:) < colptr(:n))) return
        if (any(rowind(:colptr(n+1)-1) < 1) .or. any(rowind(:colptr(n+1)-1) > m)) return
        lp%m = m
        lp%n = n
        lp%colptr = colptr
        lp%rowind = rowind(:colptr(n+1)-1)
        lp%val = val(:colptr(n+1)-1)
        lp%b = b
        lp%row_sign = merge(-1.0_dp, 1.0_dp, b < 0)
        ! Rows with b < 0 are negated so the artificial start is feasible.
        do k = 1, size(lp%val)
            if (lp%b(lp%rowind(k)) < 0) lp%val(k) = -lp%val(k)
        end do
        lp%b = abs(lp%b)
        allocate(lp%basis(m), lp%basic(n), lp%binv(m,m), lp%xb(m))
        lp%basis = [(n + r, r = 1, m)]
        lp%basic = .false.
        lp%binv = 0
        do r = 1, m
            lp%binv(r,r) = 1
        end do
        lp%xb = lp%b
        lp%pivots = 0
        ! Crash: a column with a single positive entry in row r starts basic
        ! there instead of the artificial.
        do j = 1, n
            if (lp%colptr(j+1) - lp%colptr(j) /= 1) cycle
            k = lp%colptr(j)
            r = lp%rowind(k)
            if (lp%basis(r) <= n .or. lp%val(k) <= 0) cycle
            lp%basis(r) = j
            lp%basic(j) = .true.
            lp%binv(r,r) = 1/lp%val(k)
            lp%xb(r) = lp%b(r)/lp%val(k)
        end do
        limit = 50*(m + n)
        if (present(max_pivots)) limit = max_pivots
        allocate(c(n + m))
        c = 0
        c(n+1:) = -1
        call simplex(lp, c, .true., limit)
        if (lp%status /= lp_optimal) return
        ! A fresh inverse removes the roundoff of the updates; the infeasibility
        ! left must then be roundoff-sized relative to b.
        call refactor(lp)
        if (lp%status == lp_singular) return
        if (sum(lp%xb, mask=lp%basis > n) > 1.0e-7_dp*max(1.0_dp, maxval(lp%b))) then
            lp%status = lp_infeasible
            return
        end if
        ! Drive the remaining (zero) artificials out where a structural column
        ! can replace them; rows where none can are redundant.
        do r = 1, m
            if (lp%basis(r) <= n) cycle
            lp%xb(r) = 0
            best = 0
            big = 1.0e-7_dp
            do j = 1, n
                if (lp%basic(j)) cycle
                t = 0
                do k = lp%colptr(j), lp%colptr(j+1) - 1
                    t = t + lp%binv(r, lp%rowind(k))*lp%val(k)
                end do
                t = abs(t)
                if (t > big) then
                    big = t
                    best = j
                end if
            end do
            if (best > 0) call pivot(lp, best, r, column(lp, best))
        end do
        lp%status = lp_optimal
    end subroutine lp_start

    ! Phase II for objective c (size n) from the current basis. x is the
    ! optimal point and value c.x; y (optional) the duals of the original rows.
    subroutine lp_maximize(lp, c, x, value, status, max_pivots, y)
        type(sparse_lp), intent(inout) :: lp
        real(dp), intent(in) :: c(:)
        real(dp), intent(out) :: x(:), value
        integer, intent(out) :: status
        integer, intent(in), optional :: max_pivots
        real(dp), intent(out), optional :: y(:)
        real(dp), allocatable :: cc(:), yy(:)
        integer :: limit, r

        x = 0
        value = 0
        status = lp_bad_input
        if (lp%m < 1 .or. size(c) /= lp%n .or. size(x) /= lp%n) return
        if (lp%status /= lp_optimal .and. lp%status /= lp_iteration_limit) return
        limit = 50*(lp%m + lp%n)
        if (present(max_pivots)) limit = max_pivots
        allocate(cc(lp%n + lp%m))
        cc = 0
        cc(:lp%n) = c
        call simplex(lp, cc, .false., limit)
        status = lp%status
        if (status == lp_optimal) then
            ! Fresh inverse for the reported point, then check it.
            call refactor(lp)
            if (lp%status == lp_singular) then
                status = lp_singular
                return
            end if
            lp%status = lp_optimal
        end if
        do r = 1, lp%m
            if (lp%basis(r) <= lp%n) x(lp%basis(r)) = max(lp%xb(r), 0.0_dp)
        end do
        value = dot_product(c, x)
        block
            real(dp) :: res(lp%m)
            integer :: j, k
            res = -lp%b
            do j = 1, lp%n
                do k = lp%colptr(j), lp%colptr(j+1) - 1
                    res(lp%rowind(k)) = res(lp%rowind(k)) + lp%val(k)*x(j)
                end do
            end do
            ! The reported point must satisfy A x = b to roundoff.
            if (status == lp_optimal .and. maxval(abs(res)) > 1.0e-7_dp*max(1.0_dp, maxval(abs(lp%b)))) &
                status = lp_singular
        end block
        if (present(y)) then
            ! Undo the sign flips of rows negated in lp_start.
            yy = matmul([(cc(lp%basis(r)), r = 1, lp%m)], lp%binv)
            y = yy*lp%row_sign
        end if
        ! A later objective may continue from here.
        if (lp%status == lp_optimal .or. lp%status == lp_iteration_limit) lp%status = lp_optimal
    end subroutine lp_maximize

    subroutine column_into(lp, j, alpha)
        type(sparse_lp), intent(in) :: lp
        integer, intent(in) :: j
        real(dp), intent(out) :: alpha(:)
        integer :: k, i, r
        real(dp) :: v

        alpha = 0
        do k = lp%colptr(j), lp%colptr(j+1) - 1
            r = lp%rowind(k)
            v = lp%val(k)
            do i = 1, lp%m
                alpha(i) = alpha(i) + v*lp%binv(i, r)
            end do
        end do
    end subroutine column_into

    function column(lp, j) result(alpha)
        type(sparse_lp), intent(in) :: lp
        integer, intent(in) :: j
        real(dp) :: alpha(lp%m)

        call column_into(lp, j, alpha)
    end function column

    subroutine simplex(lp, c, phase1, limit)
        type(sparse_lp), intent(inout) :: lp
        real(dp), intent(in) :: c(:)
        logical, intent(in) :: phase1
        integer, intent(in) :: limit
        real(dp) :: y(lp%m), alpha(lp%m), d, best, tol, theta, tmin, bigpiv, cb(lp%m), rho(lp%m), arj, wq, ptol
        real(dp), allocatable :: ref(:)
        integer :: j, q, r, i, k, count, degenerate, since, nrej
        logical :: bland
        logical, allocatable :: rejected(:)

        tol = 1.0e-11_dp*max(1.0_dp, maxval(abs(c)))
        ! Devex reference weights (Forrest and Goldfarb): price by d^2 / ref.
        allocate(ref(lp%n), rejected(lp%n))
        ref = 1
        rejected = .false.
        nrej = 0
        degenerate = 0
        since = 0
        do count = 1, limit
            if (since >= refactor_every) then
                call refactor(lp)
                if (lp%status == lp_singular) return
                since = 0
            end if
            cb = c(lp%basis)
            do k = 1, lp%m
                y(k) = dot_product(cb, lp%binv(:,k))
            end do
            bland = degenerate > bland_after
            ! Pricing over structural columns; artificials never re-enter.
            q = 0
            best = 0
            do j = 1, lp%n
                if (lp%basic(j) .or. rejected(j)) cycle
                d = c(j)
                do k = lp%colptr(j), lp%colptr(j+1) - 1
                    d = d - y(lp%rowind(k))*lp%val(k)
                end do
                if (d <= tol) cycle
                if (bland) then
                    q = j
                    exit
                end if
                if (d*d/ref(j) > best) then
                    best = d*d/ref(j)
                    q = j
                end if
            end do
            if (q == 0) then
                lp%status = lp_optimal
                return
            end if
            call column_into(lp, q, alpha)
            ptol = pivot_tol*max(1.0_dp, maxval(abs(alpha)))
            ! Harris two-pass ratio test: every positive entry bounds the step
            ! (with the feasibility tolerance as slack), then the largest
            ! pivot within that bound is chosen; entries below ptol may bound
            ! the step but are pivots only when nothing else qualifies. In
            ! phase II a basic artificial (zero, redundant row) blocks at zero.
            tmin = huge(1.0_dp)
            do i = 1, lp%m
                if (.not. phase1 .and. lp%basis(i) > lp%n) then
                    if (abs(alpha(i)) > ptol) tmin = 0
                else if (alpha(i) > tiny_alpha) then
                    tmin = min(tmin, (max(lp%xb(i), 0.0_dp) + feasibility_tol)/alpha(i))
                end if
            end do
            if (tmin == huge(1.0_dp)) then
                ! Only tiny positive entries: numerically unusable column; set
                ! it aside until the next successful pivot. No positive entry
                ! at all: unbounded (impossible in phase I).
                if (phase1) then
                    rejected(q) = .true.
                    nrej = nrej + 1
                    if (nrej > 1000) then
                        lp%status = lp_singular
                        return
                    end if
                    cycle
                end if
                lp%status = lp_unbounded
                return
            end if
            r = 0
            bigpiv = 0
            do i = 1, lp%m
                if (.not. phase1 .and. lp%basis(i) > lp%n) then
                    if (abs(alpha(i)) > ptol .and. abs(alpha(i)) > bigpiv) then
                        bigpiv = abs(alpha(i))
                        r = i
                    end if
                    cycle
                end if
                if (alpha(i) <= tiny_alpha .or. tmin == 0) cycle
                if (max(lp%xb(i), 0.0_dp)/alpha(i) <= tmin) then
                    if (bland) then
                        if (r == 0) then
                            r = i
                        else if (lp%basis(i) < lp%basis(r)) then
                            r = i
                        end if
                    else if (alpha(i) > bigpiv) then
                        bigpiv = alpha(i)
                        r = i
                    end if
                end if
            end do
            if (r == 0) then
                lp%status = lp_unbounded
                return
            end if
            ! A pivot below ptol is unreliable: set the column aside if possible.
            if (abs(alpha(r)) < ptol .and. lp%basis(r) <= lp%n .and. nrej < 1000) then
                rejected(q) = .true.
                nrej = nrej + 1
                cycle
            end if
            theta = max(lp%xb(r), 0.0_dp)/alpha(r)
            if (lp%basis(r) > lp%n .and. .not. phase1) theta = 0
            if (theta <= 1.0e-14_dp) then
                degenerate = degenerate + 1
            else
                degenerate = 0
            end if
            ! Devex update from the pivot row.
            rho = lp%binv(r,:)
            wq = ref(q)
            do j = 1, lp%n
                if (lp%basic(j) .or. j == q) cycle
                arj = 0
                do k = lp%colptr(j), lp%colptr(j+1) - 1
                    arj = arj + rho(lp%rowind(k))*lp%val(k)
                end do
                if (arj /= 0) ref(j) = max(ref(j), (arj/alpha(r))**2*wq)
            end do
            if (lp%basis(r) <= lp%n) ref(lp%basis(r)) = max(wq/alpha(r)**2, 1.0_dp)
            call pivot(lp, q, r, alpha, theta)
            since = since + 1
            if (nrej > 0) then
                rejected = .false.
                nrej = 0
            end if
        end do
        lp%status = lp_iteration_limit
    end subroutine simplex

    subroutine pivot(lp, q, r, alpha, step)
        type(sparse_lp), intent(inout) :: lp
        integer, intent(in) :: q, r
        real(dp), intent(in) :: alpha(:)
        real(dp), intent(in), optional :: step
        real(dp) :: theta, prow(lp%m)
        integer :: k, i

        theta = lp%xb(r)/alpha(r)
        if (present(step)) theta = step
        lp%xb = lp%xb - theta*alpha
        lp%xb(r) = theta
        where (lp%xb < 0 .and. lp%xb > -feasibility_tol) lp%xb = 0
        prow = lp%binv(r,:)/alpha(r)
        do k = 1, lp%m
            if (prow(k) /= 0) then
                do i = 1, lp%m
                    lp%binv(i,k) = lp%binv(i,k) - alpha(i)*prow(k)
                end do
            end if
            lp%binv(r,k) = prow(k)
        end do
        if (lp%basis(r) <= lp%n) lp%basic(lp%basis(r)) = .false.
        lp%basis(r) = q
        lp%basic(q) = .true.
        lp%pivots = lp%pivots + 1
    end subroutine pivot

    ! Fresh basis inverse by Gauss-Jordan with partial pivoting, and xb = B^-1 b.
    subroutine refactor(lp)
        type(sparse_lp), intent(inout) :: lp
        real(dp), allocatable :: a(:,:), piv(:)
        real(dp) :: t, pkk, scale
        integer :: i, j, k, p, m

        m = lp%m
        allocate(a(m, 2*m), piv(m))
        a = 0
        do j = 1, m
            if (lp%basis(j) > lp%n) then
                a(lp%basis(j) - lp%n, j) = 1
            else
                do k = lp%colptr(lp%basis(j)), lp%colptr(lp%basis(j)+1) - 1
                    a(lp%rowind(k), j) = lp%val(k)
                end do
            end if
            a(j, m + j) = 1
        end do
        scale = max(1.0e-300_dp, maxval(abs(a(:, :m))))
        do k = 1, m
            p = k - 1 + maxloc(abs(a(k:, k)), 1)
            if (abs(a(p,k)) < 1.0e-14_dp*scale) then
                lp%status = lp_singular
                return
            end if
            if (p /= k) then
                do j = 1, 2*m
                    t = a(k,j)
                    a(k,j) = a(p,j)
                    a(p,j) = t
                end do
            end if
            pkk = a(k,k)
            piv = a(:,k)/pkk
            do j = 1, 2*m
                t = a(k,j)
                if (t == 0) cycle
                do i = 1, m
                    a(i,j) = a(i,j) - piv(i)*t
                end do
                a(k,j) = t/pkk
            end do
        end do
        lp%binv = a(:, m+1:)
        lp%xb = matmul(lp%binv, lp%b)
        where (lp%xb < 0 .and. lp%xb > -feasibility_tol) lp%xb = 0
    end subroutine refactor
end module qf_sparse_lp

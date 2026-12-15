! Model-free bounds on VIX futures and options from SPX smiles (Guyon, Menegaux
! and Nutz 2017; Guyon 2020), by linear programming on a grid.
!
! X1 = S_T1/F_T1 and X2 = S_T2/F_T2 (T2 = T1 + tau) are forward-normalized,
! with discrete laws mu1 and mu2 on a common grid x, read off SPX call prices
! (call_law). A model is a law of (X1, V, X2) with E[X2 | X1, V] = X1 and
! V^2 = 1e4 (2/tau) E[l(X2/X1) | X1, V], l(y) = -ln y + y - 1, where V is VIX
! at T1 in points (l replaces -ln y, the same under the martingale condition,
! and l >= 0).
!
! Futures bounds (vix_future_bounds):
!   lower: minimize E[V]. Concavity of sqrt makes it optimal for each
!     conditional law of X2 to be a two-point law with mean x1 (or a point
!     mass at x1), with V determined by it: an exact LP over such laws with
!     the two marginals as constraints.
!   upper: maximize E[V]. By Jensen V should depend on X1 only, so maximize
!     sum_i sqrt(mu1_i W_i), W_i = E[l; X1 = x_i], over martingale couplings:
!     concave, solved by Frank-Wolfe with an LP oracle. The duality gap makes
!     the reported upper bound certified (>= the exact discrete maximum).
!   classical: 100 sqrt(fv), from E[V^2], which the marginals fix.
!
! Joint check (vix_joint_adjustment): V takes values on a grid v_k. Given the
! SPX marginals, the quoted VIX future (held exactly) and VIX call prices,
! find the smallest z such that a model exists whose VIX calls differ from
! the quotes by at most z weight_m each. With weight = Black vega / F, z is
! roughly the largest implied-volatility change needed. Zero up to
! discretization means no joint SPX/VIX arbitrage.
module qf_vix_bounds
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_outside_bounds
    use qf_sparse_lp, only: sparse_lp, lp_start, lp_maximize, lp_optimal, lp_infeasible
    implicit none
    private

    type, public :: vix_future_bounds_result
        real(dp) :: lower = 0, upper = 0     ! points; upper is certified
        real(dp) :: upper_attained = 0       ! E[V] of the best model found
        real(dp) :: classical = 0            ! 100 sqrt(fv) on the grid
        integer :: iterations = 0            ! Frank-Wolfe iterations
        integer :: status = qf_invalid
    end type vix_future_bounds_result

    type, public :: vix_joint_adjustment_result
        real(dp) :: distance = 0             ! smallest max |model - quote| / weight
        real(dp) :: model_future = 0         ! the model's future, points
        real(dp), allocatable :: model_call(:)  ! the model's calls, undiscounted points
        real(dp), allocatable :: v(:), v_law(:) ! the model's VIX law on the grid
        integer :: pivots = 0
        integer :: status = qf_invalid
    end type vix_joint_adjustment_result

    public :: call_law, vix_future_bounds, vix_joint_adjustment
contains
    ! Discrete law on strikes k (increasing, normalized by the forward) whose
    ! call function interpolates c (undiscounted calls / forward) linearly
    ! inside the grid, with all mass below k(1) put at k(1) and above k(n) at
    ! k(n). The mean is then k(1) + c(1) - c(n), not 1, by the tails' share; it
    ! is restored by moving mass from the modal node to an end node, which
    ! keeps mass 1 and only widens the law.
    ! Masses below -1e-10 (nonconvex quotes) or tails too heavy to fix give
    ! status qf_invalid; smaller negative masses are clipped first.
    pure subroutine call_law(k, c, p, status)
        real(dp), intent(in) :: k(:), c(:)
        real(dp), intent(out) :: p(:)
        integer, intent(out) :: status
        real(dp) :: s(0:size(k)), eps, dm
        integer :: n, j

        n = size(k)
        p = 0
        status = qf_invalid
        if (n < 3 .or. size(c) /= n .or. size(p) /= n) return
        if (.not. (all(ieee_is_finite(k)) .and. all(ieee_is_finite(c)))) return
        if (k(1) <= 0 .or. any(k(2:) <= k(:n-1)) .or. k(1) >= 1 .or. k(n) <= 1) return
        s(0) = -1
        s(n) = 0
        do j = 1, n - 1
            s(j) = (c(j+1) - c(j))/(k(j+1) - k(j))
        end do
        p = s(1:n) - s(0:n-1)
        if (any(p < -1.0e-10_dp)) return
        p = max(p, 0.0_dp)
        p = p/sum(p)
        ! Restore the mean by moving mass to an end node (k(n) if the mean is
        ! low, k(1) if high) from the node with the most mass.
        dm = 1 - sum(p*k)
        j = maxloc(p, 1)
        if (dm > 0 .and. j < n) then
            eps = dm/(k(n) - k(j))
            if (eps > p(j)) return
            p(j) = p(j) - eps
            p(n) = p(n) + eps
        else if (dm < 0 .and. j > 1) then
            eps = -dm/(k(j) - k(1))
            if (eps > p(j)) return
            p(j) = p(j) - eps
            p(1) = p(1) + eps
        end if
        status = qf_ok
    end subroutine call_law

    pure elemental real(dp) function ell(y)
        real(dp), intent(in) :: y

        ell = -log(y) + y - 1
    end function ell

    subroutine vix_future_bounds(x, mu1, mu2, tau, res, tolerance, max_iterations)
        real(dp), intent(in) :: x(:), mu1(:), mu2(:), tau
        type(vix_future_bounds_result), intent(out) :: res
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: max_iterations
        integer, allocatable :: act(:), colptr(:), rowind(:)
        real(dp), allocatable :: val(:), b(:), cost(:), q(:), pi(:), sv(:), lij(:), grad(:), w(:), dw(:)
        type(sparse_lp) :: lp
        real(dp) :: scale, value, f, gap, best_upper, tol, el, wa, wb, gam, lo, hi, total
        integer :: n, na, a, i, j, l, nc, nz, st, it, limit, m

        n = size(x)
        if (.not. inputs_ok(x, mu1, mu2, tau)) return
        tol = 1.0e-4_dp
        if (present(tolerance)) tol = tolerance
        limit = 3000
        if (present(max_iterations)) limit = max_iterations
        scale = 100*sqrt(2/tau)
        act = pack([(i, i = 1, n)], mu1 > 0)
        na = size(act)

        ! Lower bound: columns are a stay (X2 = x_i) or a pair j < i < l.
        nc = 0
        do a = 1, na
            i = act(a)
            nc = nc + 1 + (i - 1)*(n - i)
        end do
        allocate(colptr(nc + 1), rowind(3*nc), val(3*nc), cost(nc), q(nc))
        nc = 0
        nz = 0
        colptr(1) = 1
        do a = 1, na
            i = act(a)
            call add_col(a, [na + i], [1.0_dp], 0.0_dp)
            do j = 1, i - 1
                do l = i + 1, n
                    wa = (x(l) - x(i))/(x(l) - x(j))
                    wb = 1 - wa
                    el = wa*ell(x(j)/x(i)) + wb*ell(x(l)/x(i))
                    call add_col(a, [na + j, na + l], [wa, wb], scale*sqrt(el))
                end do
            end do
        end do
        b = [mu1(act), mu2]
        call lp_start(lp, na + n, colptr, rowind(:nz), val(:nz), b)
        if (lp%status == lp_infeasible) then
            res%status = qf_outside_bounds
            return
        end if
        if (lp%status /= lp_optimal) return
        call lp_maximize(lp, -cost, q, value, st)
        if (st /= lp_optimal) return
        res%lower = -value

        ! Upper bound over couplings pi(a, j); rows: marginals, martingale and,
        ! for the first try, W_a = mu1_a E[l]. E[l] is the same for every
        ! martingale coupling, so by Cauchy-Schwarz sum sqrt(mu1_a W_a) <=
        ! sqrt(E[l]), with equality exactly when that system is feasible: then
        ! the upper bound is the classical one.
        total = sum(mu1*log(x)) - sum(mu2*log(x))
        res%classical = scale*sqrt(max(total, 0.0_dp))
        deallocate(colptr, rowind, val)
        allocate(colptr(na*n + 1), rowind(4*na*n), val(4*na*n), lij(na*n), pi(na*n), sv(na*n), grad(na*n))
        call build_upper(.true.)
        b = [mu1(act), mu2, [(0.0_dp, a = 1, na)], mu1(act)*total]
        call lp_start(lp, 3*na + n, colptr, rowind(:nz), val(:nz), b)
        if (lp%status == lp_optimal) then
            res%lower = min(res%lower, res%classical)
            res%upper = res%classical
            res%upper_attained = res%classical
            res%status = qf_ok
            return
        end if
        call build_upper(.false.)
        m = 2*na + n
        b = [mu1(act), mu2, [(0.0_dp, a = 1, na)]]
        call lp_start(lp, m, colptr, rowind(:nz), val(:nz), b)
        if (lp%status /= lp_optimal) return
        ! Start from a vertex that spreads each row (large conditional l).
        do a = 1, na
            grad((a-1)*n+1:a*n) = lij((a-1)*n+1:a*n)/mu1(act(a))
        end do
        call lp_maximize(lp, grad, pi, value, st)
        if (st /= lp_optimal) return
        allocate(w(na), dw(na))
        best_upper = huge(1.0_dp)
        do it = 1, limit
            res%iterations = it
            w = row_sums(pi*lij)
            f = scale*sum(sqrt(mu1(act)*w))
            do a = 1, na
                grad((a-1)*n+1:a*n) = scale*sqrt(mu1(act(a)))/(2*sqrt(max(w(a), 1.0e-14_dp*total))) &
                    *lij((a-1)*n+1:a*n)
            end do
            call lp_maximize(lp, grad, sv, value, st)
            if (st /= lp_optimal) return
            gap = dot_product(grad, sv - pi)
            best_upper = min(best_upper, f + max(gap, 0.0_dp))
            res%upper_attained = f
            if (best_upper - f <= tol) exit
            ! Exact line search on the concave restriction.
            dw = row_sums((sv - pi)*lij)
            if (slope(1.0_dp) >= 0) then
                gam = 1
            else
                lo = 0
                hi = 1
                do j = 1, 60
                    gam = 0.5_dp*(lo + hi)
                    if (slope(gam) > 0) then
                        lo = gam
                    else
                        hi = gam
                    end if
                end do
            end if
            pi = pi + gam*(sv - pi)
        end do
        res%upper = best_upper
        res%status = qf_ok
        if (res%iterations == limit .and. best_upper - res%upper_attained > tol) res%status = 6
    contains
        subroutine add_col(a1, rows2, vals2, c0)
            integer, intent(in) :: a1, rows2(:)
            real(dp), intent(in) :: vals2(:), c0

            nc = nc + 1
            nz = nz + 1
            rowind(nz) = a1
            val(nz) = 1
            rowind(nz+1:nz+size(rows2)) = rows2
            val(nz+1:nz+size(rows2)) = vals2
            nz = nz + size(rows2)
            colptr(nc + 1) = nz + 1
            cost(nc) = c0
        end subroutine add_col

        subroutine build_upper(level)
            logical, intent(in) :: level
            integer :: aa, ii, jj

            nz = 0
            colptr(1) = 1
            do aa = 1, na
                ii = act(aa)
                do jj = 1, n
                    lij((aa-1)*n + jj) = ell(x(jj)/x(ii))
                    nz = nz + 1
                    rowind(nz) = aa
                    val(nz) = 1
                    nz = nz + 1
                    rowind(nz) = na + jj
                    val(nz) = 1
                    if (jj /= ii) then
                        nz = nz + 1
                        rowind(nz) = na + n + aa
                        val(nz) = x(jj) - x(ii)
                        if (level) then
                            nz = nz + 1
                            rowind(nz) = 2*na + n + aa
                            val(nz) = lij((aa-1)*n + jj)
                        end if
                    end if
                    colptr((aa-1)*n + jj + 1) = nz + 1
                end do
            end do
        end subroutine build_upper

        pure function row_sums(v) result(rs)
            real(dp), intent(in) :: v(:)
            real(dp) :: rs(na)
            integer :: aa

            do aa = 1, na
                rs(aa) = sum(v((aa-1)*n+1:aa*n))
            end do
        end function row_sums

        pure real(dp) function slope(g)
            real(dp), intent(in) :: g
            real(dp) :: ww(na)

            ww = max(w + g*dw, 1.0e-300_dp)
            slope = sum(sqrt(mu1(act))*dw/(2*sqrt(ww)))
        end function slope
    end subroutine vix_future_bounds

    ! future: the quoted VIX future (points); strike, call: VIX strikes and
    ! undiscounted call prices (points); weight: per-option scale of the
    ! allowed change, relative to the future (Black vega / F gives vol units).
    ! future_weight (default 1): the future may move by z future_weight
    ! relative to itself, so with vega weights a 1% move in the future costs
    ! as much as one volatility point. Holding the future exactly would make
    ! the problem infeasible whenever the grid's bounds miss it slightly.
    ! The VIX grid holds every strike (so the model's calls can match any
    ! quotes there), 6 nodes from 0 up to the lowest strike, 4 up to
    ! max(2 future, 1.2 highest strike) and 6 geometric ones up to the largest
    ! VIX any two-point law reaches. Strikes must increase. groups: the variance condition
    ! E[l | X1, V] = V^2 is imposed on groups of X1 nodes of about equal mass,
    ! E[l | X1 in group, V] = V^2 (default 4 groups). Every model satisfies the
    ! grouped condition, so the distance is a lower bound on the exact one
    ! (groups = number of X1 nodes with mass), and a distance above the
    ! discretization floor proves a joint SPX/VIX arbitrage. status
    ! qf_outside_bounds means no model matches the future at all.
    subroutine vix_joint_adjustment(x, mu1, mu2, tau, future, strike, call, weight, res, groups, future_weight)
        real(dp), intent(in) :: x(:), mu1(:), mu2(:), tau, future, strike(:), call(:), weight(:)
        real(dp), intent(in), optional :: future_weight
        type(vix_joint_adjustment_result), intent(out) :: res
        integer, intent(in), optional :: groups
        integer, allocatable :: act(:), colptr(:), rowind(:), grp(:)
        real(dp), allocatable :: val(:), b(:), obj(:), sol(:), v(:), wk(:), lmax(:)
        type(sparse_lp) :: lp
        real(dp) :: scale, wref, wa, wb, el, vmax, vhi, value, fw
        integer :: n, na, nk, mm, a, i, j, l, k, nc, nz, ncol, m, st, nu, r_s1, r_s2, r_var, r_u, r_fut, r_call, &
            r_abs, first_u, ng

        n = size(x)
        mm = size(strike)
        if (.not. inputs_ok(x, mu1, mu2, tau)) return
        if (mm < 1 .or. size(call) /= mm .or. size(weight) /= mm) return
        if (.not. (ieee_is_finite(future) .and. future > 0)) return
        if (any(.not. ieee_is_finite(strike)) .or. any(.not. ieee_is_finite(call)) .or. any(weight <= 0)) return
        if (any(strike(2:) <= strike(:mm-1)) .or. strike(1) <= 0) return
        ng = 4
        if (present(groups)) ng = groups
        if (ng < 1) return
        fw = 1
        if (present(future_weight)) fw = future_weight
        if (.not. (fw > 0)) return
        scale = 100*sqrt(2/tau)
        act = pack([(i, i = 1, n)], mu1 > 0)
        na = size(act)
        ng = min(ng, na)
        ! Group g holds the X1 nodes whose cumulative mass midpoint lies in
        ! ((g-1)/ng, g/ng].
        allocate(grp(na))
        wa = 0
        do a = 1, na
            grp(a) = min(ng, 1 + int((wa + 0.5_dp*mu1(act(a)))*ng))
            wa = wa + mu1(act(a))
        end do
        if (ng == na) grp = [(a, a = 1, na)]

        ! VIX grid.
        allocate(lmax(na))
        do a = 1, na
            lmax(a) = max(ell(x(1)/x(act(a))), ell(x(n)/x(act(a))))
        end do
        vmax = scale*sqrt(maxval(lmax))
        vhi = max(2*future, 1.2_dp*strike(mm))
        v = [(strike(1)*(k - 1)/6.0_dp, k = 1, 6), strike, (strike(mm) + (vhi - strike(mm))*k/4.0_dp, k = 1, 4)]
        if (vmax > vhi*1.01_dp) v = [v, (vhi*(vmax/vhi)**(k/6.0_dp), k = 1, 6)]
        nk = size(v)
        wk = (v/scale)**2
        wref = max((future/scale)**2, 1.0e-12_dp)

        ! Rows.
        r_s1 = 0
        r_s2 = na
        r_var = na + n               ! + (g-1)*nk + k
        r_u = r_var + ng*nk          ! + k
        r_fut = r_u + nk + 1
        r_call = r_fut               ! + m
        r_abs = r_call + mm          ! + m; the future's at r_abs + mm + 1
        m = r_abs + mm + 1
        ! Columns: q(a, law, k), then u(k), d+(m), d-(m), slack(m), z.
        nc = 0
        do a = 1, na
            nc = nc + 1 + (act(a) - 1)*(n - act(a))
        end do
        ncol = nc*nk + nk + 3*mm + 3 + 1
        allocate(colptr(ncol + 1), rowind(5*nc*nk + nk*(2 + mm) + 8*mm + 8), val(5*nc*nk + nk*(2 + mm) + 8*mm + 8))
        colptr(1) = 1
        nc = 0
        nz = 0
        do a = 1, na
            i = act(a)
            do k = 1, nk
                call put([r_s1 + a, r_s2 + i, r_var + (grp(a)-1)*nk + k, r_u + k], &
                    [1.0_dp, 1.0_dp, -wk(k)/wref, -1.0_dp])
            end do
            do j = 1, i - 1
                do l = i + 1, n
                    wa = (x(l) - x(i))/(x(l) - x(j))
                    wb = 1 - wa
                    el = wa*ell(x(j)/x(i)) + wb*ell(x(l)/x(i))
                    do k = 1, nk
                        call put([r_s1 + a, r_s2 + j, r_s2 + l, r_var + (grp(a)-1)*nk + k, r_u + k], &
                            [1.0_dp, wa, wb, (el - wk(k))/wref, -1.0_dp])
                    end do
                end do
            end do
        end do
        first_u = nc + 1
        do k = 1, nk
            call put([r_u + k, r_fut, [(r_call + j, j = 1, mm)]], [1.0_dp, v(k)/future, &
                [(max(v(k) - strike(j), 0.0_dp)/future, j = 1, mm)]])
        end do
        do j = 1, mm
            call put([r_call + j, r_abs + j], [1.0_dp, 1.0_dp])
        end do
        do j = 1, mm
            call put([r_call + j, r_abs + j], [-1.0_dp, 1.0_dp])
        end do
        do j = 1, mm
            call put([r_abs + j], [1.0_dp])
        end do
        ! The future's deviations and slack.
        call put([r_fut, m], [1.0_dp, 1.0_dp])
        call put([r_fut, m], [-1.0_dp, 1.0_dp])
        call put([m], [1.0_dp])
        call put([[(r_abs + j, j = 1, mm)], m], [-weight, -fw])
        b = [mu1(act), mu2, [(0.0_dp, k = 1, ng*nk + nk)], 1.0_dp, call/future, [(0.0_dp, j = 1, mm + 1)]]
        call lp_start(lp, m, colptr, rowind(:nz), val(:nz), b, max_pivots=200000)
        res%pivots = lp%pivots
        if (lp%status == lp_infeasible) then
            res%status = qf_outside_bounds
            return
        end if
        if (lp%status /= lp_optimal) then
            res%status = 6
            return
        end if
        allocate(obj(nc), sol(nc))
        obj = 0
        obj(nc) = -1
        call lp_maximize(lp, obj, sol, value, st, max_pivots=200000)
        res%pivots = lp%pivots
        if (st /= lp_optimal) then
            res%status = 6
            return
        end if
        res%distance = -value
        res%v = v
        res%v_law = sol(first_u:first_u + nk - 1)
        res%model_call = [(sum(res%v_law*max(v - strike(j), 0.0_dp)), j = 1, mm)]
        res%model_future = sum(res%v_law*v)
        res%status = qf_ok
    contains
        subroutine put(rows, vals)
            integer, intent(in) :: rows(:)
            real(dp), intent(in) :: vals(:)
            integer :: t

            nc = nc + 1
            do t = 1, size(rows)
                if (vals(t) == 0) cycle
                nz = nz + 1
                rowind(nz) = rows(t)
                val(nz) = vals(t)
            end do
            colptr(nc + 1) = nz + 1
        end subroutine put
    end subroutine vix_joint_adjustment

    pure logical function inputs_ok(x, mu1, mu2, tau)
        real(dp), intent(in) :: x(:), mu1(:), mu2(:), tau
        integer :: n

        n = size(x)
        inputs_ok = .false.
        if (n < 3 .or. size(mu1) /= n .or. size(mu2) /= n) return
        if (.not. (all(ieee_is_finite(x)) .and. all(ieee_is_finite(mu1)) .and. all(ieee_is_finite(mu2)))) return
        if (.not. (ieee_is_finite(tau) .and. tau > 0)) return
        if (x(1) <= 0 .or. any(x(2:) <= x(:n-1)) .or. any(mu1 < 0) .or. any(mu2 < 0)) return
        if (abs(sum(mu1) - 1) > 1.0e-9_dp .or. abs(sum(mu2) - 1) > 1.0e-9_dp) return
        if (abs(sum(mu1*x) - sum(mu2*x)) > 1.0e-9_dp) return
        inputs_ok = .true.
    end function inputs_ok
end module qf_vix_bounds

! Joint SPX/VIX calibration by a martingale Schrodinger problem (Guyon, "The
! joint S&P 500/VIX smile calibration puzzle solved", Risk 2020; "Dispersion-
! constrained martingale Schrodinger problems", 2022).
!
! X1 = S_T1/F_T1 and X2 = S_T2/F_T2 (T2 = T1 + tau, tau = 30 days) are
! forward-normalized, and V is VIX at T1 in points. The model is the law mu of
! (X1, V, X2) on grids, closest in relative entropy to a reference law mubar,
! such that for every (X1, V) node
!   E[X2/X1 - 1 | X1, V] = 0                              (martingale)
!   E[(2/tau) l(X2/X1) | X1, V] = (V/100)^2               (VIX definition)
! with l(y) = -ln y + y - 1 (the log contract; the same as -ln y under the
! martingale condition), and that reprices the quotes: the T1 forward, SPX
! options at T1 and at T2 (undiscounted, divided by the forward, strikes K/F),
! the VIX future and VIX options at T1 (undiscounted points).
!
! Dual. With phi the quoted payoffs, theta their multipliers and (Delta,
! Gamma) the node constraints' multipliers, mu = mubar exp(theta.phi + Delta a
! + Gamma b)/Z. The node multipliers decouple: each minimizes a convex
! two-dimensional log-partition, solved by damped Newton. What remains is
!   D(theta) = theta.p - ln Z(theta) - (1/2) sum_j (s_j theta_j)^2,
! concave, maximized by Newton with the exact Hessian
!   Cov_mu(phi) - sum_n pi_n Cov_n(phi2, c) Cov_n(c)^-1 Cov_n(c, phi2) + diag(s^2)
! (the second term accounts for the node multipliers following theta). At the
! optimum each model price is quote - s_j^2 theta_j: s = 0 asks for an exact
! fit, which exists only when the quotes are jointly arbitrage-free (see
! qf_vix_bounds); s > 0 trades the entropy against squared pricing errors and
! always has a solution.
!
! Reference. ln X1 and ln V are bivariate normal with correlation rho (means
! put E[X1] = 1 and E[V] = the quoted future); given (X1, V), ln X2 is normal
! with mean ln X1 - s^2/2 and s = (V/100) sqrt(tau) (at least 1.5 steps of the
! X2 grid), so the reference already nearly satisfies both node constraints. Grids are uniform in logs; the X1
! grid is a subset of the X2 grid, so a point mass at x1 is always available.
module qf_vix_schrodinger
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_no_convergence, qf_ill_conditioned, &
        bsm_implied_vol
    use qf_vix, only: vix_term_30d
    implicit none
    private

    type, public :: schrodinger_quotes
        real(dp) :: tau = vix_term_30d
        ! SPX: sides, strikes K/F, undiscounted prices / F, tolerances (price units)
        integer, allocatable :: side1(:), side2(:)
        real(dp), allocatable :: strike1(:), price1(:), tol1(:)
        real(dp), allocatable :: strike2(:), price2(:), tol2(:)
        ! VIX: future and options in points, undiscounted
        real(dp) :: future = 0, future_tol = 0
        integer, allocatable :: side_v(:)
        real(dp), allocatable :: strike_v(:), price_v(:), tol_v(:)
    end type schrodinger_quotes

    type, public :: schrodinger_reference
        real(dp) :: rho = -0.7_dp           ! correlation of ln X1 and ln V
        real(dp) :: sd1 = 0, sdv = 0        ! sd of ln X1 and of ln V; 0: from the ATM quotes
    end type schrodinger_reference

    type, public :: schrodinger_result
        integer :: status = qf_invalid
        integer :: iterations = 0, evaluations = 0
        integer :: node_failures = 0        ! nodes whose constraints were not met
        real(dp) :: gradient = 0            ! largest scaled |dD/dtheta| at the end
        real(dp) :: dual = 0                ! D at the end
        real(dp) :: entropy = 0             ! KL(mu | mubar), computed from mu directly
        real(dp) :: node_violation = 0      ! largest mass-weighted |E[c | node]|
        real(dp), allocatable :: x1(:), v(:), x2(:)
        real(dp), allocatable :: p(:,:,:)   ! mu on (x2, x1, v)
        real(dp), allocatable :: v_law(:)   ! law of V
        real(dp) :: model_forward = 0, model_future = 0
        real(dp), allocatable :: model1(:), model2(:), model_v(:)
        real(dp), allocatable :: theta(:)   ! [forward, T1 options, future, VIX options, T2 options]
    end type schrodinger_result

    abstract interface
        pure real(dp) function joint_payoff(x1, v, x2)
            import :: dp
            real(dp), intent(in) :: x1, v, x2
        end function joint_payoff
    end interface

    type :: workspace
        integer :: n1, nv, n2, k1, kv, k2, nk
        real(dp) :: tau
        real(dp), allocatable :: x1(:), v(:), x2(:), vv(:)
        real(dp), allocatable :: lnode(:,:), lcond(:,:,:)
        real(dp), allocatable :: a(:,:), bl(:,:)
        real(dp), allocatable :: f1(:,:), fv(:,:), f2(:,:)
        real(dp), allocatable :: price(:), s2(:), unit(:)
        real(dp), allocatable :: lam(:,:,:), logz(:,:)
        integer :: failures = 0
    end type workspace

    public :: joint_payoff
    public :: schrodinger_fit, schrodinger_expectation, schrodinger_forward_call, schrodinger_vix_call, &
        schrodinger_vix_given_x1
contains
    ! Fit. n1, nv, n2 are the requested grid sizes (the X1 grid is the nearest
    ! subset of the X2 grid). tolerance is on the scaled gradient: each
    ! instrument's (model + s^2 theta - quote) divided by its price scale
    ! (forward 1, SPX sd of ln X, future F, VIX options F sd of ln V).
    subroutine schrodinger_fit(q, ref, res, n1, nv, n2, tolerance, max_iterations)
        type(schrodinger_quotes), intent(in) :: q
        type(schrodinger_reference), intent(in) :: ref
        type(schrodinger_result), intent(out) :: res
        integer, intent(in), optional :: n1, nv, n2, max_iterations
        real(dp), intent(in), optional :: tolerance
        type(workspace) :: w
        real(dp), allocatable :: theta(:), g(:), h(:,:), ex(:), d(:), tn(:), gn(:), lam0(:,:,:)
        real(dp) :: tol, dval, dnew, lnz, lnzn, slope, step, ridge
        integer :: maxit, it, ls, nn1, nnv, nn2, ok
        logical :: accepted

        nn1 = 81
        nnv = 61
        nn2 = 241
        if (present(n1)) nn1 = n1
        if (present(nv)) nnv = nv
        if (present(n2)) nn2 = n2
        tol = 1.0e-10_dp
        if (present(tolerance)) tol = tolerance
        maxit = 100
        if (present(max_iterations)) maxit = max_iterations
        if (nn1 < 5 .or. nnv < 5 .or. nn2 < 2*nn1 - 1 .or. .not. (tol > 0)) return
        if (.not. (abs(ref%rho) < 1)) return
        call setup(q, ref, nn1, nnv, nn2, w, ok)
        if (ok /= qf_ok) return

        allocate(theta(w%nk), g(w%nk), ex(w%nk), d(w%nk), h(w%nk, w%nk))
        theta = 0
        call evaluate(w, theta, dval, lnz)
        res%evaluations = 1
        res%status = qf_no_convergence
        do it = 0, maxit
            call moments(w, theta, lnz, ex, h)
            g = w%price - ex - w%s2*theta
            res%gradient = maxval(abs(g)/w%unit)
            res%iterations = it
            if (res%gradient <= tol) then
                res%status = qf_ok
                exit
            end if
            if (it == maxit) exit
            do ls = 1, w%nk
                h(ls, ls) = h(ls, ls) + w%s2(ls)
            end do
            ridge = 1.0e-13_dp*maxval([(h(ls, ls), ls = 1, w%nk)])
            call solve_spd(h, g, ridge, d, ok)
            if (ok /= qf_ok) then
                res%status = qf_ill_conditioned
                exit
            end if
            slope = dot_product(g, d)
            step = 1
            accepted = .false.
            lam0 = w%lam
            do ls = 1, 60
                tn = theta + step*d
                ! Each trial starts from the accepted point's node multipliers.
                w%lam = lam0
                call evaluate(w, tn, dnew, lnzn)
                res%evaluations = res%evaluations + 1
                if (dnew >= dval + 1.0e-4_dp*step*slope - 1.0e-14_dp*(1 + abs(dval))) then
                    accepted = .true.
                    exit
                end if
                step = step/2
            end do
            if (.not. accepted) then
                ! Back to the last point; the precision limit is reached.
                w%lam = lam0
                call evaluate(w, theta, dval, lnz)
                call moments(w, theta, lnz, ex, h)
                gn = w%price - ex - w%s2*theta
                res%gradient = maxval(abs(gn)/w%unit)
                if (res%gradient <= 100*tol) res%status = qf_ok
                exit
            end if
            theta = tn
            dval = dnew
            lnz = lnzn
        end do
        call finish(w, theta, lnz, dval, ex, res)
    end subroutine schrodinger_fit

    ! E[f(X1, V, X2)] under the fitted law.
    real(dp) function schrodinger_expectation(res, f) result(e)
        type(schrodinger_result), intent(in) :: res
        procedure(joint_payoff) :: f
        integer :: i, j, k

        e = 0
        do k = 1, size(res%v)
            do i = 1, size(res%x1)
                do j = 1, size(res%x2)
                    if (res%p(j, i, k) > 0) e = e + res%p(j, i, k)*f(res%x1(i), res%v(k), res%x2(j))
                end do
            end do
        end do
    end function schrodinger_expectation

    ! Forward-start call E[(X2/X1 - k)^+] (undiscounted, per unit of S_T1/F_T1).
    pure real(dp) function schrodinger_forward_call(res, k) result(e)
        type(schrodinger_result), intent(in) :: res
        real(dp), intent(in) :: k
        integer :: i, j, l

        e = 0
        do l = 1, size(res%v)
            do i = 1, size(res%x1)
                do j = 1, size(res%x2)
                    e = e + res%p(j, i, l)*max(res%x2(j)/res%x1(i) - k, 0.0_dp)
                end do
            end do
        end do
    end function schrodinger_forward_call

    ! VIX call E[(V - K)^+], undiscounted points.
    pure real(dp) function schrodinger_vix_call(res, strike) result(e)
        type(schrodinger_result), intent(in) :: res
        real(dp), intent(in) :: strike

        e = sum(res%v_law*max(res%v - strike, 0.0_dp))
    end function schrodinger_vix_call

    ! E[V | X1 = x1(i)] on the X1 grid (NaN where X1 has no mass).
    pure function schrodinger_vix_given_x1(res) result(ev)
        type(schrodinger_result), intent(in) :: res
        real(dp) :: ev(size(res%x1)), m
        integer :: i

        do i = 1, size(res%x1)
            m = sum(res%p(:, i, :))
            if (m > 0) then
                ev(i) = sum(sum(res%p(:, i, :), 1)*res%v)/m
            else
                ev(i) = ieee_value(0.0_dp, ieee_quiet_nan)
            end if
        end do
    end function schrodinger_vix_given_x1

    ! Grids, reference, payoffs.
    subroutine setup(q, ref, n1in, nvin, n2r, w, status)
        type(schrodinger_quotes), intent(in) :: q
        type(schrodinger_reference), intent(in) :: ref
        integer, intent(in) :: n1in, nvin, n2r
        integer :: n1r, nvr, n2
        type(workspace), intent(out) :: w
        integer, intent(out) :: status
        real(dp) :: sd1, sd2, sdv, smid, lo1, hi1, lo2, hi2, lov, hiv, hstep, s, z1, zv, r1, rv
        real(dp), allocatable :: lx2(:), tol1(:), tol2(:), tolv(:)
        integer :: j, j0, m, i, k, c

        status = qf_invalid
        if (.not. (allocated(q%strike1) .and. allocated(q%price1) .and. allocated(q%side1))) return
        if (.not. (allocated(q%strike2) .and. allocated(q%price2) .and. allocated(q%side2))) return
        if (.not. (allocated(q%strike_v) .and. allocated(q%price_v) .and. allocated(q%side_v))) return
        if (size(q%strike1) < 1 .or. size(q%strike2) < 1) return
        if (size(q%price1) /= size(q%strike1) .or. size(q%side1) /= size(q%strike1)) return
        if (size(q%price2) /= size(q%strike2) .or. size(q%side2) /= size(q%strike2)) return
        if (size(q%price_v) /= size(q%strike_v) .or. size(q%side_v) /= size(q%strike_v)) return
        if (.not. (q%tau > 0 .and. q%future > 0 .and. q%future_tol >= 0)) return
        if (any(.not. q%strike1 > 0) .or. any(.not. q%strike2 > 0) .or. any(.not. q%strike_v > 0)) return
        if (any(.not. q%price1 >= 0) .or. any(.not. q%price2 >= 0) .or. any(.not. q%price_v >= 0)) return
        if (any(abs(q%side1) /= 1) .or. any(abs(q%side2) /= 1) .or. any(abs(q%side_v) /= 1)) return
        tol1 = optional_tol(q%tol1, size(q%strike1))
        tol2 = optional_tol(q%tol2, size(q%strike2))
        tolv = optional_tol(q%tol_v, size(q%strike_v))
        if (any(.not. tol1 >= 0) .or. any(.not. tol2 >= 0) .or. any(.not. tolv >= 0)) return

        sd1 = atm_sd(q%side1, q%strike1, q%price1, 1.0_dp, 0.1_dp)
        sd2 = atm_sd(q%side2, q%strike2, q%price2, 1.0_dp, max(sd1, 0.1_dp))
        sdv = 0.5_dp
        if (size(q%strike_v) > 0) sdv = atm_sd(q%side_v, q%strike_v, q%price_v, q%future, 0.5_dp)
        r1 = sd1
        rv = sdv
        if (ref%sd1 > 0) r1 = ref%sd1
        if (ref%sdv > 0) rv = ref%sdv
        smid = q%future/100*sqrt(q%tau)

        lo1 = min(-7*sd1, log(0.95_dp*minval(q%strike1)))
        hi1 = max(6*sd1, log(1.05_dp*maxval(q%strike1)))
        lo2 = min(lo1 - 6*smid, -7*sd2, log(0.95_dp*minval(q%strike2)))
        hi2 = max(hi1 + 6*smid, 6*sd2, log(1.05_dp*maxval(q%strike2)))
        ! At least 3 grid steps per gap between neighbouring strikes (on
        ! average over the quoted range), on every grid: otherwise the grid
        ! cannot carry the quotes.
        n2 = max(n2r, ceiling((hi2 - lo2)/min(gap(q%strike2), gap(q%strike1))) + 1)
        n1r = max(n1in, ceiling((hi1 - lo1)/gap(q%strike1)) + 1)
        hstep = (hi2 - lo2)/(n2 - 1)
        lx2 = [(lo2 + (j - 1)*hstep, j = 1, n2)]
        j0 = nint(-lo2/hstep) + 1
        m = max(1, int((hi1 - lo1)/(hstep*(n1r - 1))))
        c = 0
        do j = 1, n2
            if (lx2(j) >= lo1 - 1.0e-12_dp .and. lx2(j) <= hi1 + 1.0e-12_dp .and. modulo(j - j0, m) == 0) c = c + 1
        end do
        if (c < 3) return
        w%tau = q%tau
        w%n2 = n2
        w%n1 = c
        w%x2 = exp(lx2)
        allocate(w%x1(c))
        allocate(w%a(n2, c), w%bl(n2, c))
        c = 0
        do j = 1, n2
            if (lx2(j) >= lo1 - 1.0e-12_dp .and. lx2(j) <= hi1 + 1.0e-12_dp .and. modulo(j - j0, m) == 0) then
                c = c + 1
                w%x1(c) = w%x2(j)
                do i = 1, n2
                    s = (i - j)*hstep
                    w%a(i, c) = expm1_(s)
                    w%bl(i, c) = 2/q%tau*ell_(s)
                end do
            end if
        end do

        lov = log(q%future) - 4*sdv
        hiv = log(q%future) + 4*sdv
        nvr = nvin
        if (size(q%strike_v) > 0) then
            lov = max(min(lov, log(0.8_dp*minval(q%strike_v))), log(0.5_dp*minval(q%strike_v)))
            hiv = min(max(hiv, log(1.25_dp*maxval(q%strike_v))), log(1.5_dp*maxval(q%strike_v)))
            nvr = max(nvin, ceiling((hiv - lov)/gap(q%strike_v)) + 1)
        end if
        w%nv = nvr
        w%v = [(exp(lov + (hiv - lov)*(k - 1)/real(nvr - 1, dp)), k = 1, nvr)]
        w%vv = (w%v/100)**2

        allocate(w%lnode(w%n1, nvr), w%lcond(n2, w%n1, nvr))
        do k = 1, nvr
            zv = (log(w%v(k)/q%future) + rv**2/2)/rv
            ! The conditional spread never falls below 1.5 grid steps, so the
            ! reference never collapses onto one node.
            s = max(w%v(k)/100*sqrt(q%tau), 1.5_dp*hstep)
            do i = 1, w%n1
                z1 = (log(w%x1(i)) + r1**2/2)/r1
                w%lnode(i, k) = -(z1**2 - 2*ref%rho*z1*zv + zv**2)/(2*(1 - ref%rho**2))
                w%lcond(:, i, k) = -((lx2 - log(w%x1(i)) + s**2/2)/s)**2/2
                w%lcond(:, i, k) = w%lcond(:, i, k) - lse(w%lcond(:, i, k))
            end do
        end do
        w%lnode = w%lnode - lse(reshape(w%lnode, [w%n1*nvr]))

        w%k1 = 1 + size(q%strike1)
        w%kv = 1 + size(q%strike_v)
        w%k2 = size(q%strike2)
        w%nk = w%k1 + w%kv + w%k2
        allocate(w%f1(w%n1, w%k1), w%fv(nvr, w%kv), w%f2(n2, w%k2))
        w%f1(:, 1) = w%x1
        do j = 1, size(q%strike1)
            w%f1(:, 1 + j) = max(q%side1(j)*(w%x1 - q%strike1(j)), 0.0_dp)
        end do
        w%fv(:, 1) = w%v
        do j = 1, size(q%strike_v)
            w%fv(:, 1 + j) = max(q%side_v(j)*(w%v - q%strike_v(j)), 0.0_dp)
        end do
        do j = 1, size(q%strike2)
            w%f2(:, j) = max(q%side2(j)*(w%x2 - q%strike2(j)), 0.0_dp)
        end do
        w%price = [1.0_dp, q%price1, q%future, q%price_v, q%price2]
        w%s2 = [0.0_dp, tol1, q%future_tol, tolv, tol2]**2
        w%unit = [1.0_dp, spread(sd1, 1, size(q%strike1)), q%future, spread(q%future*sdv, 1, size(q%strike_v)), &
            spread(sd2, 1, size(q%strike2))]
        allocate(w%lam(2, w%n1, nvr), w%logz(w%n1, nvr))
        w%lam = 0
        status = qf_ok
    end subroutine setup

    ! A third of the mean log gap between neighbouring strikes (huge for one
    ! strike).
    pure real(dp) function gap(k)
        real(dp), intent(in) :: k(:)

        gap = huge(1.0_dp)
        if (size(k) > 1) gap = log(maxval(k)/minval(k))/(3*(size(k) - 1))
    end function gap

    pure function optional_tol(t, n) result(r)
        real(dp), allocatable, intent(in) :: t(:)
        integer, intent(in) :: n
        real(dp) :: r(n)

        r = 0
        if (allocated(t)) then
            if (size(t) == n) then
                r = t
            else
                r = -1
            end if
        end if
    end function optional_tol

    ! Standard deviation of the log price implied by the quote nearest the
    ! money (Black with forward f), or fallback.
    function atm_sd(side, strike, price, f, fallback) result(sd)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: strike(:), price(:), f, fallback
        real(dp) :: sd
        integer :: j

        sd = fallback
        if (size(strike) == 0) return
        j = minloc(abs(log(strike/f)), 1)
        associate (iv => bsm_implied_vol(side(j), f, strike(j), 1.0_dp, 0.0_dp, 0.0_dp, price(j)))
            if (iv%status == qf_ok .and. iv%vol > 1.0e-4_dp) sd = iv%vol
        end associate
    end function atm_sd

    ! D(theta) and ln Z, re-solving every node.
    subroutine evaluate(w, theta, dval, lnz)
        type(workspace), intent(inout) :: w
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: dval, lnz
        real(dp) :: u1(w%n1), uv(w%nv), u2(w%n2), g(w%n2), b(w%n2), ell(w%n1, w%nv)
        integer :: i, k
        logical :: ok

        call potentials(w, theta, u1, uv, u2)
        w%failures = 0
        do k = 1, w%nv
            do i = 1, w%n1
                g = w%lcond(:, i, k) + u2
                b = w%bl(:, i) - w%vv(k)
                call node_solve(g, w%a(:, i), b, w%lam(:, i, k), w%logz(i, k), ok)
                if (.not. ok) w%failures = w%failures + 1
                ell(i, k) = w%lnode(i, k) + u1(i) + uv(k) + w%logz(i, k)
            end do
        end do
        lnz = lse(reshape(ell, [w%n1*w%nv]))
        dval = dot_product(theta, w%price) - lnz - sum(w%s2*theta**2)/2
    end subroutine evaluate

    subroutine potentials(w, theta, u1, uv, u2)
        type(workspace), intent(in) :: w
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: u1(:), uv(:), u2(:)

        u1 = matmul(w%f1, theta(1:w%k1))
        uv = matmul(w%fv, theta(w%k1+1:w%k1+w%kv))
        u2 = matmul(w%f2, theta(w%k1+w%kv+1:))
    end subroutine potentials

    ! Minimize ln sum exp(g + l1 a + l2 b) over (l1, l2) by damped Newton,
    ! from lam. ok is false if the gradient did not fall below tolerance.
    pure subroutine node_solve(g, a, b, lam, f, ok)
        real(dp), intent(in) :: g(:), a(:), b(:)
        real(dp), intent(inout) :: lam(2)
        real(dp), intent(out) :: f
        logical, intent(out) :: ok
        real(dp) :: t(size(g)), e(size(g)), ma, mb, caa, cab, cbb, det, d(2), fn, step, mx, dec
        real(dp) :: ln(2)
        integer :: it, ls

        ok = .false.
        t = g + lam(1)*a + lam(2)*b
        mx = maxval(t)
        e = exp(t - mx)
        f = mx + log(sum(e))
        do it = 1, 60
            e = e/sum(e)
            ma = sum(e*a)
            mb = sum(e*b)
            caa = sum(e*(a - ma)**2)
            cab = sum(e*(a - ma)*(b - mb))
            cbb = sum(e*(b - mb)**2)
            det = caa*cbb - cab**2
            if (.not. (det > 1.0e-14_dp*caa*cbb) .or. .not. (caa > 0)) return
            d(1) = -(cbb*ma - cab*mb)/det
            d(2) = -(caa*mb - cab*ma)/det
            ! Newton decrement: the constraint means in conditional standard
            ! deviations.
            dec = -(ma*d(1) + mb*d(2))
            if (dec <= 1.0e-26_dp) then
                ok = .true.
                return
            end if
            step = 1
            do ls = 1, 50
                ln = lam + step*d
                t = g + ln(1)*a + ln(2)*b
                mx = maxval(t)
                fn = mx + log(sum(exp(t - mx)))
                ! Armijo; near the solution (small decrement) the decrease can
                ! be below rounding, so a step that does not increase f beyond
                ! rounding is accepted there.
                if (fn <= f + 1.0e-4_dp*step*(ma*d(1) + mb*d(2))) exit
                if (dec < 1.0e-6_dp .and. fn <= f + 1.0e-13_dp*(1 + abs(f))) exit
                step = step/2
            end do
            if (ls > 50) then
                ok = dec <= 1.0e-20_dp
                return
            end if
            lam = ln
            f = fn
            e = exp(t - mx)
        end do
    end subroutine node_solve

    ! Model prices ex = E[phi] and the Hessian of ln Z at theta (nodes already
    ! solved by evaluate at this theta).
    subroutine moments(w, theta, lnz, ex, h)
        type(workspace), intent(in) :: w
        real(dp), intent(in) :: theta(:), lnz
        real(dp), intent(out) :: ex(:), h(:,:)
        real(dp) :: u1(w%n1), uv(w%nv), u2(w%n2), q(w%n2), b(w%n2), wa(w%n2), wb(w%n2)
        real(dp) :: ga(w%k2), gb(w%k2), r(w%k2, w%k2), pi, ma, mb, caa, cab, cbb, det
        real(dp) :: pin(w%n1, w%nv), p1(w%n1), pv(w%nv), p2(w%n2), p12(w%n2, w%n1), pv2(w%n2, w%nv)
        integer :: i, k, o1, ov, o2, l, m

        call potentials(w, theta, u1, uv, u2)
        p2 = 0
        p12 = 0
        pv2 = 0
        r = 0
        do k = 1, w%nv
            do i = 1, w%n1
                pi = exp(w%lnode(i, k) + u1(i) + uv(k) + w%logz(i, k) - lnz)
                pin(i, k) = pi
                if (pi <= 0) cycle
                b = w%bl(:, i) - w%vv(k)
                q = exp(w%lcond(:, i, k) + u2 + w%lam(1, i, k)*w%a(:, i) + w%lam(2, i, k)*b - w%logz(i, k))
                p12(:, i) = p12(:, i) + pi*q
                pv2(:, k) = pv2(:, k) + pi*q
                ma = sum(q*w%a(:, i))
                mb = sum(q*b)
                wa = q*(w%a(:, i) - ma)
                wb = q*(b - mb)
                caa = sum(wa*(w%a(:, i) - ma))
                cab = sum(wa*(b - mb))
                cbb = sum(wb*(b - mb))
                det = caa*cbb - cab**2
                if (.not. (det > 1.0e-14_dp*caa*cbb) .or. .not. (caa > 0)) cycle
                ga = matmul(wa, w%f2)
                gb = matmul(wb, w%f2)
                do m = 1, w%k2
                    do l = 1, m
                        r(l, m) = r(l, m) + pi/det*(cbb*ga(l)*ga(m) - cab*(ga(l)*gb(m) + gb(l)*ga(m)) &
                            + caa*gb(l)*gb(m))
                    end do
                end do
            end do
        end do
        p1 = sum(pin, 2)
        pv = sum(pin, 1)
        p2 = sum(p12, 2)
        o1 = 0
        ov = w%k1
        o2 = w%k1 + w%kv
        ex(o1+1:ov) = matmul(p1, w%f1)
        ex(ov+1:o2) = matmul(pv, w%fv)
        ex(o2+1:) = matmul(p2, w%f2)
        h(o1+1:ov, o1+1:ov) = matmul(transpose(w%f1), w%f1*spread(p1, 2, w%k1))
        h(ov+1:o2, ov+1:o2) = matmul(transpose(w%fv), w%fv*spread(pv, 2, w%kv))
        h(o2+1:, o2+1:) = matmul(transpose(w%f2), w%f2*spread(p2, 2, w%k2))
        h(o1+1:ov, ov+1:o2) = matmul(transpose(w%f1), matmul(pin, w%fv))
        h(o1+1:ov, o2+1:) = matmul(transpose(w%f1), matmul(transpose(p12), w%f2))
        h(ov+1:o2, o2+1:) = matmul(transpose(w%fv), matmul(transpose(pv2), w%f2))
        h(ov+1:o2, o1+1:ov) = transpose(h(o1+1:ov, ov+1:o2))
        h(o2+1:, o1+1:ov) = transpose(h(o1+1:ov, o2+1:))
        h(o2+1:, ov+1:o2) = transpose(h(ov+1:o2, o2+1:))
        do m = 1, w%nk
            h(:, m) = h(:, m) - ex*ex(m)
        end do
        do m = 1, w%k2
            do l = 1, m
                h(o2+l, o2+m) = h(o2+l, o2+m) - r(l, m)
                if (l /= m) h(o2+m, o2+l) = h(o2+m, o2+l) - r(l, m)
            end do
        end do
    end subroutine moments

    subroutine finish(w, theta, lnz, dval, ex, res)
        type(workspace), intent(in) :: w
        real(dp), intent(in) :: theta(:), lnz, dval, ex(:)
        type(schrodinger_result), intent(inout) :: res
        real(dp) :: u1(w%n1), uv(w%nv), u2(w%n2), b(w%n2), pi, ma, mb, lq(w%n2)
        integer :: i, k

        call potentials(w, theta, u1, uv, u2)
        allocate(res%p(w%n2, w%n1, w%nv))
        res%entropy = 0
        res%node_violation = 0
        do k = 1, w%nv
            do i = 1, w%n1
                pi = exp(w%lnode(i, k) + u1(i) + uv(k) + w%logz(i, k) - lnz)
                b = w%bl(:, i) - w%vv(k)
                lq = w%lcond(:, i, k) + u2 + w%lam(1, i, k)*w%a(:, i) + w%lam(2, i, k)*b - w%logz(i, k)
                res%p(:, i, k) = pi*exp(lq)
                ma = sum(exp(lq)*w%a(:, i))
                mb = sum(exp(lq)*b)
                res%node_violation = max(res%node_violation, pi*abs(ma), pi*abs(mb))
                if (pi > 0) res%entropy = res%entropy + sum(res%p(:, i, k)*(log(pi) - w%lnode(i, k) + lq &
                    - w%lcond(:, i, k)), mask=res%p(:, i, k) > 0)
            end do
        end do
        res%node_failures = w%failures
        res%dual = dval
        res%x1 = w%x1
        res%v = w%v
        res%x2 = w%x2
        res%v_law = sum(sum(res%p, 1), 1)
        res%theta = theta
        res%model_forward = ex(1)
        res%model1 = ex(2:w%k1)
        res%model_future = ex(w%k1 + 1)
        res%model_v = ex(w%k1+2:w%k1+w%kv)
        res%model2 = ex(w%k1+w%kv+1:)
    end subroutine finish

    ! Solve (h + ridge I) d = g by Cholesky, raising the ridge if needed.
    pure subroutine solve_spd(h, g, ridge0, d, status)
        real(dp), intent(in) :: h(:,:), g(:), ridge0
        real(dp), intent(out) :: d(:)
        integer, intent(out) :: status
        real(dp) :: l(size(g), size(g)), ridge, s
        integer :: n, i, j, attempt

        n = size(g)
        ridge = max(ridge0, tiny(1.0_dp))
        status = qf_ill_conditioned
        do attempt = 1, 12
            l = h
            do i = 1, n
                l(i, i) = l(i, i) + ridge
            end do
            do j = 1, n
                s = l(j, j) - sum(l(j, 1:j-1)**2)
                if (.not. (s > 0)) exit
                l(j, j) = sqrt(s)
                do i = j + 1, n
                    l(i, j) = (l(i, j) - sum(l(i, 1:j-1)*l(j, 1:j-1)))/l(j, j)
                end do
            end do
            if (j > n) then
                do i = 1, n
                    d(i) = (g(i) - sum(l(i, 1:i-1)*d(1:i-1)))/l(i, i)
                end do
                do i = n, 1, -1
                    d(i) = (d(i) - sum(l(i+1:n, i)*d(i+1:n)))/l(i, i)
                end do
                status = qf_ok
                return
            end if
            ridge = ridge*100
        end do
    end subroutine solve_spd

    pure real(dp) function lse(x)
        real(dp), intent(in) :: x(:)
        real(dp) :: mx

        mx = maxval(x)
        lse = mx + log(sum(exp(x - mx)))
    end function lse

    ! e^s - 1 and e^s - 1 - s, accurate for small s.
    pure elemental real(dp) function expm1_(s)
        real(dp), intent(in) :: s

        if (abs(s) < 0.5_dp) then
            expm1_ = 2*tanh(s/2)/(1 - tanh(s/2))
        else
            expm1_ = exp(s) - 1
        end if
    end function expm1_

    pure elemental real(dp) function ell_(s)
        real(dp), intent(in) :: s
        real(dp) :: term
        integer :: n

        if (abs(s) < 0.2_dp) then
            term = s*s/2
            ell_ = term
            do n = 3, 30
                term = term*s/n
                ell_ = ell_ + term
                if (abs(term) < 1.0e-18_dp*abs(ell_)) exit
            end do
        else
            ell_ = exp(s) - 1 - s
        end if
    end function ell_
end module qf_vix_schrodinger

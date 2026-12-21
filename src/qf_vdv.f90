! VIX-derived volatility (VDV) model of Zaugg and Grzelak, "The VIX-Derived
! Volatility Model: A VIX-first Joint SPX-VIX Framework" (arXiv 2608.01479):
!
!   dS/S = (r - q) dt + sqrt(v) dW_S,   v_t = psi_t(X_t),
!   dX   = mu(t, X) dt + sigma(t, X) dW_X,   dW_S dW_X = rho dt,
!
! with X the VIX (decimal, 0.17 for 17) and psi the coupling function that
! makes the model consistent with the VIX definition,
!   Theta X_t^2 = E[ int_t^{t+Theta} v_u du | X_t ],  Theta = 30 days.
! On the terminal interval [T_F, T_F + Theta] psi is constant in time: the
! paper's polynomial a0 + a1 x + a2 x^2 from the integrated conditional
! moments of X projected on polynomials (section 2.5), which is exact only for
! polynomial X, or by default the exact consistent curve on the grid: the
! solution of K psi = Theta x^2 with K f = int_0^Theta P_tau f dtau over the
! terminal interval. The consistency error at T_F is what propagates to
! earlier dates (the error at t is E[error(X_{T_F}) | X_t]), and for X time-
! homogeneous on the terminal interval this psi also satisfies the backward
! relation with psi_{T_F} = psi_{T_F+Theta} (condition i of definition 2.3).
! Earlier, psi
! follows the backward
! relation (2.8)
!   psi_t(x) = E[psi_{t+Theta}(X_{t+Theta}) | X_t = x] - Theta (2 x mu + sigma^2),
! one backward Kolmogorov PDE per grid date.
!
! X processes: the LV-VIX model, dX = k(theta_t - X) dt + sigma_LV(t, X) X dW,
! with theta_t piecewise constant from the VIX futures and sigma_LV piecewise
! constant in time between option expiries and piecewise linear in
! log(K/F); and, for checks, driftless GBM, Brennan-Schwartz
! dX = k(theta - X) dt + sigma X dW, and the VIX of the Heston model (section
! 2.7). sigma_LV is fitted expiry by expiry by the forward equation for
! undiscounted VIX calls,
!   c_T = 1/2 sigma_LV^2 K^2 c_KK - k(theta - K) c_K - k c,
! which is the mean-reverting Dupire relation (A.1); the paper instead applies
! (A.1) to a Drimus-Farkas interpolated price surface.
!
! SPX options are priced by Monte Carlo of X, conditional on its path: given
! A = int v dt and B = int sqrt(v) dW_X, log S_T is normal, so each path
! contributes a Black price with forward F exp(rho B - rho^2 A/2) and variance
! (1 - rho^2) A, and rho is fitted on stored (A, B).
module qf_vdv
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, black_price, bsm_implied_vol, iv_result
    use qf_mc_random, only: counter_normal
    implicit none
    private
    integer, parameter, public :: vdv_lv = 1, vdv_gbm = 2, vdv_brennan_schwartz = 3, vdv_heston = 4
    real(dp), parameter, public :: vdv_window_30d = 30.0_dp/365.0_dp
    real(dp), parameter :: pi = acos(-1.0_dp), vfloor = 1.0e-4_dp
    integer, parameter :: maxnode = 8

    ! the VIX process; LV fields are per segment (T_{i-1}, T_i], T_0 = 0
    type, public :: vdv_process
        integer :: kind = vdv_lv
        real(dp) :: x0 = 0.2_dp, window = vdv_window_30d
        real(dp) :: k = 0, theta_c = 0, sigma = 0          ! GBM, Brennan-Schwartz
        real(dp) :: kappa = 0, vbar = 0, xi = 0            ! Heston
        integer :: nseg = 0
        real(dp), allocatable :: tseg(:), theta(:), fwd(:)
        integer, allocatable :: nnode(:)
        real(dp), allocatable :: znode(:, :), lv(:, :)
    end type vdv_process

    ! the coupling function on the grid t_j = j h, j = 0..n + msub, n h = T_F,
    ! msub h = Theta, and x_i = exp(y_i)
    type, public :: vdv_model
        type(vdv_process) :: x
        ! a: the paper's terminal polynomial; terminal_error: max relative
        ! consistency error at T_F of the terminal curve used, on the fit
        ! range; iterations: 1 if the exact (grid) terminal curve was used
        real(dp) :: tf = 0, h = 0, a(0:2) = 0, bbar(0:2, 1:2) = 0, terminal_error = 0
        integer :: n = 0, msub = 0, negative = 0, iterations = 0
        real(dp), allocatable :: y(:), psi(:, :)
    end type vdv_model

    ! one VIX option expiry: maturity, rate, future and out-of-the-money quotes
    ! (decimal VIX units)
    type, public :: vdv_vix_slice
        real(dp) :: maturity = 0, rate = 0, future = 0
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)
    end type vdv_vix_slice

    type, public :: vdv_spx_slice
        real(dp) :: maturity = 0, rate = 0, div = 0
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)
    end type vdv_spx_slice

    public :: vdv_theta_from_futures, vdv_mean, vdv_drift, vdv_diffusion, vdv_local_vol
    public :: vdv_set_lv_nodes, vdv_vix_calls, vdv_calibrate_lv, vdv_quantiles
    public :: vdv_build, vdv_psi, vdv_consistency, vdv_simulate, vdv_spx_prices, vdv_fit_rho
    public :: vdv_vix_window_moment
contains
    ! ---------------------------------------------------------------- process

    ! theta per segment so that E[X_{T_i}] = futures(i): theta_i =
    ! (F_i - F_{i-1} e^{-k tau}) / (1 - e^{-k tau}), F_0 = x0 (appendix A.1)
    pure function vdv_theta_from_futures(k, x0, t, futures) result(theta)
        real(dp), intent(in) :: k, x0, t(:), futures(:)
        real(dp) :: theta(size(t)), e, fprev, tprev
        integer :: i

        fprev = x0
        tprev = 0
        do i = 1, size(t)
            e = exp(-k*(t(i) - tprev))
            theta(i) = (futures(i) - fprev*e)/(1 - e)
            fprev = futures(i)
            tprev = t(i)
        end do
    end function vdv_theta_from_futures

    pure integer function segment(p, t) result(i)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: t

        do i = 1, p%nseg
            if (t <= p%tseg(i) + 1.0e-12_dp) return
        end do
        i = p%nseg
    end function segment

    ! E[X_t]
    pure real(dp) function vdv_mean(p, t) result(m)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: t
        real(dp) :: t0, t1
        integer :: i

        select case (p%kind)
        case (vdv_lv)
            m = p%x0
            t0 = 0
            do i = 1, p%nseg
                t1 = min(t, p%tseg(i))
                if (i == p%nseg) t1 = t
                if (t1 > t0) m = p%theta(i) + (m - p%theta(i))*exp(-p%k*(t1 - t0))
                t0 = t1
                if (t <= p%tseg(i)) exit
            end do
        case (vdv_brennan_schwartz)
            m = p%theta_c + (p%x0 - p%theta_c)*exp(-p%k*t)
        case default
            m = p%x0
        end select
    end function vdv_mean

    ! sigma_LV(t, x) of the LV-VIX process: linear in z = log(x/F_i) between
    ! nodes, flat outside
    pure real(dp) function vdv_local_vol(p, t, x) result(s)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: t, x
        integer :: i, j, nn
        real(dp) :: z, w

        i = segment(p, t)
        nn = p%nnode(i)
        z = log(max(x, 1.0e-12_dp)/p%fwd(i))
        if (z <= p%znode(1, i)) then
            s = p%lv(1, i)
        else if (z >= p%znode(nn, i)) then
            s = p%lv(nn, i)
        else
            do j = 1, nn - 1
                if (z <= p%znode(j + 1, i)) exit
            end do
            w = (z - p%znode(j, i))/(p%znode(j + 1, i) - p%znode(j, i))
            s = (1 - w)*p%lv(j, i) + w*p%lv(j + 1, i)
        end if
    end function vdv_local_vol

    pure real(dp) function heston_b(p)
        type(vdv_process), intent(in) :: p
        heston_b = (1 - exp(-p%kappa*p%window))/(p%kappa*p%window)
    end function heston_b

    ! drift mu(t, x)
    pure real(dp) function vdv_drift(p, t, x) result(mu)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: t, x
        real(dp) :: b, c0

        select case (p%kind)
        case (vdv_lv); mu = p%k*(p%theta(segment(p, t)) - x)
        case (vdv_brennan_schwartz); mu = p%k*(p%theta_c - x)
        case (vdv_heston)
            ! X^2 = B v + vbar (1 - B): dX^2 = kappa (vbar - X^2) dt + xi sqrt(B (X^2 - c0)) dW
            b = heston_b(p)
            c0 = p%vbar*(1 - b)
            mu = p%kappa*(p%vbar - x*x)/(2*x) - p%xi**2*b*(x*x - c0)/(8*x**3)
        case default; mu = 0
        end select
    end function vdv_drift

    ! diffusion sigma(t, x) (absolute)
    pure real(dp) function vdv_diffusion(p, t, x) result(s)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: t, x
        real(dp) :: b

        select case (p%kind)
        case (vdv_lv); s = vdv_local_vol(p, t, x)*x
        case (vdv_heston)
            b = heston_b(p)
            s = p%xi*sqrt(max(b*(x*x - p%vbar*(1 - b)), 0.0_dp))/(2*x)
        case default; s = p%sigma*x
        end select
    end function vdv_diffusion

    ! LV-VIX process with segments at the option expiries, futures and
    ! nodes spanning each slice's strikes in log(K/F)
    pure subroutine vdv_set_lv_nodes(p, k, x0, slices, nodes)
        type(vdv_process), intent(out) :: p
        real(dp), intent(in) :: k, x0
        type(vdv_vix_slice), intent(in) :: slices(:)
        integer, intent(in) :: nodes
        integer :: i, j, nn
        real(dp) :: zlo, zhi

        p%kind = vdv_lv
        p%k = k
        p%x0 = x0
        p%nseg = size(slices)
        allocate(p%tseg(p%nseg), p%fwd(p%nseg), p%nnode(p%nseg), p%znode(maxnode, p%nseg), &
            p%lv(maxnode, p%nseg))
        p%tseg = slices%maturity
        p%fwd = slices%future
        p%theta = vdv_theta_from_futures(k, x0, p%tseg, p%fwd)
        p%znode = 0
        p%lv = 1
        do i = 1, p%nseg
            nn = max(2, min(nodes, maxnode, size(slices(i)%strike)/3))
            p%nnode(i) = nn
            zlo = log(minval(slices(i)%strike)/p%fwd(i))
            zhi = log(maxval(slices(i)%strike)/p%fwd(i))
            p%znode(1:nn, i) = [(zlo + (zhi - zlo)*(j - 1)/(nn - 1.0_dp), j = 1, nn)]
        end do
    end subroutine vdv_set_lv_nodes

    ! ---------------------------------------------------------------- finite differences

    ! the tridiagonal operator L u = a u_zz + b u_z + c u: central differences,
    ! upwind where |b| dz > 2a; end points first-order upwind toward the
    ! interior without diffusion
    pure subroutine fd_operator(dz, a, b, c, lo, di, up)
        real(dp), intent(in) :: dz, a(:), b(:), c(:)
        real(dp), intent(out) :: lo(:), di(:), up(:)
        integer :: n, i

        n = size(a)
        lo = 0
        di = c
        up = 0
        do i = 2, n - 1
            lo(i) = a(i)/dz**2
            up(i) = a(i)/dz**2
            di(i) = di(i) - 2*a(i)/dz**2
            if (abs(b(i))*dz <= 2*a(i)) then
                up(i) = up(i) + b(i)/(2*dz)
                lo(i) = lo(i) - b(i)/(2*dz)
            else if (b(i) > 0) then
                up(i) = up(i) + b(i)/dz
                di(i) = di(i) - b(i)/dz
            else
                lo(i) = lo(i) - b(i)/dz
                di(i) = di(i) + b(i)/dz
            end if
        end do
        if (b(1) > 0) then
            up(1) = b(1)/dz
            di(1) = di(1) - b(1)/dz
        end if
        if (b(n) < 0) then
            lo(n) = -b(n)/dz
            di(n) = di(n) + b(n)/dz
        end if
    end subroutine fd_operator

    ! one theta-scheme step of u_t = a u_zz + b u_z + c u + f on a uniform
    ! grid: central differences, upwind where |b| dz > 2a; end points either
    ! Dirichlet (dir) or first-order upwind toward the interior
    pure subroutine fd_step(dz, a, b, c, u, dt, th, f0, f1, dirlo, dirhi, vlo, vhi)
        real(dp), intent(in) :: dz, a(:), b(:), c(:), dt, th, f0(:), f1(:), vlo, vhi
        real(dp), intent(inout) :: u(:)
        logical, intent(in) :: dirlo, dirhi
        real(dp) :: lo(size(u)), di(size(u)), up(size(u)), r(size(u)), lu(size(u)), w, m
        integer :: n, i

        n = size(u)
        call fd_operator(dz, a, b, c, lo, di, up)
        lu = di*u
        lu(2:n) = lu(2:n) + lo(2:n)*u(1:n-1)
        lu(1:n-1) = lu(1:n-1) + up(1:n-1)*u(2:n)
        r = u + dt*((1 - th)*(lu + f0) + th*f1)
        lo = -dt*th*lo
        up = -dt*th*up
        di = 1 - dt*th*di
        if (dirlo) then
            di(1) = 1
            up(1) = 0
            r(1) = vlo
        end if
        if (dirhi) then
            di(n) = 1
            lo(n) = 0
            r(n) = vhi
        end if
        ! Thomas
        do i = 2, n
            m = lo(i)/di(i - 1)
            di(i) = di(i) - m*up(i - 1)
            r(i) = r(i) - m*r(i - 1)
        end do
        u(n) = r(n)/di(n)
        do i = n - 1, 1, -1
            w = r(i) - up(i)*u(i + 1)
            u(i) = w/di(i)
        end do
    end subroutine fd_step

    ! undiscounted VIX calls c(t, K) on the strike grid kg (kg(1) = 0),
    ! advanced from t0 to t1 (c holds c(t0, .) on entry); the first two
    ! steps are implicit when rannacher
    pure subroutine advance_calls(p, kg, c, t0, t1, rannacher)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: kg(:), t0, t1
        real(dp), intent(inout) :: c(:)
        logical, intent(in) :: rannacher
        real(dp), parameter :: dtmax = 1.0_dp/1460
        real(dp) :: a(size(kg)), b(size(kg)), cc(size(kg)), f(size(kg)), dk, dt, tm, th
        integer :: n, s, j

        if (t1 <= t0) return
        n = max(4, ceiling((t1 - t0)/dtmax))
        dt = (t1 - t0)/n
        dk = kg(2) - kg(1)
        f = 0
        do s = 1, n
            tm = t0 + (s - 0.5_dp)*dt
            do j = 1, size(kg)
                a(j) = 0.5_dp*(vdv_diffusion(p, tm, max(kg(j), 1.0e-8_dp)))**2
                if (kg(j) <= 0) a(j) = 0
                b(j) = -(vdv_drift(p, tm, max(kg(j), 1.0e-8_dp)))
            end do
            cc = -merge(p%k, 0.0_dp, p%kind == vdv_lv .or. p%kind == vdv_brennan_schwartz)
            th = 0.5_dp
            if (rannacher .and. s <= 2) th = 1
            call fd_step(dk, a, b, cc, c, dt, th, f, f, .true., .true., vdv_mean(p, t0 + s*dt), 0.0_dp)
        end do
    end subroutine advance_calls

    ! strike grid for VIX calls: 0 to kmax in steps dk
    pure function strike_grid(kmax, dk) result(kg)
        real(dp), intent(in) :: kmax, dk
        real(dp), allocatable :: kg(:)
        integer :: j

        kg = [(dk*j, j = 0, nint(kmax/dk))]
    end function strike_grid

    pure real(dp) function interp(xg, yg, x) result(v)
        real(dp), intent(in) :: xg(:), yg(:), x
        integer :: j
        real(dp) :: w

        if (x <= xg(1)) then
            v = yg(1)
        else if (x >= xg(size(xg))) then
            v = yg(size(yg))
        else
            j = min(size(xg) - 1, max(1, int((x - xg(1))/(xg(2) - xg(1))) + 1))
            w = (x - xg(j))/(xg(j + 1) - xg(j))
            v = (1 - w)*yg(j) + w*yg(j + 1)
        end if
    end function interp

    ! undiscounted calls at maturity t for the given strikes, by the forward PDE
    function vdv_vix_calls(p, t, strikes) result(c)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: t, strikes(:)
        real(dp) :: c(size(strikes))
        real(dp), allocatable :: kg(:), cg(:)
        integer :: j

        kg = strike_grid(3.0_dp, 0.0025_dp)
        cg = max(p%x0 - kg, 0.0_dp)
        call advance_calls(p, kg, cg, 0.0_dp, t, .true.)
        do j = 1, size(strikes)
            c(j) = interp(kg, cg, strikes(j))
        end do
    end function vdv_vix_calls

    ! quantiles of X_t from the call surface: P(X_t > K) = -dc/dK
    subroutine vdv_quantiles(p, t, probs, q)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: t, probs(:)
        real(dp), intent(out) :: q(size(probs))
        real(dp), allocatable :: kg(:), cg(:)
        real(dp) :: above
        integer :: j, l

        kg = strike_grid(3.0_dp, 0.0025_dp)
        cg = max(p%x0 - kg, 0.0_dp)
        call advance_calls(p, kg, cg, 0.0_dp, t, .true.)
        do l = 1, size(probs)
            q(l) = kg(size(kg))
            do j = 1, size(kg) - 1
                above = -(cg(j + 1) - cg(j))/(kg(j + 1) - kg(j))
                if (1 - above >= probs(l)) then
                    q(l) = kg(j)
                    exit
                end if
            end do
        end do
    end subroutine vdv_quantiles

    ! ---------------------------------------------------------------- LV calibration

    ! Fit sigma_LV expiry by expiry (log node values, Levenberg-Marquardt) to
    ! vega-weighted prices, with a small second-difference penalty; rmse(i) is
    ! the implied-vol RMSE of slice i (Black on the future)
    subroutine vdv_calibrate_lv(p, slices, rmse, smooth)
        type(vdv_process), intent(inout) :: p
        type(vdv_vix_slice), intent(in) :: slices(:)
        real(dp), intent(out) :: rmse(size(slices))
        real(dp), intent(in), optional :: smooth
        real(dp), allocatable :: kg(:), cprev(:), cg(:), vega(:), mvol(:), x(:), r(:), rt(:), jac(:, :)
        real(dp) :: lam, pen, f, ft, atm, d1, sd, tprev, e
        real(dp), allocatable :: g(:), hmat(:, :), dx(:), xt(:)
        integer :: i, nq, nn, it, l, j, nr, cnt
        type(iv_result) :: iv
        logical :: ok

        pen = 0.003_dp
        if (present(smooth)) pen = smooth
        kg = strike_grid(3.0_dp, 0.0025_dp)
        cprev = max(p%x0 - kg, 0.0_dp)
        tprev = 0
        do i = 1, size(slices)
            nq = size(slices(i)%strike)
            nn = p%nnode(i)
            allocate(vega(nq), mvol(nq))
            do j = 1, nq
                iv = bsm_implied_vol(slices(i)%side(j), slices(i)%future, slices(i)%strike(j), slices(i)%maturity, &
                    slices(i)%rate, slices(i)%rate, slices(i)%price(j))
                mvol(j) = iv%vol
                if (iv%status /= 0 .or. .not. ieee_is_finite(iv%vol)) mvol(j) = ieee_value(0.0_dp, ieee_quiet_nan)
            end do
            atm = sum(mvol, mask=ieee_is_finite(mvol))/max(1, count(ieee_is_finite(mvol)))
            do j = 1, nq
                sd = merge(mvol(j), atm, ieee_is_finite(mvol(j)))*sqrt(slices(i)%maturity)
                d1 = log(slices(i)%future/slices(i)%strike(j))/sd + 0.5_dp*sd
                vega(j) = exp(-slices(i)%rate*slices(i)%maturity)*slices(i)%future*exp(-0.5_dp*d1*d1)/sqrt(2*pi) &
                    *sqrt(slices(i)%maturity)
                vega(j) = max(vega(j), 1.0e-3_dp*slices(i)%future*sqrt(slices(i)%maturity))
            end do
            ! start: the ATM implied vol scaled for mean reversion over the slice
            e = 2*p%k*slices(i)%maturity
            x = [(log(atm*sqrt(max(e, 1.0e-8_dp)/max(1 - exp(-e), 1.0e-8_dp))), j = 1, nn)]
            nr = nq + max(nn - 2, 0)
            allocate(r(nr), rt(nr), jac(nr, nn), g(nn), hmat(nn, nn), dx(nn), xt(nn))
            call residuals(x, r)
            f = sum(r*r)
            lam = 1.0e-3_dp
            do it = 1, 60
                do l = 1, nn
                    xt = x
                    xt(l) = x(l) + 1.0e-5_dp
                    call residuals(xt, rt)
                    jac(:, l) = (rt - r)/1.0e-5_dp
                end do
                g = matmul(transpose(jac), r)
                hmat = matmul(transpose(jac), jac)
                do cnt = 1, 12
                    dx = -g
                    call solve_damped(hmat, lam, dx, ok)
                    xt = max(min(x + dx, log(20.0_dp)), log(0.02_dp))
                    call residuals(xt, rt)
                    ft = sum(rt*rt)
                    if (ok .and. ft < f) exit
                    lam = lam*10
                end do
                if (ft >= f) exit
                if (f - ft <= 1.0e-12_dp*f + 1.0e-16_dp .and. maxval(abs(xt - x)) < 1.0e-6_dp) then
                    x = xt
                    r = rt
                    f = ft
                    exit
                end if
                x = xt
                r = rt
                f = ft
                lam = max(lam/10, 1.0e-9_dp)
            end do
            p%lv(1:nn, i) = exp(x)
            cg = cprev
            call advance_calls(p, kg, cg, tprev, slices(i)%maturity, i == 1)
            ! implied-vol RMSE
            e = 0
            cnt = 0
            do j = 1, nq
                f = model_price(j)
                iv = bsm_implied_vol(slices(i)%side(j), slices(i)%future, slices(i)%strike(j), slices(i)%maturity, &
                    slices(i)%rate, slices(i)%rate, f)
                if (iv%status == 0 .and. ieee_is_finite(iv%vol) .and. ieee_is_finite(mvol(j))) then
                    e = e + (iv%vol - mvol(j))**2
                    cnt = cnt + 1
                end if
            end do
            rmse(i) = sqrt(e/max(cnt, 1))
            cprev = cg
            tprev = slices(i)%maturity
            deallocate(vega, mvol, r, rt, jac, g, hmat, dx, xt)
        end do
    contains
        subroutine residuals(xx, res)
            real(dp), intent(in) :: xx(:)
            real(dp), intent(out) :: res(:)
            integer :: q

            p%lv(1:nn, i) = exp(xx)
            cg = cprev
            call advance_calls(p, kg, cg, tprev, slices(i)%maturity, i == 1)
            do q = 1, nq
                res(q) = (model_price(q) - slices(i)%price(q))/vega(q)
            end do
            do q = 2, nn - 1
                res(nq + q - 1) = pen*(xx(q - 1) - 2*xx(q) + xx(q + 1))
            end do
        end subroutine residuals

        real(dp) function model_price(q) result(v)
            integer, intent(in) :: q
            real(dp) :: cu

            cu = interp(kg, cg, slices(i)%strike(q))
            if (slices(i)%side(q) == qf_put) cu = cu - (vdv_mean(p, slices(i)%maturity) - slices(i)%strike(q))
            v = exp(-slices(i)%rate*slices(i)%maturity)*max(cu, 0.0_dp)
        end function model_price
    end subroutine vdv_calibrate_lv

    ! solve (H + lam diag(H)) dx = rhs in place, Gaussian elimination
    pure subroutine solve_damped(h, lam, dx, ok)
        real(dp), intent(in) :: h(:, :), lam
        real(dp), intent(inout) :: dx(:)
        logical, intent(out) :: ok
        real(dp) :: a(size(dx), size(dx)), m
        integer :: n, i, j, piv

        n = size(dx)
        a = h
        do i = 1, n
            a(i, i) = h(i, i)*(1 + lam) + 1.0e-14_dp
        end do
        ok = .false.
        do i = 1, n
            piv = maxloc(abs(a(i:n, i)), 1) + i - 1
            if (abs(a(piv, i)) < 1.0e-300_dp) return
            if (piv /= i) then
                a([i, piv], :) = a([piv, i], :)
                dx([i, piv]) = dx([piv, i])
            end if
            do j = i + 1, n
                m = a(j, i)/a(i, i)
                a(j, i:n) = a(j, i:n) - m*a(i, i:n)
                dx(j) = dx(j) - m*dx(i)
            end do
        end do
        do i = n, 1, -1
            dx(i) = (dx(i) - sum(a(i, i+1:n)*dx(i+1:n)))/a(i, i)
        end do
        ok = all(ieee_is_finite(dx))
    end subroutine solve_damped

    ! ---------------------------------------------------------------- backward PDE in y = log x

    ! u_t + mu u_x + 1/2 sigma^2 u_xx + f = 0 backward from t_hi (u given) to
    ! t_lo; source: none (mode 0), x^power (mode 1), psi_t(x) of m (mode 2),
    ! the fixed vector fvec (mode 3)
    subroutine backward_solve(p, y, t_lo, t_hi, steps, u, mode, power, m, fvec)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: y(:), t_lo, t_hi
        integer, intent(in) :: steps, mode
        real(dp), intent(inout) :: u(:)
        integer, intent(in), optional :: power
        type(vdv_model), intent(in), optional :: m
        real(dp), intent(in), optional :: fvec(:)
        real(dp) :: a(size(y)), b(size(y)), c(size(y)), f0(size(y)), f1(size(y)), x(size(y)), dt, tm, s
        integer :: st, i

        x = exp(y)
        dt = (t_hi - t_lo)/steps
        c = 0
        f0 = source(t_hi)
        do st = 1, steps
            tm = t_hi - (st - 0.5_dp)*dt
            do i = 1, size(y)
                s = vdv_diffusion(p, tm, x(i))/x(i)
                a(i) = 0.5_dp*s*s
                b(i) = vdv_drift(p, tm, x(i))/x(i) - a(i)
            end do
            f1 = source(t_hi - st*dt)
            call fd_step(y(2) - y(1), a, b, c, u, dt, 0.5_dp, f0, f1, .false., .false., 0.0_dp, 0.0_dp)
            f0 = f1
        end do
    contains
        function source(t) result(f)
            real(dp), intent(in) :: t
            real(dp) :: f(size(y))
            integer :: q

            select case (mode)
            case (1); f = x**power
            case (2)
                do q = 1, size(y)
                    f(q) = psi_raw(m, t, q)
                end do
            case (3); f = fvec
            case default; f = 0
            end select
        end function source
    end subroutine backward_solve

    ! psi on grid node i at time t, linear in time, unfloored
    pure real(dp) function psi_raw(m, t, i) result(v)
        type(vdv_model), intent(in) :: m
        real(dp), intent(in) :: t
        integer, intent(in) :: i
        integer :: j
        real(dp) :: w

        w = t/m%h
        j = max(0, min(m%n + m%msub - 1, int(w)))
        w = min(max(w - j, 0.0_dp), 1.0_dp)
        v = (1 - w)*m%psi(i, j) + w*m%psi(i, j + 1)
    end function psi_raw

    ! v = psi_t(x), linear in t and log x, floored at 1e-4
    pure real(dp) function vdv_psi(m, t, x) result(v)
        type(vdv_model), intent(in) :: m
        real(dp), intent(in) :: t, x
        integer :: i, ny
        real(dp) :: w, yy

        ny = size(m%y)
        yy = log(max(x, 1.0e-12_dp))
        w = (yy - m%y(1))/(m%y(2) - m%y(1))
        i = max(1, min(ny - 1, int(w) + 1))
        w = min(max(w - (i - 1), 0.0_dp), 1.0_dp)
        v = (1 - w)*psi_raw(m, t, i) + w*psi_raw(m, t, i + 1)
        v = max(v, vfloor)
    end function vdv_psi

    ! int_0^window E[X_{t+tau}^power | X_t = x] dtau on the grid y
    function vdv_vix_window_moment(p, y, t, window, power, steps) result(u)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: y(:), t, window
        integer, intent(in) :: power, steps
        real(dp) :: u(size(y))

        u = 0
        call backward_solve(p, y, t, t + window, steps, u, 1, power)
    end function vdv_vix_window_moment

    ! the discrete generator (as in backward_solve) at time t applied to u
    function generator(p, y, t, u) result(lu)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: y(:), t, u(:)
        real(dp) :: lu(size(y))
        real(dp) :: a(size(y)), b(size(y)), c(size(y)), lo(size(y)), di(size(y)), up(size(y)), x, s
        integer :: i, n

        n = size(y)
        c = 0
        do i = 1, n
            x = exp(y(i))
            s = vdv_diffusion(p, t, x)/x
            a(i) = 0.5_dp*s*s
            b(i) = vdv_drift(p, t, x)/x - a(i)
        end do
        call fd_operator(y(2) - y(1), a, b, c, lo, di, up)
        lu = di*u
        lu(2:n) = lu(2:n) + lo(2:n)*u(1:n-1)
        lu(1:n-1) = lu(1:n-1) + up(1:n-1)*u(2:n)
    end function generator

    ! the matrix of K f = int_0^Theta E[f(X_{t+tau}) | X_t] dtau on the grid y:
    ! column i solves the backward PDE with source e_i
    function window_operator(p, y, t, window, steps) result(kmat)
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: y(:), t, window
        integer, intent(in) :: steps
        real(dp) :: kmat(size(y), size(y))
        real(dp) :: a(size(y)), b(size(y)), c(size(y)), x(size(y)), f(size(y)), dt, tm, s
        integer :: st, i, col

        x = exp(y)
        dt = window/steps
        c = 0
        kmat = 0
        do st = 1, steps
            tm = t + window - (st - 0.5_dp)*dt
            do i = 1, size(y)
                s = vdv_diffusion(p, tm, x(i))/x(i)
                a(i) = 0.5_dp*s*s
                b(i) = vdv_drift(p, tm, x(i))/x(i) - a(i)
            end do
            do col = 1, size(y)
                f = 0
                f(col) = 1
                call fd_step(y(2) - y(1), a, b, c, kmat(:, col), dt, 0.5_dp, f, f, .false., .false., 0.0_dp, 0.0_dp)
            end do
        end do
    end function window_operator

    ! solve a x = rhs (rhs overwritten) by Gaussian elimination with partial pivoting
    pure subroutine solve_dense(a, rhs, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(inout) :: rhs(:)
        logical, intent(out) :: ok
        real(dp) :: w(size(rhs), size(rhs)), m
        integer :: n, i, j, piv

        n = size(rhs)
        w = a
        ok = .false.
        do i = 1, n
            piv = maxloc(abs(w(i:n, i)), 1) + i - 1
            if (abs(w(piv, i)) < 1.0e-300_dp) return
            if (piv /= i) then
                w([i, piv], :) = w([piv, i], :)
                rhs([i, piv]) = rhs([piv, i])
            end if
            do j = i + 1, n
                m = w(j, i)/w(i, i)
                if (m /= 0) then
                    w(j, i:n) = w(j, i:n) - m*w(i, i:n)
                    rhs(j) = rhs(j) - m*rhs(i)
                end if
            end do
        end do
        do i = n, 1, -1
            rhs(i) = (rhs(i) - sum(w(i, i+1:n)*rhs(i+1:n)))/w(i, i)
        end do
        ok = all(ieee_is_finite(rhs))
    end subroutine solve_dense

    ! ---------------------------------------------------------------- coupling function

    ! Build psi on [0, T_F + Theta], T_F = ceiling(tf/h) h with h = Theta/msub:
    ! the terminal polynomial from the integrated first and second moments
    ! projected on P1 and P2 with weights 1/x^k over [xlo, xhi] (section 2.5,
    ! (2.18)), then the backward relation (2.8) daily. ny nodes in log x on
    ! [ylo, yhi]; steps per h of each backward solve. With polynomial, the
    ! terminal curve is the paper's polynomial; otherwise the exact grid
    ! solution of K psi = Theta x^2.
    subroutine vdv_build(m, p, tf, msub, xlo, xhi, ny, ylo, yhi, steps, polynomial)
        type(vdv_model), intent(out) :: m
        type(vdv_process), intent(in) :: p
        real(dp), intent(in) :: tf, xlo, xhi, ylo, yhi
        integer, intent(in) :: msub, ny, steps
        logical, intent(in), optional :: polynomial
        real(dp), allocatable :: x(:), m1(:), m2(:), u(:), term(:), fixed(:), kmat(:, :)
        real(dp) :: th, c1(0:1), c2(0:2), t
        integer :: j, i, l
        logical :: poly, ok
        logical, allocatable :: inr(:)

        m%x = p
        m%msub = msub
        th = p%window
        m%h = th/msub
        m%n = max(0, ceiling(tf/m%h - 1.0e-9_dp))
        m%tf = m%n*m%h
        m%y = [(ylo + (yhi - ylo)*(i - 1)/(ny - 1.0_dp), i = 1, ny)]
        allocate(m%psi(ny, 0:m%n + msub))
        x = exp(m%y)
        m1 = vdv_vix_window_moment(p, m%y, m%tf, th, 1, msub*steps)
        m2 = vdv_vix_window_moment(p, m%y, m%tf, th, 2, msub*steps)
        c1 = poly_fit(1, m1)
        c2 = poly_fit(2, m2)
        m%bbar(0:1, 1) = c1
        m%bbar(:, 2) = c2
        ! sum_k a_k bbar(l, k) = Theta if l = 2, else 0 (theorem 2.7)
        m%a(2) = th/c2(2)
        m%a(1) = -m%a(2)*c2(1)/c1(1)
        m%a(0) = -(m%a(2)*c2(0) + m%a(1)*c1(0))/th
        term = m%a(0) + m%a(1)*x + m%a(2)*x*x
        poly = .false.
        if (present(polynomial)) poly = polynomial
        inr = x >= xlo .and. x <= xhi
        ! consistency error of the polynomial
        allocate(u(ny))
        u = 0
        call backward_solve(p, m%y, m%tf, m%tf + th, msub*steps, u, 3, fvec=term)
        m%terminal_error = maxval(abs(u/(th*x*x) - 1), mask=inr)
        if (.not. poly) then
            ! exact terminal curve: K psi = Theta x^2 on the grid, with
            ! K f = int_0^Theta P_tau f dtau built column by column
            kmat = window_operator(p, m%y, m%tf, th, msub*steps)
            fixed = th*x*x
            call solve_dense(kmat, fixed, ok)
            if (ok) then
                u = matmul(kmat, fixed)
                term = fixed
                m%iterations = 1
                m%terminal_error = maxval(abs(u/(th*x*x) - 1), mask=inr)
            end if
        end if
        do j = m%n, m%n + msub
            m%psi(:, j) = term
        end do
        do j = m%n - 1, 0, -1
            t = j*m%h
            u = m%psi(:, j + msub)
            call backward_solve(p, m%y, t, t + th, msub*steps, u, 0)
            ! the discrete generator of the PDEs applied to Theta x^2, so that
            ! the recursion is consistent with K also at the grid ends
            m%psi(:, j) = u - th*generator(p, m%y, t, x*x)
        end do
        m%negative = count(m%psi(:, 0:m%n) < 0 .and. spread(inr, 2, m%n + 1))
    contains
        ! least squares of sum_l c_l x^l to v, weighted by 1/x^k, on [xlo, xhi]
        function poly_fit(k, v) result(cf)
            integer, intent(in) :: k
            real(dp), intent(in) :: v(:)
            real(dp) :: cf(0:k), h(0:k, 0:k), row(0:k)
            integer :: q, l
            logical :: ok

            h = 0
            cf = 0
            do q = 1, size(x)
                if (x(q) < xlo .or. x(q) > xhi) cycle
                row = [(x(q)**l, l = 0, k)]/x(q)**k
                do l = 0, k
                    h(l, :) = h(l, :) + row(l)*row
                end do
                cf = cf + row*v(q)/x(q)**k
            end do
            call solve_damped(h, 0.0_dp, cf, ok)
        end function poly_fit
    end subroutine vdv_build

    ! max over x in [xlo, xhi] of |E[int_t^{t+Theta} psi_u(X_u) du | X_t = x]/(Theta x^2) - 1|
    ! at grid time t (a deterministic version of the paper's procedure 1)
    function vdv_consistency(m, t, xlo, xhi, steps) result(e)
        type(vdv_model), intent(in) :: m
        real(dp), intent(in) :: t, xlo, xhi
        integer, intent(in) :: steps
        real(dp) :: e
        real(dp) :: u(size(m%y)), x(size(m%y))

        u = 0
        call backward_solve(m%x, m%y, t, t + m%x%window, m%msub*steps, u, 2, m=m)
        x = exp(m%y)
        e = maxval(abs(u/(m%x%window*x*x) - 1), mask=x >= xlo .and. x <= xhi)
    end function vdv_consistency

    ! ---------------------------------------------------------------- Monte Carlo

    ! Paths of X by log-Euler with step dt and antithetic pairs; returns, per
    ! path and SPX expiry, A = int v dt and B = int sqrt(v) dW_X, and X at the
    ! VIX expiries
    subroutine vdv_simulate(m, npath, seed, dt, tspx, avar, bmart, tvix, xvix)
        type(vdv_model), intent(in) :: m
        integer, intent(in) :: npath
        integer(int64), intent(in) :: seed
        real(dp), intent(in) :: dt, tspx(:), tvix(:)
        real(dp), intent(out) :: avar(npath, size(tspx)), bmart(npath, size(tspx)), xvix(npath, size(tvix))
        integer :: nstep, ip, s, js(size(tspx)), jv(size(tvix)), l
        real(dp) :: x, yv, a, b, v, z, t, sg, mu, sq

        nstep = nint(max(maxval(tspx), maxval(tvix))/dt)
        js = nint(tspx/dt)
        jv = nint(tvix/dt)
        sq = sqrt(dt)
        !$omp parallel do private(x, yv, a, b, v, z, t, sg, mu, s, l)
        do ip = 1, npath
            yv = log(m%x%x0)
            x = m%x%x0
            a = 0
            b = 0
            do s = 1, nstep
                t = (s - 1)*dt
                z = counter_normal(int((ip + 1)/2, int64), int(s, int64), seed)
                if (mod(ip, 2) == 0) z = -z
                v = vdv_psi(m, t, x)
                a = a + v*dt
                b = b + sqrt(v)*sq*z
                sg = vdv_diffusion(m%x, t, x)/x
                mu = vdv_drift(m%x, t, x)/x
                yv = yv + (mu - 0.5_dp*sg*sg)*dt + sg*sq*z
                x = exp(yv)
                do l = 1, size(js)
                    if (js(l) == s) then
                        avar(ip, l) = a
                        bmart(ip, l) = b
                    end if
                end do
                do l = 1, size(jv)
                    if (jv(l) == s) xvix(ip, l) = x
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine vdv_simulate

    ! SPX option prices for correlation rho from stored (A, B) of one expiry:
    ! the mean over paths of Black with forward F exp(rho B - rho^2 A/2),
    ! normalized to the sample mean, and variance (1 - rho^2) A
    pure function vdv_spx_prices(avar, bmart, rho, spot, sl) result(price)
        real(dp), intent(in) :: avar(:), bmart(:), rho, spot
        type(vdv_spx_slice), intent(in) :: sl
        real(dp) :: price(size(sl%strike))
        real(dp) :: w(size(avar)), sd(size(avar)), fwd, df
        integer :: j

        fwd = spot*exp((sl%rate - sl%div)*sl%maturity)
        df = exp(-sl%rate*sl%maturity)
        w = exp(rho*bmart - 0.5_dp*rho*rho*avar)
        w = w/(sum(w)/size(w))
        sd = sqrt((1 - rho*rho)*avar)
        do j = 1, size(sl%strike)
            price(j) = df*sum(black_price(sl%side(j), fwd*w, sl%strike(j), 1.0_dp, sd))/size(avar)
        end do
    end function vdv_spx_prices

    ! rho in [-0.999, 0.999] minimizing vega-weighted SPX price errors: a scan
    ! of 41 points, then golden section around the best
    subroutine vdv_fit_rho(avar, bmart, spot, slices, rho, vol_rmse, price_rmse)
        real(dp), intent(in) :: avar(:, :), bmart(:, :), spot
        type(vdv_spx_slice), intent(in) :: slices(:)
        real(dp), intent(out) :: rho, vol_rmse, price_rmse
        real(dp) :: lo, hi, c, d, fc, fd, best, fb, r, e, ep, mv
        real(dp), parameter :: gr = 0.6180339887498949_dp
        integer :: i, j, cnt, ntot
        type(iv_result) :: iv, ivm
        real(dp), allocatable :: pr(:)

        best = 0
        fb = huge(1.0_dp)
        do i = -20, 20
            r = 0.999_dp*i/20
            e = objective(r)
            if (e < fb) then
                fb = e
                best = r
            end if
        end do
        lo = max(-0.999_dp, best - 0.05_dp)
        hi = min(0.999_dp, best + 0.05_dp)
        c = hi - gr*(hi - lo)
        d = lo + gr*(hi - lo)
        fc = objective(c)
        fd = objective(d)
        do i = 1, 40
            if (fc < fd) then
                hi = d
                d = c
                fd = fc
                c = hi - gr*(hi - lo)
                fc = objective(c)
            else
                lo = c
                c = d
                fc = fd
                d = lo + gr*(hi - lo)
                fd = objective(d)
            end if
        end do
        rho = 0.5_dp*(lo + hi)
        if (fb < objective(rho)) rho = best
        e = 0
        ep = 0
        cnt = 0
        ntot = 0
        do i = 1, size(slices)
            pr = vdv_spx_prices(avar(:, i), bmart(:, i), rho, spot, slices(i))
            do j = 1, size(slices(i)%strike)
                ntot = ntot + 1
                ep = ep + (pr(j) - slices(i)%price(j))**2
                iv = bsm_implied_vol(slices(i)%side(j), spot, slices(i)%strike(j), slices(i)%maturity, &
                    slices(i)%rate, slices(i)%div, slices(i)%price(j))
                ivm = bsm_implied_vol(slices(i)%side(j), spot, slices(i)%strike(j), slices(i)%maturity, &
                    slices(i)%rate, slices(i)%div, pr(j))
                mv = ivm%vol
                if (iv%status == 0 .and. ivm%status == 0 .and. ieee_is_finite(mv) .and. ieee_is_finite(iv%vol)) then
                    e = e + (mv - iv%vol)**2
                    cnt = cnt + 1
                end if
            end do
        end do
        vol_rmse = sqrt(e/max(cnt, 1))
        price_rmse = sqrt(ep/max(ntot, 1))
    contains
        real(dp) function objective(rr) result(f)
            real(dp), intent(in) :: rr
            real(dp), allocatable :: q(:)
            real(dp) :: vg, sdv, d1
            integer :: a, b2

            f = 0
            do a = 1, size(slices)
                q = vdv_spx_prices(avar(:, a), bmart(:, a), rr, spot, slices(a))
                do b2 = 1, size(slices(a)%strike)
                    ! vega at a 15% vol
                    sdv = 0.15_dp*sqrt(slices(a)%maturity)
                    d1 = log(spot*exp((slices(a)%rate - slices(a)%div)*slices(a)%maturity)/slices(a)%strike(b2))/sdv &
                        + 0.5_dp*sdv
                    vg = slices(a)%strike(b2)*exp(-slices(a)%rate*slices(a)%maturity)*exp(-0.5_dp*(d1 - sdv)**2) &
                        /sqrt(2*pi)*sqrt(slices(a)%maturity)
                    f = f + ((q(b2) - slices(a)%price(b2))/max(vg, 1.0e-3_dp*spot*sqrt(slices(a)%maturity)))**2
                end do
            end do
        end function objective
    end subroutine vdv_fit_rho
end module qf_vdv

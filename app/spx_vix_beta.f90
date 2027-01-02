! spx_vix_beta: joint SPX + VIX fit of the quintic OU model with a CEV
! elasticity beta on the index. beta = 1 is the quintic OU model of Abi Jaber,
! Illand and Li (log SPX with stochastic vol); beta = 0 makes the index's
! normal (absolute) vol, not its log vol, the stochastic factor.
!
!   spx_vix_beta FIXTURE [--paths N] [--fit-paths N] [--steps N] [--tol-spx v] [--tol-fut f]
!                [--tol-vix v] [--check] [--max-iter N] [--beta-lo -4] [--beta-hi 2] [--start 10 values]
!
! beta is bounded to [-4, 2] by default. beta < 0 makes the index's normal
! vol fall as the index rises (the daily leverage slope of VIX on SPX
! returns, -4.3, would imply beta near -3.3 if it were the only spot-vol
! link). --beta-lo 0 leaves the leverage effect to rho alone.
!
! FIXTURE is a vix_joint_fit input (spx, vix_futures and vix_options blocks;
! any start/lower/upper/weights lines are ignored).
!
! Model, with Y_t = S_t/F(0,t) the index over its forward:
!   dY/Y = sigma_t dB,  sigma_t = g0(t) p(X_t) Y_t^(beta-1),  B = rho W + sqrt(1-rho^2) W',
!   p(x) = a0 + x + a3 x^3 + a5 x^5,  dX = -kappa X dt + eta dW, X_0 = 0,
!   kappa = (1/2 - H)/eps, eta = eps^(H-1/2),  g0(t)^2 = xi0(t)/E[p(X_t)^2],
!   xi0(t) = xi_inf + (xi0 - xi_inf) exp(-k_xi t).
! With beta = 1, xi0(t) is the forward variance curve. Y^(beta-1) is evaluated
! with Y clamped to [0.25, 4].
!
! SPX options: Monte Carlo on (X, ln Y) with fixed counter-based normals and
! antithetic pairs. X moves by its exact Gaussian transition; the W part of
! int sigma dB uses Ito on P(x) = int_0^x p (p dW = (dP + (kappa X p -
! eta^2 p'/2) dt)/eta), with Y^(beta-1) at the start of the step; variances
! are trapezoidal. Y is a control variate for each strike (E Y_T = 1).
!
! VIX: VIX_T^2 = 1e4/tau int_T^{T+tau} E_T[sigma_u^2] du. With beta = 1 this is
! the quintic closed form, a polynomial in X_T. Otherwise it depends on
! (X_T, ln Y_T) and comes from the backward PDE for the expected integrated
! variance over [T, T + tau] on an (x, ln y) grid (vix_pde: Douglas ADI),
! interpolated bilinearly at each path's state. --check compares it with
! nested Monte Carlo at 15 states, and the beta = 1 prices with
! qf_quintic_ou. Two cheaper routes failed the nested check: a first-order
! expansion in ln Y (explodes on paths with large X when the vol-of-vol is
! high) and regressing each path's realized variance over the next 30 days
! on the state (too noisy at the fitted vol-of-vol).
!
! Fit: Levenberg-Marquardt on residuals scaled by tolerances: SPX price errors
! over vega in units of --tol-spx vol points (default 0.2), VIX futures in
! units of --tol-fut (0.05), VIX option price errors over the market Black-76
! vega in units of --tol-vix vol points (1.5). Fits: beta = 1, beta = 0 and
! beta free from two starts (PDE VIX throughout, so the objective is smooth
! in beta).
!
! --model heston replaces the quintic OU volatility by a Heston variance:
!   dY/Y = sqrt(v) Y^(beta-1) dB,  dv = kappa (theta - v) dt + sigma_v sqrt(v) dW,
! parameters (rho, v0, kappa, theta, sigma_v, -, -, -, -, beta); v by
! Andersen's QE scheme, VIX exact for beta = 1 and from the same PDE with
! x = v otherwise; --check compares beta = 1 SPX prices with qf_heston and
! the PDE VIX with nested QE Monte Carlo.
program spx_vix_beta
    use qf_equity, only: dp
    use qf_mc_random, only: counter_normal
    use qf_quintic_ou, only: quintic_parameters, quintic_vix_future, quintic_vix_result, quintic_price_strip, &
        quintic_result
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use, intrinsic :: iso_fortran_env, only: output_unit, int64
    implicit none

    integer, parameter :: np = 10, mvix = 20, deg = 10
    real(dp), parameter :: tau = 30.0_dp/365, pi = acos(-1.0_dp)
    character(len=8) :: pname(np) = [character(len=8) :: 'rho', 'H', 'eps', 'a0', 'a3', 'a5', &
        'xi0', 'xi_inf', 'k_xi', 'beta']
    integer :: model_id = 1          ! 1 quintic OU, 2 Heston
    real(dp), allocatable :: bx_p(:), dd_p(:), volx_p(:)
    real(dp) :: lo(np) = [-0.99_dp, -0.45_dp, 0.002_dp, -2.0_dp, 0.0_dp, 0.0_dp, 0.001_dp, 0.001_dp, &
        0.01_dp, -4.0_dp]
    real(dp) :: hi(np) = [0.5_dp, 0.45_dp, 1.0_dp, 2.0_dp, 5.0_dp, 5.0_dp, 1.0_dp, 1.0_dp, 50.0_dp, 2.0_dp]
    real(dp) :: fb3, check_beta = huge(1.0_dp)

    ! data
    integer :: nsl, nopt, nfut, nvs, nvo
    real(dp), allocatable :: sspot(:), st(:), sr(:), sq(:), sf(:), sd(:)
    integer, allocatable :: osl(:), oside(:), vsl(:), vside(:), vfi(:)
    real(dp), allocatable :: ok(:), op(:), oiv(:), ovega(:)
    real(dp), allocatable :: tf(:), pf(:), vt(:), vr(:), vf(:), vk(:), vp(:), viv(:), vvega(:)
    ! grid and normals
    integer :: ns, npair, npair_fit, npair_final, sps, max_iter
    real(dp), allocatable :: tg(:), z1(:,:), z2(:,:)
    integer, allocatable :: sl_step(:), fut_step(:)
    integer :: pde_nx = 81, pde_nl = 121, pde_nt = 60
    ! state shared by vix_pde and its helpers
    integer :: nx, nl
    real(dp) :: dx, dl, kap_p, eta_p, rho_p
    real(dp), allocatable :: xg_p(:), sg(:,:)
    real(dp) :: tol_spx, tol_fut, tol_vix
    logical :: check
    ! model outputs
    real(dp), allocatable :: mspx(:), mfut(:), mvo(:)

    real(dp) :: th1(np), thf(np), th0(np), th(np), thb(np), thc0(np), fa, fb, fb2, fc
    logical :: force_pde = .false., have_start_c = .false.
    logical :: freem(np)
    character(len=512) :: fixture, arg
    integer :: i, nargs, k
    logical :: have_start

    npair_fit = 8192
    npair_final = 32768
    sps = 365
    tol_spx = 0.2_dp
    tol_fut = 0.05_dp
    tol_vix = 1.5_dp
    check = .false.
    max_iter = 40
    have_start = .false.
    th0 = [-0.65_dp, -0.1_dp, 0.0192_dp, 0.01_dp, 0.214_dp, 0.227_dp, 0.03_dp, 0.045_dp, 1.5_dp, 1.0_dp]
    nargs = command_argument_count()
    if (nargs < 1) then
        write(output_unit, '(a)') 'usage: spx_vix_beta FIXTURE [--paths N] [--fit-paths N] [--steps N] [--check]'
        stop
    end if
    call get_command_argument(1, fixture)
    i = 2
    do while (i <= nargs)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--model')
            call get_command_argument(i + 1, arg)
            i = i + 1
            if (trim(arg) == 'heston') model_id = 2
        case ('--check-beta')
            i = i + 1
            check_beta = real_arg(i)
        case ('--check')
            check = .true.
        case ('--paths')
            i = i + 1
            npair_final = int_arg(i)/2
        case ('--fit-paths')
            i = i + 1
            npair_fit = int_arg(i)/2
        case ('--steps')
            i = i + 1
            sps = int_arg(i)
        case ('--max-iter')
            i = i + 1
            max_iter = int_arg(i)
        case ('--start')
            do k = 1, np
                th0(k) = real_arg(i + k)
            end do
            i = i + np
            have_start = .true.
        case ('--start-c')
            do k = 1, np
                thc0(k) = real_arg(i + k)
            end do
            i = i + np
            have_start_c = .true.
        case ('--pde')
            pde_nx = int_arg(i + 1)
            pde_nl = int_arg(i + 2)
            pde_nt = int_arg(i + 3)
            i = i + 3
        case ('--beta-lo')
            i = i + 1
            lo(10) = real_arg(i)
        case ('--beta-hi')
            i = i + 1
            hi(10) = real_arg(i)
        case ('--tol-spx')
            i = i + 1
            tol_spx = real_arg(i)
        case ('--tol-fut')
            i = i + 1
            tol_fut = real_arg(i)
        case ('--tol-vix')
            i = i + 1
            tol_vix = real_arg(i)
        end select
        i = i + 1
    end do

    if (model_id == 2) then
        pname = [character(len=8) :: 'rho', 'v0', 'kappa', 'theta', 'sigma_v', '-', '-', '-', '-', 'beta']
        lo(1:9) = [-0.99_dp, 0.001_dp, 0.05_dp, 0.005_dp, 0.05_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
        hi(1:9) = [0.5_dp, 0.5_dp, 30.0_dp, 0.5_dp, 5.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp]
        if (.not. have_start) th0 = [-0.7_dp, 0.03_dp, 3.0_dp, 0.05_dp, 1.0_dp, 0.5_dp, 0.5_dp, 0.5_dp, 0.5_dp, 1.0_dp]
    end if
    call read_fixture(trim(fixture))
    call build_grid()
    write(output_unit, '(a,a,a)') 'spx_vix_beta: ', trim(fixture), merge(', Heston variance', &
        ', quintic OU     ', model_id == 2)
    write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a)') '   ', nopt, ' SPX options on ', nsl, ' expiries, ', nfut, &
        ' VIX futures, ', nvo, ' VIX options'
    write(output_unit, '(a,i0,a,i0,a,i0,a,f5.2,a,f5.2,a,f5.2)') '   steps ', ns, ' (', sps, ' a year); fit paths ', &
        2*npair_fit, '; tolerances: SPX ', tol_spx, ' vol pts, futures ', tol_fut, ', VIX options ', tol_vix

    call set_paths(npair_fit)
    ! A. beta = 1 (closed-form VIX)
    freem = .true.
    if (model_id == 2) freem(6:9) = .false.
    freem(10) = .false.
    th1 = th0
    th1(10) = 1
    call fit(th1, freem, 'A. beta = 1 (log SPX)', fa)
    ! C. beta = 0
    th = th1
    if (have_start_c) th = thc0
    th(10) = 0
    call fit(th, freem, 'C. beta = 0 (normal-vol index)', fc)
    ! B. beta free in [lo, hi], PDE VIX throughout (also at beta = 1, so the
    ! objective is smooth in beta), from C with beta = 0.25, from A with
    ! beta = 0.75 and, if the lower bound allows, from C with beta = -2; the
    ! best fit is kept
    force_pde = .true.
    freem(10) = .true.
    thf = th
    thf(10) = max(0.25_dp, lo(10) + 0.05_dp)
    call fit(thf, freem, 'B1. beta free (started from C, beta 0.25)', fb)
    thb = th1
    thb(10) = 0.75_dp
    call fit(thb, freem, 'B2. beta free (started from A, beta 0.75)', fb2)
    if (fb2 < fb) then
        thf = thb
        fb = fb2
    end if
    if (lo(10) < -0.5_dp) then
        thb = th
        thb(10) = max(-2.0_dp, lo(10) + 0.05_dp)
        call fit(thb, freem, 'B3. beta free (started from C, beta -2)', fb3)
        if (fb3 < fb) thf = thb
    end if
    force_pde = .false.

    ! final evaluation with more paths
    call set_paths(npair_final)
    write(output_unit, '(/a,i0,a)') 'Re-evaluated with ', 2*npair_final, ' paths'
    call report('A. beta = 1', th1, .true.)
    force_pde = .true.
    call report('B. beta free', thf, .true.)
    force_pde = .false.
    call report('C. beta = 0', th, .true.)
    call option_table(th1, thf, th)

    if (check .and. model_id == 1) call run_checks(th1, thf, th)
    if (check .and. model_id == 2) call heston_checks(th1, thf)

contains

    integer function int_arg(k)
        integer, intent(in) :: k
        character(len=64) :: a
        call get_command_argument(k, a)
        read(a, *) int_arg
    end function int_arg

    real(dp) function real_arg(k)
        integer, intent(in) :: k
        character(len=64) :: a
        call get_command_argument(k, a)
        read(a, *) real_arg
    end function real_arg

    ! ---------------------------------------------------------------- data
    subroutine read_fixture(file)
        character(len=*), intent(in) :: file
        integer :: u, ios, j, l, m, nn, cnt
        character(len=64) :: key
        real(dp) :: a, b, c, d
        integer :: sgn
        real(dp) :: kk, pp
        allocate(sspot(0), st(0), sr(0), sq(0), osl(0), oside(0), ok(0), op(0), tf(0), pf(0))
        allocate(vt(0), vr(0), vf(0), vsl(0), vside(0), vk(0), vp(0))
        open(newunit=u, file=file, status='old', action='read')
        nsl = 0
        nvs = 0
        do
            read(u, *, iostat=ios) key
            if (ios /= 0) exit
            select case (trim(key))
            case ('spx')
                backspace(u)
                read(u, *) key, m
                do j = 1, m
                    read(u, *) a, b, c, d, nn
                    nsl = nsl + 1
                    sspot = [sspot, a]
                    st = [st, b]
                    sr = [sr, c]
                    sq = [sq, d]
                    do l = 1, nn
                        read(u, *) sgn, kk, pp
                        osl = [osl, nsl]
                        oside = [oside, sgn]
                        ok = [ok, kk]
                        op = [op, pp]
                    end do
                end do
            case ('vix_futures')
                backspace(u)
                read(u, *) key, m
                do j = 1, m
                    read(u, *) a, b
                    tf = [tf, a]
                    pf = [pf, b]
                end do
            case ('vix_options')
                backspace(u)
                read(u, *) key, m
                do j = 1, m
                    read(u, *) a, b, c, nn
                    nvs = nvs + 1
                    vt = [vt, a]
                    vr = [vr, b]
                    vf = [vf, c]
                    do l = 1, nn
                        read(u, *) sgn, kk, pp
                        vsl = [vsl, nvs]
                        vside = [vside, sgn]
                        vk = [vk, kk]
                        vp = [vp, pp]
                    end do
                end do
            case default
                cycle
            end select
        end do
        close(u)
        nopt = size(ok)
        nfut = size(tf)
        nvo = size(vk)
        sf = sspot*exp((sr - sq)*st)
        sd = exp(-sr*st)
        allocate(oiv(nopt), ovega(nopt), viv(nvo), vvega(nvo), vfi(nvs))
        do j = 1, nopt
            l = osl(j)
            oiv(j) = black_iv(oside(j), sf(l), ok(j), st(l), sd(l), op(j))
            ovega(j) = black_vega(sf(l), ok(j), st(l), sd(l), oiv(j))
        end do
        do j = 1, nvs
            vfi(j) = minloc(abs(tf - vt(j)), 1)
        end do
        do j = 1, nvo
            l = vsl(j)
            viv(j) = black_iv(vside(j), vf(l), vk(j), vt(l), exp(-vr(l)*vt(l)), vp(j))
            vvega(j) = black_vega(vf(l), vk(j), vt(l), exp(-vr(l)*vt(l)), viv(j))
        end do
        cnt = count(oiv /= oiv) + count(viv /= viv)
        if (cnt > 0) write(output_unit, '(a,i0,a)') 'warning: ', cnt, ' quotes without an implied vol'
    end subroutine read_fixture

    subroutine build_grid()
        real(dp), allocatable :: ev(:), tmp(:)
        real(dp) :: t0, dtm
        integer :: j, m, l
        ev = [st, tf]
        ! unique sorted
        call sort(ev)
        tmp = [ev(1)]
        do j = 2, size(ev)
            if (ev(j) - tmp(size(tmp)) > 1.0e-9_dp) tmp = [tmp, ev(j)]
        end do
        ev = tmp
        ! geometric steps from 1e-7 near t = 0, where E[p(X_t)^2] rises from a0^2
        tg = [0.0_dp]
        t0 = 1.0e-7_dp
        do while (t0 < 1.0_dp/sps .and. t0 < ev(1))
            tg = [tg, t0]
            t0 = t0*1.3_dp
        end do
        t0 = tg(size(tg))
        do j = 1, size(ev)
            m = max(1, ceiling((ev(j) - t0)*sps - 1.0e-9_dp))
            dtm = (ev(j) - t0)/m
            do l = 1, m
                tg = [tg, t0 + l*dtm]
            end do
            tg(size(tg)) = ev(j)
            t0 = ev(j)
        end do
        ns = size(tg) - 1
        tmp = tg
        deallocate(tg)
        allocate(tg(0:ns))
        tg(0:ns) = tmp
        allocate(sl_step(nsl), fut_step(nfut))
        do j = 1, nsl
            sl_step(j) = minloc(abs(tg - st(j)), 1) - 1
        end do
        do j = 1, nfut
            fut_step(j) = minloc(abs(tg - tf(j)), 1) - 1
        end do
    end subroutine build_grid

    subroutine set_paths(npr)
        integer, intent(in) :: npr
        integer :: j, k
        integer(int64) :: idx
        npair = npr
        if (allocated(z1)) deallocate(z1, z2)
        allocate(z1(npair, ns), z2(npair, ns))
        do k = 1, ns
            do j = 1, npair
                idx = int(j - 1, int64)*ns + k
                z1(j, k) = counter_normal(idx, 1_int64, 20261218_int64)
                z2(j, k) = counter_normal(idx, 2_int64, 20261218_int64)
            end do
        end do
    end subroutine set_paths

    subroutine sort(a)
        real(dp), intent(inout) :: a(:)
        integer :: j, l
        real(dp) :: t
        do j = 2, size(a)
            t = a(j)
            l = j - 1
            do while (l >= 1)
                if (a(l) <= t) exit
                a(l+1) = a(l)
                l = l - 1
            end do
            a(l+1) = t
        end do
    end subroutine sort

    ! ---------------------------------------------------------------- Black
    pure real(dp) function black(side, f, k, t, d, v)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, t, d, v
        real(dp) :: s, d1, d2
        s = v*sqrt(t)
        if (s <= 0) then
            black = d*max(side*(f - k), 0.0_dp)
            return
        end if
        d1 = (log(f/k) + s*s/2)/s
        d2 = d1 - s
        black = d*side*(f*ncdf(side*d1) - k*ncdf(side*d2))
    end function black

    pure real(dp) function ncdf(x)
        real(dp), intent(in) :: x
        ncdf = 0.5_dp*erfc(-x/sqrt(2.0_dp))
    end function ncdf

    pure real(dp) function black_vega(f, k, t, d, v)
        real(dp), intent(in) :: f, k, t, d, v
        real(dp) :: s, d1
        s = v*sqrt(t)
        d1 = (log(f/k) + s*s/2)/s
        black_vega = d*f*exp(-d1*d1/2)/sqrt(2*pi)*sqrt(t)
    end function black_vega

    real(dp) function black_iv(side, f, k, t, d, p)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, t, d, p
        real(dp) :: a, b, m
        integer :: it
        a = 1.0e-4_dp
        b = 5.0_dp
        if (p <= black(side, f, k, t, d, a) .or. p >= black(side, f, k, t, d, b)) then
            black_iv = 0
            black_iv = black_iv/black_iv
            return
        end if
        do it = 1, 100
            m = (a + b)/2
            if (black(side, f, k, t, d, m) > p) then
                b = m
            else
                a = m
            end if
        end do
        black_iv = (a + b)/2
    end function black_iv

    ! ---------------------------------------------------------------- model
    pure real(dp) function xi_curve(t_, t)
        real(dp), intent(in) :: t_(np), t
        xi_curve = t_(8) + (t_(7) - t_(8))*exp(-t_(9)*t)
    end function xi_curve

    ! coefficients of p(x)^2
    pure function p2coef(t_) result(d)
        real(dp), intent(in) :: t_(np)
        real(dp) :: d(0:deg), a(0:5)
        integer :: j, l
        a = [t_(4), 1.0_dp, 0.0_dp, t_(5), 0.0_dp, t_(6)]
        d = 0
        do j = 0, 5
            do l = 0, 5
                d(j + l) = d(j + l) + a(j)*a(l)
            end do
        end do
    end function p2coef

    ! E[p(m + s Z)^2] = sum_i c(i) m^i
    pure function cond_coef(d, s2) result(c)
        real(dp), intent(in) :: d(0:deg), s2
        real(dp) :: c(0:deg), mu(0:deg)
        integer :: k, i, j
        mu = 0
        mu(0) = 1
        do j = 2, deg, 2
            mu(j) = mu(j - 2)*(j - 1)*s2
        end do
        c = 0
        do k = 0, deg
            do i = 0, k
                j = k - i
                if (mod(j, 2) == 1) cycle
                c(i) = c(i) + d(k)*binom(k, j)*mu(j)
            end do
        end do
    end function cond_coef

    pure real(dp) function binom(n, k)
        integer, intent(in) :: n, k
        integer :: j
        binom = 1
        do j = 1, k
            binom = binom*(n - k + j)/j
        end do
    end function binom

    pure real(dp) function horner(c, x)
        real(dp), intent(in) :: c(0:deg), x
        integer :: j
        horner = c(deg)
        do j = deg - 1, 0, -1
            horner = horner*x + c(j)
        end do
    end function horner

    ! simulate; fill mspx, mfut, mvo
    subroutine evaluate(t_)
        real(dp), intent(in) :: t_(np)
        real(dp) :: rho, hh, eps, a0, a3, a5, beta, kap, eta, gam, rr
        real(dp), allocatable :: g0(:), ex(:), sdx(:), ysl(:,:), vix(:,:)
        real(dp) :: d(0:deg), cc(0:deg, 0:mvix), e_i(0:mvix), g2(0:mvix, nfut), c0(0:deg)
        real(dp) :: x, xn, ly, y, fy, dt, sl, sr_, pl, pn, iw, vv, ql, qn, hv
        real(dp) :: w, cv, sb, sb_prev, sb2, sb2_prev, val, tot, m0, emk
        integer :: j, k, l, a, isl, ifu, ip
        real(dp) :: sgn_
        real(dp), allocatable :: xst(:,:), lst(:,:), xg(:), lg(:), ug(:,:)
        rho = t_(1)
        hh = t_(2)
        eps = t_(3)
        a0 = t_(4)
        a3 = t_(5)
        a5 = t_(6)
        beta = t_(10)
        kap = (0.5_dp - hh)/eps
        eta = eps**(hh - 0.5_dp)
        gam = 2*beta - 2
        rr = sqrt(max(1 - rho*rho, 0.0_dp))
        d = p2coef(t_)
        allocate(g0(0:ns), ex(ns), sdx(ns))
        do k = 0, ns
            c0 = cond_coef(d, eta**2*(1 - exp(-2*kap*tg(k)))/(2*kap))
            g0(k) = sqrt(xi_curve(t_, tg(k))/c0(0))
        end do
        do k = 1, ns
            dt = tg(k) - tg(k-1)
            ex(k) = exp(-kap*dt)
            sdx(k) = eta*sqrt((1 - exp(-2*kap*dt))/(2*kap))
        end do
        ! VIX quadrature nodes
        hv = tau/mvix
        do l = 0, mvix
            e_i(l) = exp(-kap*l*hv)
            cc(:, l) = cond_coef(d, eta**2*(1 - exp(-2*kap*l*hv))/(2*kap))
            do ifu = 1, nfut
                c0 = cond_coef(d, eta**2*(1 - exp(-2*kap*(tf(ifu) + l*hv)))/(2*kap))
                g2(l, ifu) = xi_curve(t_, tf(ifu) + l*hv)/c0(0)
            end do
        end do
        emk = exp(-kap*hv)
        allocate(ysl(2*npair, nsl), vix(2*npair, nfut), xst(2*npair, nfut), lst(2*npair, nfut))
        if (model_id == 2) then
            call heston_paths(t_, ysl, vix, xst, lst)
        else
        do ip = 1, 2*npair
            j = (ip + 1)/2
            sgn_ = merge(1.0_dp, -1.0_dp, mod(ip, 2) == 1)
            x = 0
            ly = 0
            isl = 1
            do k = 1, ns
                dt = tg(k) - tg(k-1)
                xn = ex(k)*x + sdx(k)*sgn_*z1(j, k)
                y = min(max(exp(ly), 0.25_dp), 4.0_dp)
                fy = y**(beta - 1)
                pl = pfun(x, a0, a3, a5)
                pn = pfun(xn, a0, a3, a5)
                sl = g0(k-1)*pl*fy
                sr_ = g0(k)*pn*fy
                ql = kap*x*pl - 0.5_dp*eta**2*dp_fun(x, a3, a5)
                qn = kap*xn*pn - 0.5_dp*eta**2*dp_fun(xn, a3, a5)
                iw = 0.5_dp*(g0(k-1) + g0(k))*fy*(bigp(xn, a0, a3, a5) - bigp(x, a0, a3, a5) + 0.5_dp*(ql + qn)*dt)/eta
                vv = 0.5_dp*(sl*sl + sr_*sr_)*dt
                ly = ly + rho*iw + rr*sqrt(vv)*sgn_*z2(j, k) - 0.5_dp*vv
                x = xn
                do while (isl <= nsl)
                    if (sl_step(isl) /= k) exit
                    ysl(ip, isl) = exp(ly)
                    isl = isl + 1
                end do
                do ifu = 1, nfut
                    if (fut_step(ifu) /= k) cycle
                    xst(ip, ifu) = x
                    lst(ip, ifu) = ly
                    ! VIX at this state
                    y = min(max(exp(ly), 0.25_dp), 4.0_dp)
                    fy = y**gam
                    tot = 0
                    do l = 0, mvix
                        val = g2(l, ifu)*horner(cc(:, l), e_i(l)*x)
                        a = merge(1, merge(4, 2, mod(l, 2) == 1), l == 0 .or. l == mvix)
                        tot = tot + a*val
                    end do
                    if (gam /= 0) tot = tot*fy
                    tot = tot*hv/3
                    vix(ip, ifu) = tot/tau
                end do
            end do
        end do
        end if
        ! VIX: exact for beta = 1; otherwise from the backward PDE on (X, ln Y)
        do ifu = 1, nfut
            if (gam /= 0 .or. force_pde) then
                call vix_pde(t_, tf(ifu), xg, lg, ug)
                do ip = 1, 2*npair
                    vix(ip, ifu) = interp2(xg, lg, ug, xst(ip, ifu), lst(ip, ifu))
                end do
            end if
            vix(:, ifu) = 100*sqrt(max(vix(:, ifu), 1.0e-8_dp))
        end do
        ! SPX prices with Y as control
        if (.not. allocated(mspx)) allocate(mspx(nopt), mfut(nfut), mvo(nvo))
        do j = 1, nopt
            l = osl(j)
            mspx(j) = sd(l)*sf(l)*cv_price(ysl(:, l), ok(j)/sf(l), oside(j))
        end do
        do j = 1, nfut
            mfut(j) = sum(vix(:, j))/size(vix, 1)
        end do
        do j = 1, nvo
            l = vsl(j)
            k = vfi(l)
            mvo(j) = exp(-vr(l)*vt(l))*sum(max(vside(j)*(vix(:, k) - vk(j)), 0.0_dp))/size(vix, 1)
        end do
    end subroutine evaluate

    ! VIX_T^2(x, l) = E[int_T^{T+tau} sigma_u^2 du | X_T = x, ln Y_T = l]/tau from
    ! the backward equation
    !   u_s - kappa x u_x + eta^2/2 u_xx + sigma^2/2 (u_ll - u_l) + rho eta sigma u_xl + sigma^2 = 0,
    ! u(T + tau) = 0, sigma = g0(s) p(x) exp((beta - 1) l) with l clamped to
    ! [ln 0.25, ln 4]. Douglas ADI (theta = 1/2 + sqrt(3)/6), the mixed term
    ! explicit; central differences, upwind one-sided drift at the x edges,
    ! no l-diffusion at the l edges. x spans 6 stationary sd, l [-1.8, 0.7].
    subroutine vix_pde(t_, tt, xg, lg, vg)
        real(dp), intent(in) :: t_(np), tt
        real(dp), allocatable, intent(out) :: xg(:), lg(:), vg(:,:)
        real(dp), parameter :: th = 0.5_dp + sqrt(3.0_dp)/6
        real(dp) :: kap, eta, rho, beta, d(0:deg), c0(0:deg), xmax, ds, s_new, s_mid, g_new, g_mid
        real(dp), allocatable :: u(:,:), y0(:,:), y1(:,:), au(:,:), px(:), fl(:), sm(:,:)
        real(dp), allocatable :: a(:), b(:), c(:), r(:)
        integer :: i, j, n
        nx = pde_nx
        nl = pde_nl
        rho = t_(1)
        beta = t_(10)
        rho_p = rho
        if (allocated(sg)) deallocate(sg)
        allocate(xg(nx), lg(nl), u(nx, nl), y0(nx, nl), y1(nx, nl), au(nx, nl), px(nx), fl(nl), sg(nx, nl), &
            sm(nx, nl), a(max(nx, nl)), b(max(nx, nl)), c(max(nx, nl)), r(max(nx, nl)))
        allocate(bx_p(nx), dd_p(nx), volx_p(nx))
        if (model_id == 2) then
            ! x = v in [0, vmax]: drift kappa (theta - v), diffusion sigma_v^2 v
            xmax = max(4*max(t_(2), t_(4)), t_(4) + 8*t_(5)*sqrt(t_(4)/(2*t_(3))))
            dx = xmax/(nx - 1)
            do i = 1, nx
                xg(i) = (i - 1)*dx
                px(i) = sqrt(xg(i))
                bx_p(i) = t_(3)*(t_(4) - xg(i))
                dd_p(i) = 0.5_dp*t_(5)**2*xg(i)
                volx_p(i) = t_(5)*sqrt(xg(i))
            end do
        else
            kap = (0.5_dp - t_(2))/t_(3)
            eta = t_(3)**(t_(2) - 0.5_dp)
            d = p2coef(t_)
            xmax = 6*eta/sqrt(2*kap)
            dx = 2*xmax/(nx - 1)
            do i = 1, nx
                xg(i) = -xmax + (i - 1)*dx
                px(i) = pfun(xg(i), t_(4), t_(5), t_(6))
                bx_p(i) = -kap*xg(i)
                dd_p(i) = 0.5_dp*eta**2
                volx_p(i) = eta
            end do
        end if
        dl = 2.5_dp/(nl - 1)
        do j = 1, nl
            lg(j) = -1.8_dp + (j - 1)*dl
            fl(j) = exp((beta - 1)*min(max(lg(j), log(0.25_dp)), log(4.0_dp)))
        end do
        ds = tau/pde_nt
        u = 0
        xg_p = xg
        do n = 1, pde_nt
            s_new = tt + tau - n*ds
            s_mid = s_new + ds/2
            if (model_id == 2) then
                g_new = 1
                g_mid = 1
            else
                c0 = cond_coef(d, eta**2*(1 - exp(-2*kap*s_new))/(2*kap))
                g_new = sqrt(xi_curve(t_, s_new)/c0(0))
                c0 = cond_coef(d, eta**2*(1 - exp(-2*kap*s_mid))/(2*kap))
                g_mid = sqrt(xi_curve(t_, s_mid)/c0(0))
            end if
            do j = 1, nl
                sg(:, j) = g_new*px*fl(j)
                sm(:, j) = g_mid*px*fl(j)
            end do
            ! explicit: y0 = u + ds (A u + f)
            call apply_all(u, au)
            y0 = u + ds*(au + sm**2)
            ! x sweeps: (I - th ds A1) y1 = y0 - th ds A1 u
            do j = 1, nl
                call a1_coef(a, b, c)
                r(1:nx) = y0(:, j) - th*ds*a1_apply(u(:, j))
                call thomas(-th*ds*a(1:nx), 1 - th*ds*b(1:nx), -th*ds*c(1:nx), r(1:nx), y1(:, j))
            end do
            ! l sweeps: (I - th ds A2) u_new = y1 - th ds A2 u
            do i = 1, nx
                call a2_coef(i, a, b, c)
                r(1:nl) = y1(i, :) - th*ds*(a(1:nl)*eoshift(u(i, :), -1) + b(1:nl)*u(i, :) + &
                    c(1:nl)*eoshift(u(i, :), 1))
                call thomas(-th*ds*a(1:nl), 1 - th*ds*b(1:nl), -th*ds*c(1:nl), r(1:nl), y0(i, :))
            end do
            u = y0
        end do
        vg = u/tau
        deallocate(bx_p, dd_p, volx_p)
    end subroutine vix_pde

    subroutine a1_coef(aa, bb, cc)
        real(dp), intent(out) :: aa(:), bb(:), cc(:)
        integer :: ii
        real(dp) :: bc
        do ii = 2, nx - 1
            aa(ii) = dd_p(ii)/dx**2 - bx_p(ii)/(2*dx)
            bb(ii) = -2*dd_p(ii)/dx**2
            cc(ii) = dd_p(ii)/dx**2 + bx_p(ii)/(2*dx)
        end do
        bc = bx_p(1)
        aa(1) = 0
        bb(1) = -bc/dx
        cc(1) = bc/dx
        bc = bx_p(nx)
        aa(nx) = -bc/dx
        bb(nx) = bc/dx
        cc(nx) = 0
    end subroutine a1_coef
    function a1_apply(v) result(w)
        real(dp), intent(in) :: v(:)
        real(dp) :: w(size(v)), aa(nx), bb(nx), cc(nx)
        call a1_coef(aa, bb, cc)
        w = aa*eoshift(v, -1) + bb*v + cc*eoshift(v, 1)
    end function a1_apply
    subroutine a2_coef(ii, aa, bb, cc)
        integer, intent(in) :: ii
        real(dp), intent(out) :: aa(:), bb(:), cc(:)
        integer :: jj
        real(dp) :: s2
        aa(1:nl) = 0
        bb(1:nl) = 0
        cc(1:nl) = 0
        do jj = 2, nl - 1
            s2 = 0.5_dp*sg(ii, jj)**2
            aa(jj) = s2*(1/dl**2 + 1/(2*dl))
            bb(jj) = -2*s2/dl**2
            cc(jj) = s2*(1/dl**2 - 1/(2*dl))
        end do
    end subroutine a2_coef
    subroutine apply_all(v, w)
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(out) :: w(:,:)
        real(dp) :: aa(max(nx, nl)), bb(max(nx, nl)), cc(max(nx, nl))
        integer :: ii, jj
        do jj = 1, nl
            w(:, jj) = a1_apply(v(:, jj))
        end do
        do ii = 1, nx
            call a2_coef(ii, aa, bb, cc)
            w(ii, :) = w(ii, :) + aa(1:nl)*eoshift(v(ii, :), -1) + bb(1:nl)*v(ii, :) + cc(1:nl)*eoshift(v(ii, :), 1)
        end do
        do jj = 2, nl - 1
            do ii = 2, nx - 1
                w(ii, jj) = w(ii, jj) + rho_p*volx_p(ii)*sg(ii, jj)*(v(ii+1, jj+1) - v(ii+1, jj-1) - v(ii-1, jj+1) &
                    + v(ii-1, jj-1))/(4*dx*dl)
            end do
        end do
    end subroutine apply_all

    pure subroutine thomas(a, b, c, r, x)
        real(dp), intent(in) :: a(:), b(:), c(:), r(:)
        real(dp), intent(out) :: x(:)
        real(dp) :: cp(size(b)), dp_(size(b)), m
        integer :: i, n
        n = size(b)
        cp(1) = c(1)/b(1)
        dp_(1) = r(1)/b(1)
        do i = 2, n
            m = b(i) - a(i)*cp(i-1)
            cp(i) = c(i)/m
            dp_(i) = (r(i) - a(i)*dp_(i-1))/m
        end do
        x(n) = dp_(n)
        do i = n - 1, 1, -1
            x(i) = dp_(i) - cp(i)*x(i+1)
        end do
    end subroutine thomas

    pure real(dp) function interp2(xg, lg, v, x, l)
        real(dp), intent(in) :: xg(:), lg(:), v(:,:), x, l
        real(dp) :: fx, fl_, xx, ll
        integer :: i, j
        xx = min(max(x, xg(1)), xg(size(xg)))
        ll = min(max(l, lg(1)), lg(size(lg)))
        i = min(int((xx - xg(1))/(xg(2) - xg(1))) + 1, size(xg) - 1)
        j = min(int((ll - lg(1))/(lg(2) - lg(1))) + 1, size(lg) - 1)
        fx = (xx - xg(i))/(xg(i+1) - xg(i))
        fl_ = (ll - lg(j))/(lg(j+1) - lg(j))
        interp2 = (1 - fx)*((1 - fl_)*v(i, j) + fl_*v(i, j+1)) + fx*((1 - fl_)*v(i+1, j) + fl_*v(i+1, j+1))
    end function interp2

    ! Heston variance by Andersen's QE scheme; int sqrt(v) dW from the v
    ! increment, (dv - kappa theta dt + kappa int v)/sigma_v, times Y^(beta-1)
    ! at the start of the step. VIX exact for beta = 1 (linear in v).
    subroutine heston_paths(t_, ysl, vix, xst, lst)
        real(dp), intent(in) :: t_(np)
        real(dp), intent(inout) :: ysl(:,:), vix(:,:), xst(:,:), lst(:,:)
        real(dp) :: rho, v0, kap, th_, sv, beta, rr, v, vn, ly, y, fy, dt, e, m, s2, psi, b2, aa, pp, bq, uu, iv, iw, vv, sgn_, z
        integer :: ip, j, k, isl, ifu
        rho = t_(1)
        v0 = t_(2)
        kap = t_(3)
        th_ = t_(4)
        sv = t_(5)
        beta = t_(10)
        rr = sqrt(max(1 - rho*rho, 0.0_dp))
        do ip = 1, 2*npair
            j = (ip + 1)/2
            sgn_ = merge(1.0_dp, -1.0_dp, mod(ip, 2) == 1)
            v = v0
            ly = 0
            isl = 1
            do k = 1, ns
                dt = tg(k) - tg(k-1)
                z = sgn_*z1(j, k)
                e = exp(-kap*dt)
                m = th_ + (v - th_)*e
                s2 = v*sv**2*e*(1 - e)/kap + th_*sv**2*(1 - e)**2/(2*kap)
                psi = s2/max(m*m, 1.0e-300_dp)
                if (psi <= 1.5_dp) then
                    b2 = 2/psi - 1 + sqrt(2/psi)*sqrt(2/psi - 1)
                    aa = m/(1 + b2)
                    vn = aa*(sqrt(b2) + z)**2
                else
                    pp = (psi - 1)/(psi + 1)
                    bq = (1 - pp)/m
                    uu = 0.5_dp*erfc(-z/sqrt(2.0_dp))
                    if (uu <= pp) then
                        vn = 0
                    else
                        vn = log((1 - pp)/(1 - uu))/bq
                    end if
                end if
                y = min(max(exp(ly), 0.25_dp), 4.0_dp)
                fy = y**(beta - 1)
                iv = 0.5_dp*(v + vn)*dt
                iw = fy*(vn - v - kap*th_*dt + kap*iv)/sv
                vv = fy*fy*iv
                ly = ly + rho*iw + rr*sqrt(vv)*sgn_*z2(j, k) - 0.5_dp*vv
                v = vn
                do while (isl <= nsl)
                    if (sl_step(isl) /= k) exit
                    ysl(ip, isl) = exp(ly)
                    isl = isl + 1
                end do
                do ifu = 1, nfut
                    if (fut_step(ifu) /= k) cycle
                    xst(ip, ifu) = v
                    lst(ip, ifu) = ly
                    vix(ip, ifu) = th_ + (v - th_)*(1 - exp(-kap*tau))/(kap*tau)
                end do
            end do
        end do
    end subroutine heston_paths

    pure real(dp) function pfun(z, a0, a3, a5)
        real(dp), intent(in) :: z, a0, a3, a5
        pfun = a0 + z + a3*z**3 + a5*z**5
    end function pfun

    pure real(dp) function dp_fun(z, a3, a5)
        real(dp), intent(in) :: z, a3, a5
        dp_fun = 1 + 3*a3*z**2 + 5*a5*z**4
    end function dp_fun

    pure real(dp) function bigp(z, a0, a3, a5)
        real(dp), intent(in) :: z, a0, a3, a5
        bigp = a0*z + z**2/2 + a3*z**4/4 + a5*z**6/6
    end function bigp

    pure real(dp) function cv_price(yv, k, side)
        real(dp), intent(in) :: yv(:), k
        integer, intent(in) :: side
        real(dp) :: pay(size(yv)), my, mp, c
        pay = max(side*(yv - k), 0.0_dp)
        my = sum(yv)/size(yv)
        mp = sum(pay)/size(yv)
        c = sum((pay - mp)*(yv - my))/max(sum((yv - my)**2), tiny(1.0_dp))
        cv_price = mp - c*(my - 1)
    end function cv_price

    subroutine residuals(t_, r)
        real(dp), intent(in) :: t_(np)
        real(dp), intent(out) :: r(:)
        integer :: j
        call evaluate(t_)
        do j = 1, nopt
            r(j) = (mspx(j) - op(j))/ovega(j)*100/tol_spx
        end do
        do j = 1, nfut
            r(nopt + j) = (mfut(j) - pf(j))/tol_fut
        end do
        do j = 1, nvo
            r(nopt + nfut + j) = (mvo(j) - vp(j))/vvega(j)*100/tol_vix
        end do
        where (r /= r) r = 1.0e3_dp
    end subroutine residuals

    ! ---------------------------------------------------------------- fit
    pure function to_theta(z, base, mask) result(t_)
        real(dp), intent(in) :: z(:), base(np)
        logical, intent(in) :: mask(np)
        real(dp) :: t_(np)
        integer :: j, m
        t_ = base
        m = 0
        do j = 1, np
            if (.not. mask(j)) cycle
            m = m + 1
            t_(j) = lo(j) + (hi(j) - lo(j))/(1 + exp(-z(m)))
        end do
    end function to_theta

    subroutine fit(t_, mask, title, fout)
        real(dp), intent(inout) :: t_(np)
        logical, intent(in) :: mask(np)
        character(len=*), intent(in) :: title
        real(dp), intent(out) :: fout
        integer :: nz, nr, j, m, it, inner, niter
        real(dp), allocatable :: z(:), zt(:), r(:), rt(:), jac(:,:), a(:,:), g(:), dz(:), rp(:)
        real(dp) :: f, ft, mu, u
        nz = count(mask)
        nr = nopt + nfut + nvo
        allocate(z(nz), zt(nz), r(nr), rt(nr), rp(nr), jac(nr, nz), a(nz, nz), g(nz), dz(nz))
        m = 0
        do j = 1, np
            if (.not. mask(j)) cycle
            m = m + 1
            u = (min(max(t_(j), lo(j) + 1.0e-6_dp), hi(j) - 1.0e-6_dp) - lo(j))/(hi(j) - lo(j))
            z(m) = log(u/(1 - u))
        end do
        call residuals(to_theta(z, t_, mask), r)
        f = sum(r**2)
        mu = 1.0e-2_dp
        niter = 0
        do it = 1, max_iter
            niter = it
            do j = 1, nz
                zt = z
                zt(j) = zt(j) + 1.0e-3_dp
                call residuals(to_theta(zt, t_, mask), rp)
                jac(:, j) = (rp - r)/1.0e-3_dp
            end do
            a = matmul(transpose(jac), jac)
            g = matmul(transpose(jac), r)
            do inner = 1, 12
                dz = solve(a, g, mu)
                zt = z - dz
                call residuals(to_theta(zt, t_, mask), rt)
                ft = sum(rt**2)
                if (ft < f) exit
                mu = mu*10
            end do
            if (ft >= f) exit
            if ((f - ft) < 1.0e-6_dp*f) then
                z = zt
                r = rt
                f = ft
                exit
            end if
            z = zt
            r = rt
            f = ft
            mu = max(mu/5, 1.0e-8_dp)
        end do
        t_ = to_theta(z, t_, mask)
        call report(title, t_, .false.)
        write(output_unit, '(a,i0,a,f12.2)') '   LM iterations ', niter, ', objective ', f
        fout = f
    end subroutine fit

    function solve(a, g, mu) result(x)
        real(dp), intent(in) :: a(:,:), g(:), mu
        real(dp) :: x(size(g)), m(size(g), size(g)+1), t, piv
        integer :: n, j, k, p
        n = size(g)
        m(:, 1:n) = a
        do j = 1, n
            m(j, j) = a(j, j)*(1 + mu) + 1.0e-12_dp
        end do
        m(:, n+1) = g
        do j = 1, n
            p = maxloc(abs(m(j:n, j)), 1) + j - 1
            if (p /= j) m([j, p], :) = m([p, j], :)
            piv = m(j, j)
            m(j, :) = m(j, :)/piv
            do k = 1, n
                if (k == j) cycle
                t = m(k, j)
                m(k, :) = m(k, :) - t*m(j, :)
            end do
        end do
        x = m(:, n+1)
    end function solve

    ! ---------------------------------------------------------------- output
    subroutine report(title, t_, eval)
        character(len=*), intent(in) :: title
        real(dp), intent(in) :: t_(np)
        logical, intent(in) :: eval
        real(dp) :: ivm, es, ev, ef, evp, esp
        integer :: j, n1, n2
        call evaluate(t_)
        es = 0
        esp = 0
        n1 = 0
        do j = 1, nopt
            ivm = black_iv(oside(j), sf(osl(j)), ok(j), st(osl(j)), sd(osl(j)), mspx(j))
            if (ivm == ivm) then
                es = es + (100*(ivm - oiv(j)))**2
                n1 = n1 + 1
            end if
            esp = esp + (mspx(j) - op(j))**2
        end do
        ev = 0
        evp = 0
        n2 = 0
        do j = 1, nvo
            ivm = black_iv(vside(j), vf(vsl(j)), vk(j), vt(vsl(j)), exp(-vr(vsl(j))*vt(vsl(j))), mvo(j))
            if (ivm == ivm) then
                ev = ev + (100*(ivm - viv(j)))**2
                n2 = n2 + 1
            end if
            evp = evp + (mvo(j) - vp(j))**2
        end do
        ef = sqrt(sum((mfut - pf)**2)/nfut)
        if (.not. eval) write(output_unit, '(/a)') title
        if (eval) write(output_unit, '(a)') title
        write(output_unit, '(a,10(a9))') '   ', (pname(j), j = 1, np)
        write(output_unit, '(a,10f9.4)') '   ', t_
        write(output_unit, '(a,f7.3,a,f7.3,a,f7.3,a,f7.3,a,f7.3,a)') '   RMSE: SPX ', sqrt(es/max(n1, 1)), &
            ' vol pts (', sqrt(esp/nopt), ' index pts); VIX futures ', ef, '; VIX options ', &
            sqrt(ev/max(n2, 1)), ' vol pts (', sqrt(evp/nvo), ')'
        write(output_unit, '(a,10f8.3)') '   VIX futures model: ', mfut
    end subroutine report

    subroutine option_table(ta, tb, tc)
        real(dp), intent(in) :: ta(np), tb(np), tc(np)
        real(dp) :: ia(nopt), ib(nopt), ic(nopt), ja(nvo), jb(nvo), jc(nvo)
        integer :: j
        call model_ivs(ta, ia, ja)
        call model_ivs(tb, ib, jb)
        call model_ivs(tc, ic, jc)
        write(output_unit, '(/a)') 'Implied vols (percent): market against fits A (beta 1), B (free), C (beta 0)'
        write(output_unit, '(a)') '   expiry   strike  k/F     market      A      B      C'
        do j = 1, nopt
            write(output_unit, '(f9.4,f9.0,f6.3,4f7.2)') st(osl(j)), ok(j), ok(j)/sf(osl(j)), 100*oiv(j), &
                100*ia(j), 100*ib(j), 100*ic(j)
        end do
        write(output_unit, '(a)') '   VIX expiry strike  k/F     market      A      B      C'
        do j = 1, nvo
            write(output_unit, '(f9.4,f9.1,f6.3,4f7.1)') vt(vsl(j)), vk(j), vk(j)/vf(vsl(j)), 100*viv(j), &
                100*ja(j), 100*jb(j), 100*jc(j)
        end do
    end subroutine option_table

    subroutine model_ivs(t_, is, iv)
        real(dp), intent(in) :: t_(np)
        real(dp), intent(out) :: is(nopt), iv(nvo)
        integer :: j, l
        call evaluate(t_)
        do j = 1, nopt
            l = osl(j)
            is(j) = black_iv(oside(j), sf(l), ok(j), st(l), sd(l), mspx(j))
        end do
        do j = 1, nvo
            l = vsl(j)
            iv(j) = black_iv(vside(j), vf(l), vk(j), vt(l), exp(-vr(l)*vt(l)), mvo(j))
        end do
    end subroutine model_ivs

    ! ---------------------------------------------------------------- checks
    subroutine heston_checks(ta, tb)   ! tb: the fit whose PDE VIX is checked
        real(dp), intent(in) :: ta(np), tb(np)
        real(dp) :: tc(np)
        type(heston_parameters) :: hm
        type(heston_result) :: hr
        real(dp) :: vs(5), ys(3), v, vn, ly, y, fy, acc, e, m, s2, psi, b2, aa, pp, bq, uu, iv, iw, z(2), dt, &
            s2m, sdev, rr
        real(dp), allocatable :: samp(:), xg(:), lg(:), ug(:,:)
        integer :: j, l, iv_, iy, ip, k, nin, nst
        integer(int64) :: idx
        write(output_unit, '(/a)') 'Checks'
        tc = tb
        if (check_beta < huge(1.0_dp)) tc(10) = check_beta
        hm = heston_parameters(v0=ta(2), kappa=ta(3), theta=ta(4), sigma=ta(5), rho=ta(1))
        call evaluate(ta)
        write(output_unit, '(a)') '1. beta = 1: SPX Monte Carlo against the Heston closed form (qf_heston)'
        do j = 1, nopt
            l = osl(j)
            hr = heston_price(oside(j), sspot(l), ok(j), st(l), sr(l), sq(l), hm)
            write(output_unit, '(a,f8.4,f8.0,a,f10.3,a,f10.3)') '   T =', st(l), ok(j), ': MC ', mspx(j), &
                ', closed form ', hr%price
        end do
        ! nested check of the PDE VIX at fit C
        call vix_pde(tc, tf(1), xg, lg, ug)
        vs = [0.25_dp, 0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp]*tc(4)
        ys = [0.9_dp, 1.0_dp, 1.1_dp]
        nin = 20000
        nst = 240
        dt = tau/nst
        rr = sqrt(1 - tc(1)**2)
        allocate(samp(nin))
        write(output_unit, '(a,f6.3,a)') '2. VIX from the PDE against nested MC (20000 inner paths, 240 QE steps), fit B'// &
            ' (beta = ', tc(10), ')'
        write(output_unit, '(a)') '   v/theta   Y_T       PDE    nested    se'
        do iv_ = 1, 5
            do iy = 1, 3
                do ip = 1, nin
                    v = vs(iv_)
                    ly = log(ys(iy))
                    acc = 0
                    do k = 1, nst
                        idx = int(ip, int64)*100000 + k + 1000*(iv_*10 + iy)
                        z(1) = counter_normal(idx, 21_int64, 9_int64)
                        z(2) = counter_normal(idx, 22_int64, 9_int64)
                        e = exp(-tc(3)*dt)
                        m = tc(4) + (v - tc(4))*e
                        s2 = v*tc(5)**2*e*(1 - e)/tc(3) + tc(4)*tc(5)**2*(1 - e)**2/(2*tc(3))
                        psi = s2/max(m*m, 1.0e-300_dp)
                        if (psi <= 1.5_dp) then
                            b2 = 2/psi - 1 + sqrt(2/psi)*sqrt(2/psi - 1)
                            aa = m/(1 + b2)
                            vn = aa*(sqrt(b2) + z(1))**2
                        else
                            pp = (psi - 1)/(psi + 1)
                            bq = (1 - pp)/m
                            uu = 0.5_dp*erfc(-z(1)/sqrt(2.0_dp))
                            vn = 0
                            if (uu > pp) vn = log((1 - pp)/(1 - uu))/bq
                        end if
                        y = min(max(exp(ly), 0.25_dp), 4.0_dp)
                        fy = y**(tc(10) - 1)
                        iv = 0.5_dp*(v + vn)*dt
                        iw = fy*(vn - v - tc(3)*tc(4)*dt + tc(3)*iv)/tc(5)
                        acc = acc + fy*fy*iv
                        ly = ly + tc(1)*iw + rr*fy*sqrt(iv)*z(2) - 0.5_dp*fy*fy*iv
                        v = vn
                    end do
                    samp(ip) = acc
                end do
                s2m = sum(samp)/nin
                sdev = sqrt(sum((samp - s2m)**2)/(nin - 1)/nin)
                write(output_unit, '(f9.2,f7.2,2f10.3,f7.3)') vs(iv_)/tc(4), ys(iy), &
                    100*sqrt(max(interp2(xg, lg, ug, vs(iv_), log(ys(iy))), 0.0_dp)), 100*sqrt(s2m/tau), &
                    50*sdev/sqrt(s2m*tau)
            end do
        end do
    end subroutine heston_checks

    subroutine run_checks(ta, tb, tc)
        real(dp), intent(in) :: ta(np), tb(np), tc(np)
        type(quintic_parameters) :: qm
        type(quintic_vix_result) :: qv
        type(quintic_result), allocatable :: qo(:)
        integer :: j, l, m
        integer, allocatable :: idx(:)
        real(dp) :: tq(np)
        write(output_unit, '(/a)') 'Checks'
        if (check_beta < huge(1.0_dp)) then
            ! only the nested VIX check, at the --start parameters with beta = --check-beta
            tq = th0
            tq(10) = check_beta
            call nested_check(tq, '--start')
            return
        end if
        ! beta = 1 against qf_quintic_ou
        qm = quintic_parameters(rho=ta(1), h=ta(2), eps=ta(3), a0=ta(4), a1=1.0_dp, a3=ta(5), a5=ta(6), &
            xi0=ta(7), xi_inf=ta(8), xi_kappa=ta(9))
        call evaluate(ta)
        write(output_unit, '(a)') '1. beta = 1 against qf_quintic_ou: VIX futures (closed form) and SPX'// &
            ' (conditional MC, 65536 paths, 1000 steps a year)'
        do j = 1, nfut
            qv = quintic_vix_future(qm, tf(j))
            write(output_unit, '(a,f8.4,a,f9.4,a,f9.4)') '   VIX future T = ', tf(j), ': this MC ', mfut(j), &
                ', closed form ', qv%future
        end do
        do l = 1, nsl
            idx = pack([(j, j = 1, nopt)], osl == l)
            m = size(idx)
            allocate(qo(m))
            call quintic_price_strip(oside(idx), sspot(l), ok(idx), st(l), sr(l), sq(l), qm, qo, paths=65536, &
                steps_per_year=1000)
            do j = 1, m
                write(output_unit, '(a,f8.4,f8.0,a,f10.3,a,f10.3,a,f6.3,a)') '   SPX T =', st(l), ok(idx(j)), &
                    ': this MC ', mspx(idx(j)), ', qf_quintic_ou ', qo(j)%price, ' (se ', qo(j)%standard_error, ')'
            end do
            deallocate(qo)
        end do
        ! convergence of the uniform-step library pricer on the first slice
        idx = pack([(j, j = 1, nopt)], osl == 1)
        m = size(idx)
        allocate(qo(m))
        write(output_unit, '(a)') '   qf_quintic_ou on the first slice against its steps per year (16384 paths):'
        write(output_unit, '(a,20f9.2)') '     this MC        ', mspx(idx)
        do l = 1, 4
            call quintic_price_strip(oside(idx), sspot(1), ok(idx), st(1), sr(1), sq(1), qm, qo, paths=16384, &
                steps_per_year=250*4**l)
            write(output_unit, '(a,i6,a,20f9.2)') '     steps ', 250*4**l, '    ', qo%price
        end do
        deallocate(qo)
        call nested_check(tb, 'fit B')
        call nested_check(tc, 'fit C')
    end subroutine run_checks

    ! VIX approximation against nested Monte Carlo at states (x, y) at the
    ! first VIX expiry
    subroutine nested_check(t_, label)
        real(dp), intent(in) :: t_(np)
        character(len=*), intent(in) :: label
        real(dp) :: rho, hh, eps, a0, a3, a5, beta, kap, eta, gam, d(0:deg), c0(0:deg), tt, sx
        real(dp) :: sgv, xs(5), ys(3), x, ly, y, fy, s2, acc, approx, nested, sdev, dt, u, g, v, xn, z(2)
        integer :: ix, iy, ip, k, nin, nst
        integer(int64) :: idx
        real(dp), allocatable :: samp(:), gk(:), xg(:), lg(:), ug(:,:)
        rho = t_(1)
        hh = t_(2)
        eps = t_(3)
        a0 = t_(4)
        a3 = t_(5)
        a5 = t_(6)
        beta = t_(10)
        kap = (0.5_dp - hh)/eps
        eta = eps**(hh - 0.5_dp)
        gam = 2*beta - 2
        d = p2coef(t_)
        tt = tf(1)
        sx = eta*sqrt((1 - exp(-2*kap*tt))/(2*kap))
        xs = [-2.0_dp, -1.0_dp, 0.0_dp, 1.0_dp, 2.0_dp]*sx
        ys = [0.9_dp, 1.0_dp, 1.1_dp]
        nin = 20000
        nst = 240
        dt = tau/nst
        allocate(samp(nin), gk(nst))
        do k = 1, nst
            u = tt + (k - 1)*dt
            c0 = cond_coef(d, eta**2*(1 - exp(-2*kap*u))/(2*kap))
            gk(k) = sqrt(xi_curve(t_, u)/c0(0))
        end do
        write(output_unit, '(a,f7.3,a)') '2. VIX from the PDE (and the frozen-Y value) against nested MC (20000 inner paths, 240 steps),'// &
            ' '//label//' (beta = ', beta, '), first VIX expiry'
        call vix_pde(t_, tt, xg, lg, ug)
        write(output_unit, '(a)') '   X_T/sd   Y_T  frozen Y       PDE    nested    se'
        do ix = 1, size(xs)
            do iy = 1, size(ys)
                approx = vix_approx(t_, tt, xs(ix), ys(iy))
                do ip = 1, nin
                    x = xs(ix)
                    ly = log(ys(iy))
                    acc = 0
                    do k = 1, nst
                        g = gk(k)
                        y = min(max(exp(ly), 0.25_dp), 4.0_dp)
                        fy = y**(beta - 1)
                        sgv = g*(a0 + x + a3*x**3 + a5*x**5)*fy
                        v = sgv**2
                        idx = int(ip, int64)*100000 + k + 1000*(ix*10 + iy)
                        z(1) = counter_normal(idx, 11_int64, 7_int64)
                        z(2) = counter_normal(idx, 12_int64, 7_int64)
                        xn = exp(-kap*dt)*x + eta*sqrt((1 - exp(-2*kap*dt))/(2*kap))*z(1)
                        acc = acc + v*dt
                        ly = ly + sgv*sqrt(dt)*(rho*z(1) + sqrt(1 - rho*rho)*z(2)) - 0.5_dp*v*dt
                        x = xn
                    end do
                    samp(ip) = acc
                end do
                s2 = sum(samp)/nin
                nested = 100*sqrt(s2/tau)
                sdev = sqrt(sum((samp - s2)**2)/(nin - 1)/nin)
                write(output_unit, '(f9.1,f7.2,f9.3,f11.3,f9.3,f7.3)') xs(ix)/sx, ys(iy), approx, &
                    100*sqrt(max(interp2(xg, lg, ug, xs(ix), log(ys(iy))), 0.0_dp)), nested, &
                    50*sdev/sqrt(s2*tau)
            end do
        end do
    end subroutine nested_check

    ! frozen-Y value: the beta = 1 closed form times Y_T^gamma
    real(dp) function vix_approx(t_, tt, x, y0)
        real(dp), intent(in) :: t_(np), tt, x, y0
        real(dp) :: kap, eta, gam, d(0:deg), cc(0:deg), c0(0:deg), hv, tot, g2, y
        integer :: l, a
        kap = (0.5_dp - t_(2))/t_(3)
        eta = t_(3)**(t_(2) - 0.5_dp)
        gam = 2*t_(10) - 2
        d = p2coef(t_)
        hv = tau/mvix
        y = min(max(y0, 0.25_dp), 4.0_dp)
        tot = 0
        do l = 0, mvix
            cc = cond_coef(d, eta**2*(1 - exp(-2*kap*l*hv))/(2*kap))
            c0 = cond_coef(d, eta**2*(1 - exp(-2*kap*(tt + l*hv)))/(2*kap))
            g2 = xi_curve(t_, tt + l*hv)/c0(0)
            a = merge(1, merge(4, 2, mod(l, 2) == 1), l == 0 .or. l == mvix)
            tot = tot + a*g2*horner(cc, exp(-kap*l*hv)*x)
        end do
        vix_approx = 100*sqrt(max(tot*hv/3/tau*y**gam, 0.0_dp))
    end function vix_approx

end program spx_vix_beta

! Checks of qf_vdv: terminal curves against closed forms (GBM, Brennan-
! Schwartz, Heston, section 2.3, example 2.1 and section 2.7 of arXiv
! 2608.01479), time-invariance of psi under the backward relation for
! time-homogeneous X, recovery of LV-VIX local vols from model prices, the
! consistency Theta x^2 = E[int psi] for a time-inhomogeneous LV-VIX
! process, Monte Carlo against the PDE, and recovery of rho.
program test_vdv
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put
    use qf_vdv
    implicit none
    integer :: failures = 0

    call gbm()
    call brennan_schwartz()
    call heston()
    call local_vol()
    if (failures > 0) then
        write(*, '(i0,a)') failures, ' failure(s)'
        error stop 1
    end if
    write(*, '(a)') 'all VDV checks passed'
contains
    subroutine check(ok, label, value)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        real(dp), intent(in) :: value

        write(*, '(a,a,es11.3)') merge('pass ', 'FAIL ', ok), label, value
        if (.not. ok) failures = failures + 1
    end subroutine check

    ! max |psi_t(x) - p(x)|/x^2 over [lo, hi], p the terminal polynomial
    real(dp) function psi_drift(m, t, lo, hi) result(e)
        type(vdv_model), intent(in) :: m
        real(dp), intent(in) :: t, lo, hi
        real(dp) :: x
        integer :: i

        e = 0
        do i = 1, size(m%y)
            x = exp(m%y(i))
            if (x < lo .or. x > hi) cycle
            e = max(e, abs(m%psi(i, nint(t/m%h)) - (m%a(0) + m%a(1)*x + m%a(2)*x*x))/(x*x))
        end do
    end function psi_drift

    ! consistency at X_0 = x0 for t = 0, and over the 0.5-99.5% range of X_t
    ! at t = 0.12 and 0.24
    function consist(m, p) result(e)
        type(vdv_model), intent(in) :: m
        type(vdv_process), intent(in) :: p
        real(dp) :: e(3), q(2)
        integer :: j

        e(1) = vdv_consistency(m, 0.0_dp, 0.99_dp*p%x0, 1.01_dp*p%x0, 4)
        do j = 1, 2
            call vdv_quantiles(p, j*0.12_dp, [0.005_dp, 0.995_dp], q)
            e(j + 1) = vdv_consistency(m, j*0.12_dp, q(1), q(2), 4)
        end do
    end function consist

    subroutine gbm()
        type(vdv_process) :: p
        type(vdv_model) :: m
        real(dp) :: c, s2t

        p%kind = vdv_gbm
        p%sigma = 0.7_dp
        p%x0 = 0.2_dp
        s2t = p%sigma**2*p%window
        c = s2t/(exp(s2t) - 1)
        call vdv_build(m, p, 0.25_dp, 30, 0.08_dp, 0.6_dp, 401, log(0.01_dp), log(4.0_dp), 4)
        call check(abs(m%a(2) - c) <= 1.0e-5_dp .and. abs(m%a(1)) <= 1.0e-5_dp .and. abs(m%a(0)) <= 1.0e-6_dp, &
            'GBM terminal curve c x^2, c = sigma^2 Theta/(exp(sigma^2 Theta) - 1)', abs(m%a(2) - c))
        call check(psi_drift(m, 0.0_dp, 0.08_dp, 0.6_dp) <= 1.0e-4_dp, 'GBM psi_0 = terminal curve', &
            psi_drift(m, 0.0_dp, 0.08_dp, 0.6_dp))
        call check(vdv_consistency(m, 0.0_dp, 0.08_dp, 0.6_dp, 4) <= 1.0e-4_dp, 'GBM consistency at t = 0', &
            vdv_consistency(m, 0.0_dp, 0.08_dp, 0.6_dp, 4))
    end subroutine gbm

    subroutine brennan_schwartz()
        type(vdv_process) :: p
        type(vdv_model) :: m
        real(dp) :: k, th, s, w, be, ik, ib, b11, b01, b22, b12, b02, a(0:2)

        p%kind = vdv_brennan_schwartz
        p%k = 5
        p%theta_c = 0.2_dp
        p%sigma = 0.8_dp
        p%x0 = 0.17_dp
        k = p%k
        th = p%theta_c
        s = p%sigma
        w = p%window
        be = 2*k - s*s
        ik = (1 - exp(-k*w))/k
        ib = (1 - exp(-be*w))/be
        ! integrated moment coefficients bbar(l, k) of example 2.1
        b11 = ik
        b01 = th*(w - ik)
        b22 = ib
        b12 = 2*k*th*(ik - ib)/(k - s*s)
        b02 = 2*k*th*th*(w - ib)/be - 2*k*th*th*(ik - ib)/(k - s*s)
        a(2) = w/b22
        a(1) = -a(2)*b12/b11
        a(0) = -(a(2)*b02 + a(1)*b01)/w
        call vdv_build(m, p, 0.25_dp, 30, 0.08_dp, 0.6_dp, 401, log(0.01_dp), log(4.0_dp), 4)
        write(*, '(a,3es16.8)') '  Brennan-Schwartz a0 a1 a2 exact ', a
        write(*, '(a,3es16.8)') '  Brennan-Schwartz a0 a1 a2 PDE   ', m%a
        call check(maxval(abs(m%a - a)/[1.0e-2_dp, 1.0e-1_dp, 1.0_dp]) <= 5.0e-4_dp, &
            'Brennan-Schwartz terminal curve (scaled max error)', maxval(abs(m%a - a)/[1.0e-2_dp, 1.0e-1_dp, 1.0_dp]))
        call check(psi_drift(m, 0.0_dp, 0.08_dp, 0.6_dp) <= 1.0e-3_dp, 'Brennan-Schwartz psi_0 = terminal curve', &
            psi_drift(m, 0.0_dp, 0.08_dp, 0.6_dp))
    end subroutine brennan_schwartz

    ! section 2.7 with kappa 2, theta 0.04, xi 0.5 and Theta = 1/12 (the
    ! window of the paper's table 1): psi(x) = x^2/B + vbar (1 - 1/B)
    subroutine heston()
        type(vdv_process) :: p
        type(vdv_model) :: m
        real(dp) :: b, e

        p%kind = vdv_heston
        p%window = 1.0_dp/12
        p%kappa = 2
        p%vbar = 0.04_dp
        p%xi = 0.5_dp
        p%x0 = 0.2_dp
        b = (1 - exp(-p%kappa*p%window))/(p%kappa*p%window)
        call vdv_build(m, p, 0.25_dp, 30, 0.1_dp, 0.5_dp, 401, log(0.03_dp), log(3.0_dp), 4)
        write(*, '(a,3f12.7)') '  Heston a0 a1 a2 exact ', p%vbar*(1 - 1/b), 0.0_dp, 1/b
        write(*, '(a,3f12.7)') '  Heston a0 a1 a2 PDE   ', m%a
        e = max(abs(m%a(2) - 1/b), abs(m%a(0) - p%vbar*(1 - 1/b))*10, abs(m%a(1)))
        call check(e <= 2.0e-5_dp, 'Heston terminal curve (paper table 1: 1.085647, -0.003426)', e)
        call check(abs(1/b - 1.085647_dp) <= 1.0e-6_dp, 'Heston 1/B against the paper', abs(1/b - 1.085647_dp))
    end subroutine heston

    subroutine local_vol()
        integer, parameter :: ns = 4, nk = 15
        real(dp), parameter :: mats(ns) = [0.0890_dp, 0.1663_dp, 0.2430_dp, 0.3389_dp]
        real(dp), parameter :: futs(ns) = [0.1965_dp, 0.2044_dp, 0.2088_dp, 0.2152_dp]
        real(dp), parameter :: shape(5) = [0.9_dp, 1.0_dp, 1.25_dp, 1.5_dp, 1.7_dp]
        type(vdv_vix_slice) :: sl(ns)
        type(vdv_spx_slice) :: spx(2)
        type(vdv_process) :: p, q
        type(vdv_model) :: m
        real(dp) :: rmse(ns), c(nk), e, ep, quant(2), se, mc, pde(1), rho, vr, pr
        real(dp), allocatable :: av(:, :), bm(:, :), xv(:, :)
        integer :: i, j

        do i = 1, ns
            sl(i)%maturity = mats(i)
            sl(i)%rate = 0.04_dp
            sl(i)%future = futs(i)
            sl(i)%strike = futs(i)*[(0.8_dp + 0.1_dp*j, j = 0, nk - 1)]
            sl(i)%side = merge(qf_put, qf_call, sl(i)%strike < futs(i))
        end do
        call vdv_set_lv_nodes(p, 8.0_dp, 0.1739_dp, sl, 5)
        do i = 1, ns
            p%lv(1:5, i) = (1.2_dp + 0.15_dp*i)*shape
        end do
        e = 0
        do i = 1, ns
            e = max(e, abs(vdv_mean(p, mats(i)) - futs(i)))
            c = vdv_vix_calls(p, mats(i), [0.0_dp, sl(i)%strike(2:)])
            e = max(e, abs(c(1) - futs(i)))
            c = vdv_vix_calls(p, mats(i), sl(i)%strike)
            sl(i)%price = exp(-sl(i)%rate*mats(i))*merge(c - (futs(i) - sl(i)%strike), c, sl(i)%side == qf_put)
        end do
        call check(e <= 1.0e-10_dp, 'LV-VIX theta from futures: E[X_T] and c(T, 0) = future', e)
        q = p
        q%lv = 1
        call vdv_calibrate_lv(q, sl, rmse, 0.0_dp)
        ep = maxval(abs(q%lv(1:5, :)/p%lv(1:5, :) - 1))
        write(*, '(a,4es10.2)') '  LV recovery: vol RMSE by slice', rmse
        call check(maxval(rmse) <= 1.0e-6_dp, 'LV-VIX calibration reprices model quotes (vol RMSE)', maxval(rmse))
        call check(ep <= 1.0e-3_dp, 'LV-VIX local vol nodes recovered (relative)', ep)

        call vdv_quantiles(p, 0.25_dp, [0.005_dp, 0.995_dp], quant)
        call vdv_build(m, p, 0.25_dp, 30, quant(1), quant(2), 401, log(0.02_dp), log(3.0_dp), 4, polynomial=.true.)
        write(*, '(a,3es10.2)') '  LV-VIX paper polynomial: consistency at t = 0 (x0), 0.12, 0.24', &
            consist(m, p)
        q = p
        do i = 1, ns
            q%lv(:, i) = p%lv(:, ns)
            q%theta(i) = p%theta(ns)
            q%znode(:, i) = p%znode(:, ns)
            q%fwd(i) = p%fwd(ns)
        end do
        call vdv_build(m, q, 0.25_dp, 30, quant(1), quant(2), 401, log(0.02_dp), log(3.0_dp), 4)
        call check(maxval(consist(m, q)) <= 1.0e-10_dp, 'time-homogeneous LV-VIX consistency (exact terminal curve)', &
            maxval(consist(m, q)))
        call vdv_build(m, p, 0.25_dp, 30, quant(1), quant(2), 401, log(0.02_dp), log(3.0_dp), 4)
        write(*, '(a,2f8.4,a,3f10.5,a,i0,a,i0,a,es10.2)') '  LV-VIX fit range', quant, ' a0 a1 a2', m%a, ' negative psi nodes ', &
            m%negative, ' exact terminal ', m%iterations, ' T_F error ', m%terminal_error
        ! consistency at X_0 = x0 for t = 0, and over the 0.5-99.5% range of
        ! X_t at later dates
        call check(maxval(consist(m, p)) <= 5.0e-3_dp, 'LV-VIX consistency at t = 0 (x0), 0.12, 0.24 (relative)', &
            maxval(consist(m, p)))
        write(*, '(a,3es10.2)') '  LV-VIX consistency by date', consist(m, p)
        ! Monte Carlo: VIX future and a call against the PDE; rho recovery
        allocate(av(20000, 2), bm(20000, 2), xv(20000, 1))
        call vdv_simulate(m, 20000, 7_int64, 1.0_dp/730, [0.0822_dp, 0.2466_dp], av, bm, [0.2466_dp], xv)
        mc = sum(xv(:, 1))/20000
        se = sqrt(sum((xv(:, 1) - mc)**2)/20000)/sqrt(20000.0_dp)
        e = abs(mc - vdv_mean(p, 0.2466_dp))
        call check(e <= 4*se, 'MC VIX future at 0.2466 within 4 standard errors', e/se)
        pde = vdv_vix_calls(p, 0.2466_dp, [0.25_dp])
        mc = sum(max(xv(:, 1) - 0.25_dp, 0.0_dp))/20000
        se = sqrt(sum((max(xv(:, 1) - 0.25_dp, 0.0_dp) - mc)**2)/20000)/sqrt(20000.0_dp)
        call check(abs(mc - pde(1)) <= 4*se, 'MC VIX 25 call at 0.2466 within 4 standard errors', abs(mc - pde(1))/se)
        do i = 1, 2
            spx(i)%maturity = merge(0.0822_dp, 0.2466_dp, i == 1)
            spx(i)%rate = 0.04_dp
            spx(i)%div = 0.01_dp
            spx(i)%strike = [(6000.0_dp + 250*j, j = 0, 8)]
            spx(i)%side = merge(qf_put, qf_call, spx(i)%strike < 7000)
            spx(i)%price = vdv_spx_prices(av(:, i), bm(:, i), -0.7_dp, 7000.0_dp, spx(i))
        end do
        call vdv_fit_rho(av, bm, 7000.0_dp, spx, rho, vr, pr)
        call check(abs(rho + 0.7_dp) <= 1.0e-6_dp .and. vr <= 1.0e-6_dp, 'rho recovered from model SPX prices', &
            abs(rho + 0.7_dp))
    end subroutine local_vol
end program test_vdv

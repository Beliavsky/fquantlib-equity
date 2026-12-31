! Tests of qf_ms_options: closed-form moments against quadrature, the
! Casassus-Collin-Dufresne quadrature against the Schwartz model 3 closed
! form when the storage terms are zero, zero corrections with deterministic
! rates, Monte Carlo of futures and forward options with stochastic rates,
! and the copper examples of Miltersen and Schwartz (1998), Tables 1-3.
program test_ms_options
    use qf_equity, only: dp, qf_call, black_price
    use qf_ms_options
    use qf_ccd, only: ccd_ncore, ccd_kr, ccd_thr, ccd_sr, ccd_kd, ccd_thd, ccd_sd, ccd_alr, ccd_alx, ccd_sx, &
        ccd_rho1, ccd_rho2, ccd_rho3
    implicit none
    logical :: pass

    pass = .true.
    call check_quadrature()
    call check_ccd()
    call check_deterministic()
    call check_monte_carlo()
    call check_tables()
    if (.not. pass) then
        print '(a)', 'test_ms_options: FAILED'
        error stop 1
    end if
    print '(a)', 'test_ms_options: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    function strong() result(m)
        type(ms_s97) :: m
        m%sf = 0.05_dp
        m%rsf = 0.5_dp
        m%ref = 0.3_dp
    end function strong

    subroutine check_quadrature()
        type(ms_s97) :: m
        real(dp) :: v1, a1, b1, h1, v2, a2, b2, h2, err
        real(dp), parameter :: ts(4) = [0.25_dp, 0.5_dp, 1.0_dp, 2.0_dp], gaps(3) = [0.0_dp, 0.115_dp, 1.0_dp]
        integer :: i, j, c

        err = 0
        do c = 1, 2
            m = ms_s97()
            if (c == 2) m = strong()
            do i = 1, size(ts)
                do j = 1, size(gaps)
                    call ms_s97_moments(m, ts(i), ts(i) + gaps(j), v1, a1, b1, h1)
                    call ms_s97_moments_quad(m, ts(i), ts(i) + gaps(j), v2, a2, b2, h2)
                    err = max(err, abs(v1 - v2), abs(a1 - a2), abs(b1 - b2), abs(h1 - h2))
                end do
            end do
        end do
        print '(a,es10.2)', 'closed-form var, alpha, beta, ln H against quadrature, max error ', err
        call expect(err < 1.0e-12_dp, 'closed forms against quadrature')
    end subroutine check_quadrature

    subroutine check_ccd()
        type(ms_s97) :: m
        real(dp) :: p(ccd_ncore), v1, a1, b1, h1, v2, a2, b2, h2, err
        integer :: i

        m = strong()
        p = 0
        p(ccd_kr) = m%kf
        p(ccd_thr) = 0.05_dp
        p(ccd_sr) = m%sf
        p(ccd_kd) = m%ke
        p(ccd_thd) = 0.03_dp
        p(ccd_sd) = m%se
        p(ccd_alr) = 0
        p(ccd_alx) = 0
        p(ccd_sx) = m%ss
        p(ccd_rho1) = m%rse
        p(ccd_rho2) = m%ref
        p(ccd_rho3) = m%rsf
        err = 0
        do i = 1, 4
            call ms_s97_moments(m, 0.5_dp*i, 0.5_dp*i + 0.3_dp, v1, a1, b1, h1)
            call ms_ccd_moments(p, 0.5_dp*i, 0.5_dp*i + 0.3_dp, v2, a2, b2, h2)
            err = max(err, abs(v1 - v2), abs(a1 - a2), abs(b1 - b2), abs(h1 - h2))
        end do
        print '(a,es10.2)', 'CCD quadrature with alx = alr = 0 against the model 3 closed form, max error ', err
        call expect(err < 1.0e-10_dp, 'CCD nesting')
    end subroutine check_ccd

    subroutine check_deterministic()
        type(ms_s97) :: m
        real(dp) :: v, a, b, h

        m = ms_s97()
        m%sf = 0
        call ms_s97_moments(m, 0.5_dp, 0.8_dp, v, a, b, h)
        print '(a,3es10.2)', 'deterministic rates: alpha, beta, ln H = ', a, b, h
        call expect(abs(a) + abs(b) + abs(h) < 1.0e-15_dp, 'no corrections with deterministic rates')
    end subroutine check_deterministic

    ! Q dynamics: ln G(u, T) has deterministic volatility sigma_G(u), and r is
    ! Vasicek with the forward-rate volatility sf e^{-kf (s - u)}
    subroutine check_monte_carlo()
        type(ms_s97) :: m
        integer, parameter :: nstep = 400, npath = 200000
        real(dp), parameter :: t = 2.0_dp, tm = 3.0_dp, g0 = 100, strike = 100, r0 = 0.04_dp, mstar = 0.05_dp
        real(dp) :: r3(3, 3), l(3, 3), dt, u, a(3), z(3), dw(3), lg, intr, rr, disc, fut, fwd, var, alpha, beta, lnh, &
            lnh_t, vd, sumf, sumf2, sumw, sumw2, p0t, bb, cf, cw, sef, sew, va, aa, ba, ha
        integer :: ip, k, s

        m = strong()
        call random_seed_fixed()
        r3 = reshape([1.0_dp, m%rse, m%rsf, m%rse, 1.0_dp, m%ref, m%rsf, m%ref, 1.0_dp], [3, 3])
        l = chol3(r3)
        dt = t/nstep
        call ms_s97_moments(m, t, tm, var, alpha, beta, lnh)
        call ms_s97_moments(m, tm - t, tm - t, va, aa, ba, lnh_t)        ! H(t, T) = H(0, T - t)
        sumf = 0
        sumf2 = 0
        sumw = 0
        sumw2 = 0
        do ip = 1, npath/2
            do s = -1, 1, 2
                lg = 0
                vd = 0
                rr = r0
                intr = 0
                do k = 1, nstep
                    u = (k - 1)*dt
                    if (s == -1) then
                        call normals(z)
                        call stash(z, k)
                    else
                        z = -recall(k)
                    end if
                    dw = matmul(l, z)*sqrt(dt)
                    a = [m%ss, -m%se*bfun(m%ke, tm - u), m%sf*bfun(m%kf, tm - u)]
                    lg = lg + dot_product(a, dw)
                    vd = vd + dot_product(a, matmul(r3, a))*dt
                    intr = intr + rr*dt/2
                    rr = rr + m%kf*(mstar - rr)*dt + m%sf*dw(3)
                    intr = intr + rr*dt/2
                end do
                disc = exp(-intr)
                fut = g0*exp(lg - vd/2)
                fwd = fut*exp(lnh_t)
                cf = disc*max(fut - strike, 0.0_dp)
                cw = disc*max(fwd - strike, 0.0_dp)
                sumf = sumf + cf
                sumf2 = sumf2 + cf*cf
                sumw = sumw + cw
                sumw2 = sumw2 + cw*cw
            end do
        end do
        sumf = sumf/npath
        sumw = sumw/npath
        sef = sqrt((sumf2/npath - sumf**2)/npath)
        sew = sqrt((sumw2/npath - sumw**2)/npath)
        bb = bfun(m%kf, t)
        p0t = exp(-r0*bb - (mstar - m%sf**2/(2*m%kf**2))*(t - bb) - m%sf**2*bb**2/(4*m%kf))
        print '(a,f9.5,a,f9.5,a,f8.4,a)', 'Monte Carlo (sf = 0.05, rho_Sf = 0.5): alpha ', alpha, '  beta ', beta, &
            '  (H(0,T) = ', exp(lnh), ')'
        print '(a,3f9.4,a,f7.4)', '  futures call: MC, eq. 16, eq. 16 without alpha ', sumf, &
            ms_futures_option(qf_call, g0, strike, p0t, var, alpha), ms_futures_option(qf_call, g0, strike, p0t, var, &
            0.0_dp), '   se ', sef
        print '(a,2f9.4,a,f7.4)', '  forward call: MC, eq. 24                       ', sumw, &
            ms_forward_option(qf_call, g0*exp(lnh), strike, p0t, var, beta), '            se ', sew
        call expect(abs(sumf - ms_futures_option(qf_call, g0, strike, p0t, var, alpha)) < 4*sef, &
            'futures option against Monte Carlo')
        call expect(abs(sumf - ms_futures_option(qf_call, g0, strike, p0t, var, 0.0_dp)) > 4*sef, &
            'alpha matters at this rate volatility')
        call expect(abs(sumw - ms_forward_option(qf_call, g0*exp(lnh), strike, p0t, var, beta)) < 4*sew, &
            'forward option against Monte Carlo')
    end subroutine check_monte_carlo

    ! Their copper example: Schwartz (1997) Table 10 parameters, G(0, T) = 95,
    ! P(0, t) = e^{-0.05 t}. M1: Black with sS; M2: eq. 16; M3: Black with the
    ! instantaneous volatility of the futures at maturity T.
    subroutine check_tables()
        type(ms_s97) :: m
        real(dp), parameter :: mo = 1.0_dp/12, wk = 1.0_dp/48, strikes(3) = [80.0_dp, 95.0_dp, 110.0_dp]
        real(dp) :: ex(5), mat(5), paper(3, 3, 5), v, a, b, h, p0t, c(3), err
        integer :: i, j

        m = ms_s97()
        ex = [3*mo, 6*mo, 9*mo, 12*mo, 3*mo]
        mat = ex + 6*wk
        ! (strike, model M1/M2/M3, case): Tables 1-2, t = 3, 6, 9, 12 months, T = t + 6 weeks
        paper(:, :, 1) = reshape([15.34_dp, 4.97_dp, 0.92_dp, 15.08_dp, 4.21_dp, 0.52_dp, 15.00_dp, 3.91_dp, 0.39_dp], [3, 3])
        paper(:, :, 2) = reshape([16.19_dp, 6.94_dp, 2.33_dp, 15.42_dp, 5.53_dp, 1.29_dp, 15.14_dp, 4.89_dp, 0.89_dp], [3, 3])
        paper(:, :, 3) = reshape([16.99_dp, 8.39_dp, 3.59_dp, 15.70_dp, 6.37_dp, 1.92_dp, 15.24_dp, 5.49_dp, 1.29_dp], [3, 3])
        paper(:, :, 4) = reshape([17.70_dp, 9.56_dp, 4.70_dp, 15.92_dp, 6.99_dp, 2.45_dp, 15.34_dp, 5.98_dp, 1.67_dp], [3, 3])
        ! Table 3: t = 3 months, T = 3 months (no lag)
        mat(5) = 3*mo
        paper(:, :, 5) = reshape([15.34_dp, 4.97_dp, 0.92_dp, 15.19_dp, 4.57_dp, 0.69_dp, 15.08_dp, 4.20_dp, 0.51_dp], [3, 3])
        err = 0
        print '(a)', 'Miltersen-Schwartz Tables 1-3 (copper): t, T, strike, M1, M2, M3 (paper in brackets)'
        do j = 1, 5
            call ms_s97_moments(m, ex(j), mat(j), v, a, b, h)
            p0t = exp(-0.05_dp*ex(j))
            do i = 1, 3
                c(1) = black_price(qf_call, 95.0_dp, strikes(i), p0t, m%ss*sqrt(ex(j)))
                c(2) = ms_futures_option(qf_call, 95.0_dp, strikes(i), p0t, v, a)
                c(3) = black_price(qf_call, 95.0_dp, strikes(i), p0t, ms_s97_inst_vol(m, mat(j))*sqrt(ex(j)))
                print '(2f7.3,f6.0,3(f8.2," (",f5.2,")"))', ex(j), mat(j), strikes(i), c(1), paper(i, 1, j), c(2), &
                    paper(i, 2, j), c(3), paper(i, 3, j)
                err = max(err, maxval(abs(c - paper(i, :, j))))
            end do
        end do
        call more_table3(m, err)
        print '(a,f6.3)', '  largest difference from the paper ', err
        call expect(err < 0.0051_dp, 'Tables 1-3 to the cent')
    end subroutine check_tables

    ! Table 3's lagged cases: (3m, 3m + 3m), (6m, 6m + 6m), (12m, 12m + 12m)
    subroutine more_table3(m, err)
        type(ms_s97), intent(in) :: m
        real(dp), intent(inout) :: err
        real(dp), parameter :: mo = 1.0_dp/12, strikes(3) = [80.0_dp, 95.0_dp, 110.0_dp]
        real(dp) :: ex(3), mat(3), paper(3, 2, 3), v, a, b, h, p0t, c(2)
        integer :: i, j

        ex = [3*mo, 6*mo, 12*mo]
        mat = 2*ex
        paper(:, :, 1) = reshape([15.00_dp, 3.93_dp, 0.39_dp, 14.95_dp, 3.68_dp, 0.30_dp], [3, 2])
        paper(:, :, 2) = reshape([15.08_dp, 4.72_dp, 0.80_dp, 14.97_dp, 4.42_dp, 0.64_dp], [3, 2])
        paper(:, :, 3) = reshape([15.25_dp, 5.82_dp, 1.55_dp, 15.20_dp, 5.71_dp, 1.48_dp], [3, 2])
        do j = 1, 3
            call ms_s97_moments(m, ex(j), mat(j), v, a, b, h)
            p0t = exp(-0.05_dp*ex(j))
            do i = 1, 3
                c(1) = ms_futures_option(qf_call, 95.0_dp, strikes(i), p0t, v, a)
                c(2) = black_price(qf_call, 95.0_dp, strikes(i), p0t, ms_s97_inst_vol(m, mat(j))*sqrt(ex(j)))
                print '(2f7.3,f6.0,a,2(f8.2," (",f5.2,")"))', ex(j), mat(j), strikes(i), '                ', c(1), &
                    paper(i, 1, j), c(2), paper(i, 2, j)
                err = max(err, maxval(abs(c - paper(i, :, j))))
            end do
        end do
    end subroutine more_table3

    pure real(dp) function bfun(k, v)
        real(dp), intent(in) :: k, v
        bfun = (1 - exp(-k*v))/k
    end function bfun

    function chol3(a) result(l)
        real(dp), intent(in) :: a(3, 3)
        real(dp) :: l(3, 3)
        integer :: i, j

        l = 0
        do j = 1, 3
            l(j, j) = sqrt(a(j, j) - sum(l(j, 1:j - 1)**2))
            do i = j + 1, 3
                l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end function chol3

    subroutine stash(z, k)
        real(dp), intent(in) :: z(3)
        integer, intent(in) :: k
        real(dp) :: w(3)
        w = z
        call keep(w, k, .true.)
    end subroutine stash

    function recall(k) result(z)
        integer, intent(in) :: k
        real(dp) :: z(3)
        z = 0
        call keep(z, k, .false.)
    end function recall

    subroutine keep(z, k, store)
        real(dp), intent(inout) :: z(3)
        integer, intent(in) :: k
        logical, intent(in) :: store
        real(dp), save :: buf(3, 400)
        if (store) then
            buf(:, k) = z
        else
            z = buf(:, k)
        end if
    end subroutine keep

    subroutine random_seed_fixed()
        integer :: n
        integer, allocatable :: s(:)
        call random_seed(size=n)
        allocate(s(n))
        s = 19980301
        call random_seed(put=s)
    end subroutine random_seed_fixed

    subroutine normals(z)
        real(dp), intent(out) :: z(:)
        real(dp) :: u1, u2
        integer :: i
        do i = 1, size(z)
            call random_number(u1)
            call random_number(u2)
            z(i) = sqrt(-2*log(max(u1, 1.0e-300_dp)))*cos(6.283185307179586_dp*u2)
        end do
    end subroutine normals

end program test_ms_options

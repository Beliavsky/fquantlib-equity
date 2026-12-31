program test_schwartz97
    use qf_equity, only: dp
    use qf_kalman, only: kalman_update
    use qf_schwartz97
    implicit none
    logical :: pass

    pass = .true.
    call check_integrals()
    call check_schwartz_a()
    call check_gibson_schwartz()
    call check_model3_limit()
    call check_futures_mc()
    call check_transition_mc()
    call check_kalman_update()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_schwartz97: FAILED'
        error stop 1
    end if
    print '(a)', 'test_schwartz97: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what

        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    real(dp) function normal()
        real(dp), save :: spare
        logical, save :: have = .false.
        real(dp) :: u1, u2, r

        if (have) then
            normal = spare
            have = .false.
            return
        end if
        call random_number(u1)
        call random_number(u2)
        u1 = max(u1, 1.0e-300_dp)
        r = sqrt(-2*log(u1))
        normal = r*cos(6.283185307179586_dp*u2)
        spare = r*sin(6.283185307179586_dp*u2)
        have = .true.
    end function normal

    subroutine seed(k)
        integer, intent(in) :: k
        integer :: n
        integer, allocatable :: s(:)

        call random_seed(size=n)
        allocate(s(n))
        s = 104729*k + [(37*n, n = 1, size(s))]
        call random_seed(put=s)
    end subroutine seed

    ! B, J and I against composite Simpson quadrature, on both sides of the
    ! series/closed-form switch
    subroutine check_integrals()
        real(dp) :: ks(4) = [0.0004_dp, 0.03_dp, 0.8_dp, 4.0_dp], ts(3) = [0.02_dp, 1.5_dp, 6.0_dp]
        real(dp) :: k, l, t, h, v, sj, si, worst
        integer :: a, b, c, i, n

        worst = 0
        n = 2000
        do a = 1, 4
            do b = 1, 4
                do c = 1, 3
                    k = ks(a)
                    l = ks(b)
                    t = ts(c)
                    h = t/n
                    sj = 0
                    si = 0
                    do i = 0, n
                        v = i*h
                        sj = sj + simpson_w(i, n)*bb(k, v)
                        si = si + simpson_w(i, n)*bb(k, v)*bb(l, v)
                    end do
                    sj = sj*h/3
                    si = si*h/3
                    worst = max(worst, abs(s97_j(k, t) - sj)/sj, abs(s97_i(k, l, t) - si)/si, &
                        abs(s97_b(k, t) - bb(k, t))/bb(k, t))
                end do
            end do
        end do
        print '(a,es10.2)', 'B, J, I against Simpson quadrature: largest relative error', worst
        call expect(worst < 1.0e-9_dp, 'B, J, I integrals')
    end subroutine check_integrals

    real(dp) function simpson_w(i, n) result(w)
        integer, intent(in) :: i, n

        if (i == 0 .or. i == n) then
            w = 1
        else
            w = merge(4.0_dp, 2.0_dp, mod(i, 2) == 1)
        end if
    end function simpson_w

    real(dp) function bb(kk, vv)
        real(dp), intent(in) :: kk, vv

        bb = (1 - exp(-kk*vv))/kk
    end function bb

    ! Model 2 against Schwartz (1997) eq. (20):
    ! A(T) = (r - a^ + s2^2/(2k^2) - s1 s2 rho/k) T + s2^2 (1 - e^{-2kT})/(4k^3)
    !        + (a^ k + s1 s2 rho - s2^2/k) (1 - e^{-kT})/k^2
    subroutine check_schwartz_a()
        type(s97_params) :: p
        real(dp) :: tau, ah, a, lf, worst, x(2)
        integer :: i

        p%model = 2
        p%kappa = 1.876_dp
        p%alpha = 0.106_dp
        p%sigma1 = 0.393_dp
        p%sigma2 = 0.527_dp
        p%rho = 0.766_dp
        p%lambda = 0.198_dp
        p%rate = 0.06_dp
        allocate(p%me(1))
        p%me = 0.01_dp
        x = [log(20.0_dp), 0.08_dp]
        ah = p%alpha - p%lambda/p%kappa
        worst = 0
        do i = 1, 8
            tau = 0.05_dp*i**2
            a = (p%rate - ah + p%sigma2**2/(2*p%kappa**2) - p%sigma1*p%sigma2*p%rho/p%kappa)*tau &
                + p%sigma2**2*(1 - exp(-2*p%kappa*tau))/(4*p%kappa**3) &
                + (ah*p%kappa + p%sigma1*p%sigma2*p%rho - p%sigma2**2/p%kappa)*(1 - exp(-p%kappa*tau))/p%kappa**2
            lf = x(1) - x(2)*(1 - exp(-p%kappa*tau))/p%kappa + a
            worst = max(worst, abs(s97_log_futures(p, x, tau, 0.0_dp, 0.0_dp) - lf))
        end do
        print '(a,es10.2)', 'model 2 ln F against Schwartz A(T): largest error', worst
        call expect(worst < 1.0e-13_dp, 'model 2 against Schwartz A(T)')
    end subroutine check_schwartz_a

    ! Gibson and Schwartz (1990), Tables VI and VII: present value
    ! B = e^{-rT} F of a barrel delivered in 1-10 years and its hedge ratios
    ! dB/dS = B/S and dB/d delta = -B (1 - e^{-kappa T})/kappa, for their
    ! oil estimates (kappa 16.0747, alpha 0.1861, sigma2 1.1211, rho 0.32,
    ! sigma1 0.3534). Their drift of delta under Q is kappa (alpha - delta)
    ! - lambda sigma2 with lambda = -1.796, i.e. lambda_s97 = lambda sigma2 and
    ! alpha^ = 0.311. That gives Hilliard and Reis's (1998) Table 3, not
    ! theirs: their numerical PDE solutions match the closed form only with
    ! alpha^ near 0.127, found here by fitting.
    subroutine check_gibson_schwartz()
        real(dp), parameter :: s(3) = [29.65_dp, 13.94_dp, 19.05_dp], d(3) = [0.033_dp, -0.1371_dp, 0.655_dp], &
            r(3) = [0.116_dp, 0.069_dp, 0.088_dp]
        real(dp), parameter :: tab6(10, 3) = reshape([ &
            26.12_dp, 22.87_dp, 20.02_dp, 17.54_dp, 15.36_dp, 13.45_dp, 11.78_dp, 10.33_dp, 9.04_dp, 7.92_dp, &
            12.39_dp, 10.84_dp, 9.48_dp, 8.29_dp, 7.26_dp, 6.35_dp, 5.55_dp, 4.86_dp, 4.25_dp, 3.71_dp, &
            16.14_dp, 14.13_dp, 12.38_dp, 10.85_dp, 9.50_dp, 8.32_dp, 7.29_dp, 6.39_dp, 5.60_dp, 4.90_dp], [10, 3])
        real(dp), parameter :: ds7(10, 3) = reshape([ &
            0.881_dp, 0.772_dp, 0.676_dp, 0.592_dp, 0.518_dp, 0.453_dp, 0.396_dp, 0.347_dp, 0.304_dp, 0.266_dp, &
            0.887_dp, 0.776_dp, 0.678_dp, 0.594_dp, 0.520_dp, 0.454_dp, 0.398_dp, 0.348_dp, 0.304_dp, 0.266_dp, &
            0.847_dp, 0.740_dp, 0.647_dp, 0.567_dp, 0.497_dp, 0.435_dp, 0.382_dp, 0.334_dp, 0.293_dp, 0.256_dp], [10, 3])
        real(dp), parameter :: dd7(10, 3) = reshape([ &
            -1.626_dp, -1.423_dp, -1.247_dp, -1.092_dp, -0.953_dp, -0.834_dp, -0.730_dp, -0.638_dp, -0.560_dp, -0.490_dp, &
            -0.766_dp, -0.668_dp, -0.586_dp, -0.513_dp, -0.447_dp, -0.391_dp, -0.343_dp, -0.300_dp, -0.264_dp, -0.231_dp, &
            -1.003_dp, -0.877_dp, -0.767_dp, -0.672_dp, -0.588_dp, -0.516_dp, -0.452_dp, -0.396_dp, -0.347_dp, -0.304_dp], &
            [10, 3])
        type(s97_params) :: p
        real(dp) :: lo, hi, m1, m2, ah, err6, errs, errd, b, bstated(3)
        integer :: it, i, j

        p%model = 2
        p%kappa = 16.0747_dp
        p%alpha = 0.1861_dp
        p%sigma1 = 0.3534_dp
        p%sigma2 = 1.1211_dp
        p%rho = 0.32_dp
        ! the stated lambda: alpha^ = alpha - lambda sigma2/kappa
        p%lambda = -1.796_dp*p%sigma2
        do j = 1, 3
            bstated(j) = gs_pv(p, s(j), d(j), r(j), 1)
        end do
        print '(a,f7.4,a,3f7.2,a)', 'Gibson-Schwartz Table VI with the stated lambda (alpha^', &
            p%alpha - p%lambda/p%kappa, '): one year', bstated, ' (paper 26.12 12.39 16.14)'
        call expect(abs(bstated(1) - 21.98_dp) < 0.005_dp, 'stated lambda gives Hilliard-Reis Table 3')
        ! golden-section fit of alpha^ to the 30 entries of Table VI
        lo = 0.05_dp
        hi = 0.25_dp
        do it = 1, 80
            m1 = hi - 0.618034_dp*(hi - lo)
            m2 = lo + 0.618034_dp*(hi - lo)
            if (gs_sse(p, m1, s, d, r, tab6) < gs_sse(p, m2, s, d, r, tab6)) then
                hi = m2
            else
                lo = m1
            end if
        end do
        ah = (lo + hi)/2
        p%lambda = (p%alpha - ah)*p%kappa
        err6 = 0
        errs = 0
        errd = 0
        print '(a,f7.4,a)', 'Table VI with alpha^ fitted (', ah, '): B, paper; Table VII dB/dS, dB/d delta, paper'
        do i = 1, 10
            write(*, '(i4)', advance='no') i
            do j = 1, 3
                b = gs_pv(p, s(j), d(j), r(j), i)
                err6 = max(err6, abs(b - tab6(i, j)))
                errs = max(errs, abs(b/s(j) - ds7(i, j)))
                errd = max(errd, abs(-b*s97_b(p%kappa, real(i, dp)) - dd7(i, j)))
                write(*, '(2f7.2,2f7.3,2f8.3)', advance='no') b, tab6(i, j), b/s(j), ds7(i, j), &
                    -b*s97_b(p%kappa, real(i, dp)), dd7(i, j)
            end do
            write(*, *)
        end do
        print '(a,f6.3,a,f6.3,a,f6.3)', '  largest differences: B ', err6, ', dB/dS ', errs, ', dB/d delta ', errd
        call expect(ah > 0.12_dp .and. ah < 0.135_dp, 'Table VI alpha^')
        call expect(err6 < 0.05_dp, 'Gibson-Schwartz Table VI')
        call expect(errs < 0.006_dp .and. errd < 0.01_dp, 'Gibson-Schwartz Table VII')
    end subroutine check_gibson_schwartz

    ! present value of a barrel delivered in t years (Gibson-Schwartz Table VI)
    real(dp) function gs_pv(q, s, d, r, t) result(pv)
        type(s97_params), intent(in) :: q
        real(dp), intent(in) :: s, d, r
        integer, intent(in) :: t
        type(s97_params) :: qq
        qq = q
        qq%rate = r
        pv = exp(-r*t + s97_log_futures(qq, [log(s), d], real(t, dp), 0.0_dp, 0.0_dp))
    end function gs_pv

    real(dp) function gs_sse(p, a, s, d, r, tab) result(sse)
        type(s97_params), intent(in) :: p
        real(dp), intent(in) :: a, s(3), d(3), r(3), tab(10, 3)
        type(s97_params) :: q
        integer :: i, j
        q = p
        q%lambda = (q%alpha - a)*q%kappa
        sse = 0
        do j = 1, 3
            do i = 1, 10
                sse = sse + (gs_pv(q, s(j), d(j), r(j), i) - tab(i, j))**2
            end do
        end do
    end function gs_sse

    ! model 3 with sigma3 = 0 and r = m* = rate is model 2
    subroutine check_model3_limit()
        type(s97_params) :: p2, p3
        real(dp) :: worst, x(2), tau
        integer :: i

        p2%model = 2
        p2%rate = 0.045_dp
        allocate(p2%me(1))
        p2%me = 0.01_dp
        p3 = p2
        p3%model = 3
        p3%sigma3 = 0
        p3%m_r = p2%rate
        p3%a_r = 0.3_dp
        p3%rho13 = 0.2_dp
        p3%rho23 = -0.3_dp
        x = [log(70.0_dp), 0.03_dp]
        worst = 0
        do i = 1, 10
            tau = 0.2_dp*i
            worst = max(worst, abs(s97_log_futures(p2, x, tau, 0.0_dp, 0.0_dp) &
                - s97_log_futures(p3, x, tau, 0.0_dp, p2%rate)))
        end do
        print '(a,es10.2)', 'model 3 with sigma3 = 0 against model 2: largest difference', worst
        call expect(worst < 1.0e-13_dp, 'model 3 limit')
    end subroutine check_model3_limit

    ! F = E^Q[S_T] by Euler Monte Carlo (trapezoid integrals of delta and r),
    ! models 1 and 3, T = 1.25
    subroutine check_futures_mc()
        type(s97_params) :: p1, p3
        integer, parameter :: npath = 100000, nstep = 500
        real(dp), parameter :: tmat = 1.25_dp
        real(dp) :: dt, x, d, r, xn, dn, rn, z1, z2, z3, w1, w2, w3, s, s2, mean, se, f, zs, l13, l23, l33
        integer :: i, j
        real(dp) :: xs(2)

        call seed(1)
        dt = tmat/nstep
        ! model 1 under Q: dX = kappa (alpha* - X) dt + sigma dz
        p1%model = 1
        p1%kappa = 0.6_dp
        p1%alpha = log(25.0_dp)
        p1%sigma1 = 0.35_dp
        p1%lambda = 0.1_dp
        allocate(p1%me(1))
        p1%me = 0.01_dp
        s = 0
        s2 = 0
        do i = 1, npath
            x = log(22.0_dp)
            do j = 1, nstep
                x = x + p1%kappa*(p1%alpha - p1%lambda/p1%kappa - x)*dt + p1%sigma1*sqrt(dt)*normal()
            end do
            s = s + exp(x)
            s2 = s2 + exp(2*x)
        end do
        mean = s/npath
        se = sqrt((s2/npath - mean**2)/npath)
        xs(1) = log(22.0_dp)
        f = exp(s97_log_futures(p1, xs(1:1), tmat, 0.0_dp, 0.0_dp))
        zs = (mean - f)/se
        print '(a,2f10.5,a,f7.2)', 'model 1 E^Q[S_T], F:', mean, f, '  z', zs
        call expect(abs(zs) < 4, 'model 1 futures by Monte Carlo')

        ! model 3 under Q: dX = (r - delta - s1^2/2) dt + s1 dz1,
        ! d delta = kappa (alpha^ - delta) dt + s2 dz2, dr = a (m* - r) dt + s3 dz3
        p3%model = 3
        p3%kappa = 1.5_dp
        p3%alpha = 0.08_dp
        p3%sigma1 = 0.4_dp
        p3%sigma2 = 0.5_dp
        p3%rho = 0.7_dp
        p3%lambda = 0.1_dp
        p3%a_r = 0.4_dp
        p3%m_r = 0.05_dp
        p3%sigma3 = 0.03_dp
        p3%rho13 = 0.3_dp
        p3%rho23 = 0.4_dp
        allocate(p3%me(1))
        p3%me = 0.01_dp
        ! Cholesky of the 3x3 correlation (1, rho, rho13; rho, 1, rho23; rho13, rho23, 1)
        l13 = p3%rho13
        l23 = (p3%rho23 - p3%rho*p3%rho13)/sqrt(1 - p3%rho**2)
        l33 = sqrt(1 - l13**2 - l23**2)
        s = 0
        s2 = 0
        do i = 1, npath
            x = log(60.0_dp)
            d = 0.02_dp
            r = 0.035_dp
            do j = 1, nstep
                z1 = normal()
                z2 = normal()
                z3 = normal()
                w1 = z1
                w2 = p3%rho*z1 + sqrt(1 - p3%rho**2)*z2
                w3 = l13*z1 + l23*z2 + l33*z3
                dn = d + p3%kappa*(p3%alpha - p3%lambda/p3%kappa - d)*dt + p3%sigma2*sqrt(dt)*w2
                rn = r + p3%a_r*(p3%m_r - r)*dt + p3%sigma3*sqrt(dt)*w3
                xn = x + (0.5_dp*(r + rn) - 0.5_dp*(d + dn) - p3%sigma1**2/2)*dt + p3%sigma1*sqrt(dt)*w1
                x = xn
                d = dn
                r = rn
            end do
            s = s + exp(x)
            s2 = s2 + exp(2*x)
        end do
        mean = s/npath
        se = sqrt((s2/npath - mean**2)/npath)
        f = exp(s97_log_futures(p3, [log(60.0_dp), 0.02_dp], tmat, 0.0_dp, 0.035_dp))
        zs = (mean - f)/se
        print '(a,2f10.5,a,f7.2)', 'model 3 E^Q[S_T], F:', mean, f, '  z', zs
        call expect(abs(zs) < 4, 'model 3 futures by Monte Carlo')
    end subroutine check_futures_mc

    ! model 2's one-week transition mean and covariance against fine Euler
    subroutine check_transition_mc()
        type(s97_params) :: p
        integer, parameter :: npath = 200000, nstep = 200
        real(dp), parameter :: dt = 1.0_dp/52
        real(dp) :: c(2), t(2, 2), q(2, 2), x0(2), x(2), dn, h, z1, z2, m(2), cv(2, 2), mean(2), ex(2), &
            zmax, se
        integer :: i, j, a, b

        call seed(2)
        p%model = 2
        p%mu = 0.15_dp
        p%kappa = 2.0_dp
        p%alpha = 0.1_dp
        p%sigma1 = 0.4_dp
        p%sigma2 = 0.6_dp
        p%rho = 0.8_dp
        allocate(p%me(1))
        p%me = 0.01_dp
        x0 = [log(50.0_dp), 0.3_dp]
        call s97_transition(p, dt, c, t, q)
        ex = c + matmul(t, x0)
        h = dt/nstep
        m = 0
        cv = 0
        do i = 1, npath
            x = x0
            do j = 1, nstep
                z1 = normal()
                z2 = p%rho*z1 + sqrt(1 - p%rho**2)*normal()
                dn = x(2) + p%kappa*(p%alpha - x(2))*h + p%sigma2*sqrt(h)*z2
                x(1) = x(1) + (p%mu - 0.5_dp*(x(2) + dn) - p%sigma1**2/2)*h + p%sigma1*sqrt(h)*z1
                x(2) = dn
            end do
            x = x - ex
            m = m + x
            do a = 1, 2
                do b = 1, 2
                    cv(a, b) = cv(a, b) + x(a)*x(b)
                end do
            end do
        end do
        mean = m/npath
        cv = cv/npath
        zmax = 0
        do a = 1, 2
            zmax = max(zmax, abs(mean(a))/sqrt(q(a, a)/npath))
            do b = 1, 2
                se = sqrt((q(a, a)*q(b, b) + q(a, b)**2)/npath)
                zmax = max(zmax, abs(cv(a, b) - q(a, b))/se)
            end do
        end do
        print '(a,f7.2)', 'model 2 weekly transition mean and covariance against Euler: largest |z|', zmax
        call expect(zmax < 4, 'model 2 transition')
    end subroutine check_transition_mc

    ! sequential update (diagonal noise) against the matrix formulas
    subroutine check_kalman_update()
        real(dp) :: a(2), p(2, 2), y(3), d(3), z(3, 2), h(3), ll, f(3, 3), fi(3, 3), v(3), k(2, 3), &
            a2(2), p2(2, 2), det, err
        integer :: nobs

        a = [0.3_dp, -0.2_dp]
        p = reshape([0.5_dp, 0.1_dp, 0.1_dp, 0.2_dp], [2, 2])
        y = [0.4_dp, 0.1_dp, -0.3_dp]
        d = [0.05_dp, 0.0_dp, -0.1_dp]
        z = reshape([1.0_dp, 1.0_dp, 1.0_dp, -0.2_dp, -0.6_dp, -1.1_dp], [3, 2])
        h = [0.01_dp, 0.02_dp, 0.015_dp]
        f = matmul(z, matmul(p, transpose(z)))
        f(1, 1) = f(1, 1) + h(1)
        f(2, 2) = f(2, 2) + h(2)
        f(3, 3) = f(3, 3) + h(3)
        call inv3(f, fi, det)
        v = y - d - matmul(z, a)
        k = matmul(matmul(p, transpose(z)), fi)
        a2 = a + matmul(k, v)
        p2 = p - matmul(k, matmul(z, p))
        call kalman_update(a, p, y, d, z, h, ll, nobs)
        err = max(maxval(abs(a - a2)), maxval(abs(p - p2)), &
            abs(ll - (-0.5_dp*(3*log(6.283185307179586_dp) + log(det) + dot_product(v, matmul(fi, v))))))
        print '(a,es10.2)', 'sequential Kalman update against matrix form: largest difference', err
        call expect(err < 1.0e-12_dp .and. nobs == 3, 'Kalman update')
    end subroutine check_kalman_update

    subroutine inv3(m, mi, det)
        real(dp), intent(in) :: m(3, 3)
        real(dp), intent(out) :: mi(3, 3), det

        det = m(1,1)*(m(2,2)*m(3,3) - m(2,3)*m(3,2)) - m(1,2)*(m(2,1)*m(3,3) - m(2,3)*m(3,1)) &
            + m(1,3)*(m(2,1)*m(3,2) - m(2,2)*m(3,1))
        mi(1,1) = m(2,2)*m(3,3) - m(2,3)*m(3,2)
        mi(1,2) = m(1,3)*m(3,2) - m(1,2)*m(3,3)
        mi(1,3) = m(1,2)*m(2,3) - m(1,3)*m(2,2)
        mi(2,1) = m(2,3)*m(3,1) - m(2,1)*m(3,3)
        mi(2,2) = m(1,1)*m(3,3) - m(1,3)*m(3,1)
        mi(2,3) = m(1,3)*m(2,1) - m(1,1)*m(2,3)
        mi(3,1) = m(2,1)*m(3,2) - m(2,2)*m(3,1)
        mi(3,2) = m(1,2)*m(3,1) - m(1,1)*m(3,2)
        mi(3,3) = m(1,1)*m(2,2) - m(1,2)*m(2,1)
        mi = mi/det
    end subroutine inv3

    ! simulate a weekly model 2 panel with one seasonal harmonic, fit it
    subroutine check_recovery()
        type(s97_params) :: truth, st(1)
        type(s97_panel) :: pn
        type(s97_result) :: res
        integer, parameter :: n = 1500, m = 5
        real(dp) :: c(2), t(2, 2), q(2, 2), x(2), l11, l21, l22, e1, e2, zmax, zk
        integer :: i, j, k, np
        logical, allocatable :: free(:)

        call seed(3)
        truth%model = 2
        truth%nharm = 1
        truth%mu = 0.12_dp
        truth%kappa = 1.5_dp
        truth%alpha = 0.08_dp
        truth%sigma1 = 0.35_dp
        truth%sigma2 = 0.45_dp
        truth%rho = 0.75_dp
        truth%lambda = 0.05_dp
        truth%rate = 0.04_dp
        truth%seas(1:2) = [0.06_dp, -0.03_dp]
        allocate(truth%me(m))
        truth%me = [0.02_dp, 0.006_dp, 0.003_dp, 0.005_dp, 0.008_dp]
        pn%n = n
        pn%m = m
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, m), pn%tdel(n, m), pn%y(n, m))
        pn%date = '2000-01-01'
        pn%r = truth%rate
        x = [log(30.0_dp), 0.05_dp]
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)/52.0_dp
            if (i > 1) then
                call s97_transition(truth, 1.0_dp/52, c, t, q)
                l11 = sqrt(q(1, 1))
                l21 = q(2, 1)/l11
                l22 = sqrt(q(2, 2) - l21**2)
                e1 = normal()
                e2 = normal()
                x = c + matmul(t, x) + [l11*e1, l21*e1 + l22*e2]
            end if
            do j = 1, m
                ! monthly contracts: the nearby rolls every 4 or 5 weeks
                pn%tau(i, j) = (2*j - 1)/12.0_dp - modulo(pn%t(i), 1.0_dp/12) + 0.01_dp
                pn%tdel(i, j) = pn%t(i) + pn%tau(i, j) + 0.02_dp
                pn%y(i, j) = s97_log_futures(truth, x, pn%tau(i, j), pn%tdel(i, j), 0.0_dp) + truth%me(j)*normal()
            end do
        end do
        st(1) = truth
        st(1)%kappa = 0.8_dp
        st(1)%sigma1 = 0.3_dp
        st(1)%sigma2 = 0.3_dp
        st(1)%rho = 0.5_dp
        st(1)%mu = 0.05_dp
        st(1)%lambda = 0
        st(1)%seas = 0
        st(1)%me = 0.01_dp
        np = s97_size(2, 1, m)
        allocate(free(np))
        free = .true.
        call s97_fit(pn, st, free, res)
        zmax = 0
        print '(a,i0,a,l1)', 'model 2 recovery from 1500 simulated weeks: iterations ', res%iterations, &
            ', converged ', res%converged
        do k = 1, np
            zk = (res%value(k) - s97_vector_k(truth, k))/res%se(k)
            zmax = max(zmax, abs(zk))
            print '(4x,a8,3f11.5,f7.2)', res%names(k), s97_vector_k(truth, k), res%value(k), res%se(k), zk
        end do
        print '(a,f6.2)', '    largest |estimate - truth|/se', zmax
        call expect(zmax < 4 .and. res%converged, 'model 2 recovery')
    end subroutine check_recovery

    real(dp) function s97_vector_k(p, k)
        type(s97_params), intent(in) :: p
        integer, intent(in) :: k
        real(dp), allocatable :: v(:)

        v = s97_vector(p)
        s97_vector_k = v(k)
    end function s97_vector_k
end program test_schwartz97

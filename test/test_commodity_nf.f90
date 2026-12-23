program test_commodity_nf
    use qf_equity, only: dp
    use qf_schwartz97
    use qf_commodity_nf
    implicit none
    logical :: pass

    pass = .true.
    call check_schwartz_equivalence()
    call check_futures_mc()
    call check_monthly_seasonal()
    call check_recovery()
    call check_seasonal_factor_mc()
    call check_seasonal_factor_recovery()
    call check_vint()
    call check_seasonal_vol_mc()
    call check_seasonal_vol_recovery()
    if (.not. pass) then
        print '(a)', 'test_commodity_nf: FAILED'
        error stop 1
    end if
    print '(a)', 'test_commodity_nf: all passed'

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
        s = 7919*k + [(53*n, n = 1, size(s))]
        call random_seed(put=s)
    end subroutine seed

    ! Two factors are Schwartz's model 2: xi = X - (delta - alpha)/kappa,
    ! chi = (delta - alpha)/kappa. Futures and the weekly transition agree.
    subroutine check_schwartz_equivalence()
        type(s97_params) :: s
        type(cnf_params) :: c
        real(dp) :: k, xs(2), xc(2), tau, worst, cs(2), ts(2, 2), qs(2, 2), cc(2), tc(2, 2), qc(2, 2), &
            m(2, 2), off(2), mean_s(2), cov_s(2, 2), werr
        integer :: i

        s%model = 2
        s%mu = 0.15_dp
        s%kappa = 1.4_dp
        s%alpha = 0.09_dp
        s%sigma1 = 0.38_dp
        s%sigma2 = 0.5_dp
        s%rho = 0.8_dp
        s%lambda = 0.2_dp
        s%rate = 0.04_dp
        allocate(s%me(1))
        s%me = 0.01_dp
        k = s%kappa
        c = cnf_init(2, 1, cnf_season_none, 0)
        c%kappa(2) = k
        c%sigma(1) = sqrt(s%sigma1**2 + s%sigma2**2/k**2 - 2*s%rho*s%sigma1*s%sigma2/k)
        c%sigma(2) = s%sigma2/k
        c%corr(1, 2) = (s%rho*s%sigma1*s%sigma2/k - s%sigma2**2/k**2)/(c%sigma(1)*c%sigma(2))
        c%corr(2, 1) = c%corr(1, 2)
        c%mu = s%mu - s%alpha - s%sigma1**2/2
        c%lambda(1) = s%mu - s%rate - s%lambda/k
        c%lambda(2) = s%lambda/k
        xs = [log(75.0_dp), 0.12_dp]
        m = reshape([1.0_dp, 0.0_dp, -1/k, 1/k], [2, 2])
        off = [s%alpha/k, -s%alpha/k]
        xc = matmul(m, xs) + off
        worst = 0
        do i = 1, 12
            tau = 0.15_dp*i
            worst = max(worst, abs(s97_log_futures(s, xs, tau, 0.0_dp, 0.0_dp) - cnf_log_futures(c, xc, tau, 0.0_dp)))
        end do
        call s97_transition(s, 1.0_dp/52, cs, ts, qs)
        call cnf_transition(c, 1.0_dp/52, cc, tc, qc)
        mean_s = matmul(m, cs + matmul(ts, xs)) + off
        cov_s = matmul(m, matmul(qs, transpose(m)))
        werr = max(maxval(abs(mean_s - (cc + matmul(tc, xc)))), maxval(abs(cov_s - qc))/maxval(abs(qc)))
        print '(a,2es10.2)', 'two factors against Schwartz model 2: ln F, transition', worst, werr
        call expect(worst < 1.0e-12_dp .and. werr < 1.0e-12_dp, 'Schwartz model 2 equivalence')
    end subroutine check_schwartz_equivalence

    ! three correlated factors: F = E^Q[S_T] by Euler Monte Carlo
    subroutine check_futures_mc()
        type(cnf_params) :: c
        integer, parameter :: npath = 100000, nstep = 400
        real(dp), parameter :: tmat = 1.5_dp
        real(dp) :: dt, x(3), x0(3), z(3), w(3), l(3, 3), s, s2, mean, se, f, zs
        integer :: i, j, a

        call seed(1)
        c = cnf_init(3, 1, cnf_season_none, 0)
        c%mu = 0.02_dp
        c%lambda(1:3) = [0.03_dp, -0.04_dp, 0.08_dp]
        c%sigma(1:3) = [0.25_dp, 0.3_dp, 0.5_dp]
        c%kappa(1:3) = [0.0_dp, 0.7_dp, 4.0_dp]
        c%corr(1, 2:3) = [-0.3_dp, 0.25_dp]
        c%corr(2, 3) = -0.45_dp
        c%corr(2:3, 1) = c%corr(1, 2:3)
        c%corr(3, 2) = c%corr(2, 3)
        l = 0
        l(1, 1) = 1
        l(2, 1) = c%corr(2, 1)
        l(2, 2) = sqrt(1 - l(2, 1)**2)
        l(3, 1) = c%corr(3, 1)
        l(3, 2) = (c%corr(3, 2) - l(3, 1)*l(2, 1))/l(2, 2)
        l(3, 3) = sqrt(1 - l(3, 1)**2 - l(3, 2)**2)
        x0 = [log(40.0_dp), 0.1_dp, -0.05_dp]
        dt = tmat/nstep
        s = 0
        s2 = 0
        do i = 1, npath
            x = x0
            do j = 1, nstep
                do a = 1, 3
                    z(a) = normal()
                end do
                w = matmul(l, z)
                x = x + (-c%kappa(1:3)*x - c%lambda(1:3))*dt + c%sigma(1:3)*sqrt(dt)*w
                x(1) = x(1) + c%mu*dt
            end do
            s = s + exp(sum(x))
            s2 = s2 + exp(2*sum(x))
        end do
        mean = s/npath
        se = sqrt((s2/npath - mean**2)/npath)
        f = exp(cnf_log_futures(c, x0, tmat, 0.0_dp))
        zs = (mean - f)/se
        print '(a,2f10.5,a,f7.2)', 'three factors E^Q[S_T], F:', mean, f, '  z', zs
        call expect(abs(zs) < 4, 'three-factor futures by Monte Carlo')
    end subroutine check_futures_mc

    ! corn-like delivery months: values sum to zero over the present months,
    ! absent months are 0, and the vector round-trips
    subroutine check_monthly_seasonal()
        type(cnf_params) :: c, c2
        logical :: mo(12)
        real(dp) :: s(12), err
        real(dp), allocatable :: v(:)

        mo = .false.
        mo([3, 5, 7, 9, 12]) = .true.
        c = cnf_init(2, 3, cnf_season_monthly, 0, mo)
        v = cnf_vector(c)
        v(3*2 + 2:3*2 + 5) = [0.05_dp, -0.02_dp, 0.03_dp, 0.01_dp]
        c2 = cnf_from_vector(c, v)
        s = cnf_month_values(c2)
        err = abs(sum(s)) + abs(s(12) + 0.07_dp) + sum(abs(s), mask=.not. mo) + maxval(abs(cnf_vector(c2) - v))
        print '(a,i0,a,es10.2)', 'monthly seasonal over 5 delivery months: ', size(v) - 3*2 - 1 - 3, &
            ' free values, error', err
        call expect(err < 1.0e-15_dp .and. size(v) == 3*2 + 1 + 4 + 3, 'monthly seasonal')
    end subroutine check_monthly_seasonal

    ! simulate three factors with a monthly seasonal, 1500 weeks, 8 tenors; fit
    subroutine check_recovery()
        type(cnf_params) :: truth, st(1)
        type(s97_panel) :: pn
        type(cnf_result) :: res
        integer, parameter :: n = 1500, m = 8
        real(dp) :: c(3), t(3, 3), q(3, 3), x(3), l(3, 3), e(3), zmax, zk
        real(dp), allocatable :: tv(:)
        integer :: i, j, k, a
        logical :: use(m)

        call seed(2)
        truth = cnf_init(3, m, cnf_season_monthly, 0)
        truth%mu = 0.03_dp
        truth%lambda(1:3) = [0.02_dp, -0.05_dp, 0.1_dp]
        truth%sigma(1:3) = [0.25_dp, 0.35_dp, 0.6_dp]
        truth%kappa(1:3) = [0.0_dp, 0.8_dp, 6.0_dp]
        truth%corr(1, 2:3) = [-0.3_dp, 0.2_dp]
        truth%corr(2, 3) = -0.5_dp
        truth%corr(2:3, 1) = truth%corr(1, 2:3)
        truth%corr(3, 2) = truth%corr(2, 3)
        tv = cnf_vector(truth)
        tv(13:23) = [0.08_dp, 0.06_dp, 0.02_dp, -0.03_dp, -0.05_dp, -0.06_dp, -0.04_dp, -0.03_dp, -0.02_dp, &
            0.0_dp, 0.03_dp]
        truth = cnf_from_vector(truth, tv)
        truth%me = [0.01_dp, 0.004_dp, 0.002_dp, 0.003_dp, 0.002_dp, 0.004_dp, 0.005_dp, 0.007_dp]
        tv = cnf_vector(truth)
        pn%n = n
        pn%m = m
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, m), pn%tdel(n, m), pn%y(n, m))
        pn%date = '2000-01-01'
        pn%r = 0.03_dp
        x = [log(30.0_dp), 0.0_dp, 0.0_dp]
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)/52.0_dp
            if (i > 1) then
                call cnf_transition(truth, 1.0_dp/52, c, t, q)
                call chol3(q, l)
                do a = 1, 3
                    e(a) = normal()
                end do
                x = c + matmul(t, x) + matmul(l, e)
            end if
            do j = 1, m
                pn%tau(i, j) = (j + 0.5_dp)/12 - modulo(pn%t(i), 1.0_dp/12)
                pn%tdel(i, j) = pn%t(i) + pn%tau(i, j) + 0.03_dp
                pn%y(i, j) = cnf_log_futures(truth, x, pn%tau(i, j), pn%tdel(i, j)) + truth%me(j)*normal()
            end do
        end do
        st(1) = truth
        st(1)%mu = 0
        st(1)%lambda = 0
        st(1)%sigma(1:3) = [0.3_dp, 0.3_dp, 0.3_dp]
        st(1)%kappa(1:3) = [0.0_dp, 0.5_dp, 3.0_dp]
        st(1)%corr = 0
        do i = 1, 3
            st(1)%corr(i, i) = 1
        end do
        st(1)%seas = 0
        st(1)%me = 0.01_dp
        use = .true.
        call cnf_fit(pn, st, use, res)
        zmax = 0
        print '(a,i0,a,l1)', 'three factors + monthly seasonal, recovery from 1500 simulated weeks: iterations ', &
            res%iterations, ', converged ', res%converged
        do k = 1, size(res%value)
            zk = (res%value(k) - tv(k))/res%se(k)
            zmax = max(zmax, abs(zk))
            print '(4x,a8,3f11.5,f7.2)', res%names(k), tv(k), res%value(k), res%se(k), zk
        end do
        print '(a,f6.2)', '    largest |estimate - truth|/se', zmax
        call expect(zmax < 4 .and. res%converged, 'three-factor recovery')
    end subroutine check_recovery

    ! one factor plus the stochastic seasonal: F = E^Q[S_T] by Euler Monte Carlo
    subroutine check_seasonal_factor_mc()
        type(cnf_params) :: c
        integer, parameter :: npath = 100000, nstep = 300
        real(dp), parameter :: tmat = 0.8_dp, tdel = 2020.875_dp
        real(dp) :: dt, x, yc, ys, s, s2, mean, se, f, zs, cw, sw, x0(3)
        integer :: i, j

        call seed(3)
        c = cnf_init(1, 1, cnf_season_none, 0)
        c%mu = 0.01_dp
        c%lambda(1) = 0.04_dp
        c%sigma(1) = 0.3_dp
        c%sseas = .true.
        c%kappa_s = 0.7_dp
        c%sigma_s = 0.15_dp
        x0 = [log(3.0_dp), 0.06_dp, -0.03_dp]
        cw = cos(6.283185307179586_dp*tdel)
        sw = sin(6.283185307179586_dp*tdel)
        dt = tmat/nstep
        s = 0
        s2 = 0
        do i = 1, npath
            x = x0(1)
            yc = x0(2)
            ys = x0(3)
            do j = 1, nstep
                x = x + (c%mu - c%lambda(1))*dt + c%sigma(1)*sqrt(dt)*normal()
                yc = yc - c%kappa_s*yc*dt + c%sigma_s*sqrt(dt)*normal()
                ys = ys - c%kappa_s*ys*dt + c%sigma_s*sqrt(dt)*normal()
            end do
            f = exp(x + yc*cw + ys*sw)
            s = s + f
            s2 = s2 + f*f
        end do
        mean = s/npath
        se = sqrt((s2/npath - mean**2)/npath)
        f = exp(cnf_log_futures(c, x0, tmat, tdel))
        zs = (mean - f)/se
        print '(a,2f10.6,a,f7.2)', 'stochastic seasonal E^Q[S_T], F:', mean, f, '  z', zs
        call expect(abs(zs) < 4, 'stochastic seasonal futures by Monte Carlo')
    end subroutine check_seasonal_factor_mc

    ! two factors, monthly seasonal and stochastic seasonal: 12 monthly
    ! contracts, 1500 simulated weeks
    subroutine check_seasonal_factor_recovery()
        type(cnf_params) :: truth, st(1)
        type(s97_panel) :: pn
        type(cnf_result) :: res
        integer, parameter :: n = 1500, m = 12
        real(dp) :: c(4), t(4, 4), q(4, 4), x(4), l(4, 4), e(4), zmax, zk
        real(dp), allocatable :: tv(:)
        integer :: i, j, k, a
        logical :: use(m)

        call seed(4)
        truth = cnf_init(2, m, cnf_season_monthly, 0)
        truth%sseas = .true.
        truth%mu = 0.0_dp
        truth%lambda(1:2) = [0.03_dp, -0.1_dp]
        truth%sigma(1:2) = [0.2_dp, 0.5_dp]
        truth%kappa(2) = 1.3_dp
        truth%corr(1, 2) = -0.25_dp
        truth%corr(2, 1) = -0.25_dp
        truth%kappa_s = 0.4_dp
        truth%sigma_s = 0.08_dp
        tv = cnf_vector(truth)
        tv(10:20) = [0.11_dp, 0.08_dp, 0.02_dp, -0.05_dp, -0.06_dp, -0.05_dp, -0.04_dp, -0.04_dp, -0.04_dp, &
            -0.03_dp, 0.02_dp]
        truth = cnf_from_vector(truth, tv)
        truth%me = 0.004_dp + 0.001_dp*[(modulo(j, 4), j = 1, m)]
        tv = cnf_vector(truth)
        pn%n = n
        pn%m = m
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, m), pn%tdel(n, m), pn%y(n, m))
        pn%date = '2000-01-01'
        pn%r = 0.03_dp
        x = [log(3.0_dp), 0.0_dp, 0.0_dp, 0.0_dp]
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)/52.0_dp
            if (i > 1) then
                call cnf_transition(truth, 1.0_dp/52, c, t, q)
                call chol4(q, l)
                do a = 1, 4
                    e(a) = normal()
                end do
                x = c + matmul(t, x) + matmul(l, e)
            end if
            do j = 1, m
                pn%tau(i, j) = (j + 0.5_dp)/12 - modulo(pn%t(i), 1.0_dp/12)
                pn%tdel(i, j) = pn%t(i) + pn%tau(i, j) + 0.03_dp
                pn%y(i, j) = cnf_log_futures(truth, x, pn%tau(i, j), pn%tdel(i, j)) + truth%me(j)*normal()
            end do
        end do
        st(1) = truth
        st(1)%lambda = 0
        st(1)%sigma(1:2) = 0.3_dp
        st(1)%kappa(2) = 0.8_dp
        st(1)%corr(1, 2) = 0
        st(1)%corr(2, 1) = 0
        st(1)%kappa_s = 1.0_dp
        st(1)%sigma_s = 0.03_dp
        st(1)%seas = 0
        st(1)%me = 0.01_dp
        use = .true.
        call cnf_fit(pn, st, use, res)
        zmax = 0
        print '(a,i0,a,l1)', 'two factors + monthly + stochastic seasonal, recovery: iterations ', &
            res%iterations, ', converged ', res%converged
        do k = 1, size(res%value)
            zk = (res%value(k) - tv(k))/res%se(k)
            zmax = max(zmax, abs(zk))
            if (k <= 9) print '(4x,a8,3f11.5,f7.2)', res%names(k), tv(k), res%value(k), res%se(k), zk
        end do
        print '(a,f6.2)', '    largest |estimate - truth|/se over all parameters', zmax
        call expect(zmax < 4 .and. res%converged, 'stochastic seasonal recovery')
    end subroutine check_seasonal_factor_recovery

    ! V_k(t0, t1) = int e^{-k (t1 - u)} v(u) du against composite Simpson
    subroutine check_vint()
        type(cnf_params) :: c
        integer, parameter :: ns = 20000
        real(dp) :: ks(4), t0s(3), dts(3), h, q, u, worst, err
        integer :: a, b, d, i

        c = cnf_init(1, 1, cnf_season_none, 0)
        c%nvharm = 2
        c%vseas(1:4) = [0.4_dp, -0.3_dp, 0.1_dp, 0.15_dp]
        ks = [0.0_dp, 0.5_dp, 3.0_dp, 25.0_dp]
        t0s = [2000.0_dp, 2013.37_dp, 1999.91_dp]
        dts = [1.0_dp/52, 0.7_dp, 4.3_dp]
        worst = 0
        do a = 1, 4
            do b = 1, 3
                do d = 1, 3
                    h = dts(d)/ns
                    q = 0
                    do i = 0, ns
                        u = t0s(b) + i*h
                        q = q + merge(1, merge(4, 2, mod(i, 2) == 1), i == 0 .or. i == ns) &
                            *exp(-ks(a)*(t0s(b) + dts(d) - u))*cnf_vol_factor(c, u)**2
                    end do
                    q = q*h/3
                    err = abs(cnf_vint(c, ks(a), t0s(b), t0s(b) + dts(d)) - q)/max(q, 1.0e-12_dp)
                    worst = max(worst, err)
                end do
            end do
        end do
        print '(a,es10.2)', 'seasonal volatility V_k against Simpson, largest relative error', worst
        call expect(worst < 1.0e-9_dp, 'seasonal volatility integral')
        call check_fast_path()
    end subroutine check_vint

    ! the transition covariance and ln F (which share e^{-k dt} products,
    ! symmetric pairs and powers of e^{i w t}) against cnf_vint term by term
    subroutine check_fast_path()
        type(cnf_params) :: c
        real(dp) :: cc(3), tt(3, 3), q(3, 3), d, z(3), dref, worst, t0, dt, tau
        real(dp), parameter :: dts3(3) = [1.0_dp/52, 0.25_dp, 2.6_dp]
        integer :: i, j, k

        c = cnf_init(3, 1, cnf_season_none, 0)
        c%mu = 0.01_dp
        c%lambda(1:3) = [0.02_dp, -0.05_dp, 0.1_dp]
        c%sigma(1:3) = [0.2_dp, 0.5_dp, 0.8_dp]
        c%kappa(1:3) = [0.0_dp, 1.2_dp, 9.0_dp]
        c%corr(1, 2:3) = [-0.3_dp, 0.2_dp]
        c%corr(2, 3) = 0.4_dp
        c%corr(2:3, 1) = c%corr(1, 2:3)
        c%corr(3, 2) = c%corr(2, 3)
        c%nvharm = 3
        c%vseas = [0.3_dp, -0.2_dp, 0.1_dp, 0.12_dp, -0.05_dp, 0.04_dp]
        worst = 0
        do k = 1, 3
            t0 = 2003.0_dp + 0.37_dp*k
            dt = dts3(k)
            call cnf_transition(c, dt, cc, tt, q, t0)
            do i = 1, 3
                do j = 1, 3
                    worst = max(worst, abs(q(i, j) - c%sigma(i)*c%sigma(j)*c%corr(i, j) &
                        *cnf_vint(c, c%kappa(i) + c%kappa(j), t0, t0 + dt)))
                end do
            end do
            tau = 3*dt
            call cnf_measurement(c, tau, t0 + tau, d, z, t0)
            dref = c%mu*tau
            do i = 1, 3
                dref = dref - c%lambda(i)*s97_b(c%kappa(i), tau)
                do j = 1, 3
                    dref = dref + 0.5_dp*c%sigma(i)*c%sigma(j)*c%corr(i, j) &
                        *cnf_vint(c, c%kappa(i) + c%kappa(j), t0, t0 + tau)
                end do
            end do
            worst = max(worst, abs(d - dref))
        end do
        print '(a,es10.2)', 'seasonal volatility: transition and ln F against cnf_vint, largest difference', worst
        call expect(worst < 1.0e-12_dp, 'seasonal volatility fast path')
    end subroutine check_fast_path

    ! two factors with seasonal volatility: F = E^Q[S_T] by Euler Monte Carlo,
    ! starting in late winter so the path crosses the high- and low-variance seasons
    subroutine check_seasonal_vol_mc()
        type(cnf_params) :: c
        integer, parameter :: npath = 100000, nstep = 400
        real(dp), parameter :: tmat = 1.3_dp, t0 = 2010.15_dp
        real(dp) :: dt, x(2), x0(2), s, s2, mean, se, f, zs, g, e1, e2, rho
        integer :: i, j

        call seed(5)
        c = cnf_init(2, 1, cnf_season_none, 0)
        c%mu = 0.02_dp
        c%lambda(1:2) = [0.03_dp, -0.06_dp]
        c%sigma(1:2) = [0.25_dp, 0.6_dp]
        c%kappa(2) = 1.5_dp
        rho = 0.3_dp
        c%corr(1, 2) = rho
        c%corr(2, 1) = rho
        c%nvharm = 1
        c%vseas(1:2) = [0.6_dp, 0.3_dp]
        x0 = [log(4.0_dp), 0.1_dp]
        dt = tmat/nstep
        s = 0
        s2 = 0
        do i = 1, npath
            x = x0
            do j = 1, nstep
                g = cnf_vol_factor(c, t0 + (j - 0.5_dp)*dt)
                e1 = normal()
                e2 = rho*e1 + sqrt(1 - rho**2)*normal()
                x(1) = x(1) + (c%mu - c%lambda(1))*dt + g*c%sigma(1)*sqrt(dt)*e1
                x(2) = x(2) + (-c%kappa(2)*x(2) - c%lambda(2))*dt + g*c%sigma(2)*sqrt(dt)*e2
            end do
            f = exp(sum(x))
            s = s + f
            s2 = s2 + f*f
        end do
        mean = s/npath
        se = sqrt((s2/npath - mean**2)/npath)
        f = exp(cnf_log_futures(c, x0, tmat, t0 + tmat, t0))
        zs = (mean - f)/se
        print '(a,2f10.6,a,f7.2)', 'seasonal volatility E^Q[S_T], F:', mean, f, '  z', zs
        call expect(abs(zs) < 4, 'seasonal volatility futures by Monte Carlo')
    end subroutine check_seasonal_vol_mc

    ! two factors with one seasonal-volatility harmonic: 8 contracts, 1500 weeks
    subroutine check_seasonal_vol_recovery()
        type(cnf_params) :: truth, st(1)
        type(s97_panel) :: pn
        type(cnf_result) :: res
        integer, parameter :: n = 1500, m = 8
        real(dp) :: c(2), t(2, 2), q(2, 2), x(2), l11, l21, l22, e1, e2, zmax, zk
        real(dp), allocatable :: tv(:)
        integer :: i, j, k
        logical :: use(m)

        call seed(6)
        truth = cnf_init(2, m, cnf_season_none, 0)
        truth%mu = 0.01_dp
        truth%lambda(1:2) = [0.02_dp, -0.08_dp]
        truth%sigma(1:2) = [0.2_dp, 0.45_dp]
        truth%kappa(2) = 1.4_dp
        truth%corr(1, 2) = -0.2_dp
        truth%corr(2, 1) = -0.2_dp
        truth%nvharm = 1
        truth%vseas(1:2) = [0.45_dp, 0.25_dp]
        truth%me = 0.004_dp + 0.001_dp*[(modulo(j, 3), j = 1, m)]
        tv = cnf_vector(truth)
        pn%n = n
        pn%m = m
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, m), pn%tdel(n, m), pn%y(n, m))
        pn%date = '2000-01-01'
        pn%r = 0.03_dp
        x = [log(3.0_dp), 0.0_dp]
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)/52.0_dp
            if (i > 1) then
                call cnf_transition(truth, 1.0_dp/52, c, t, q, pn%t(i - 1))
                l11 = sqrt(q(1, 1))
                l21 = q(2, 1)/l11
                l22 = sqrt(q(2, 2) - l21**2)
                e1 = normal()
                e2 = normal()
                x = c + matmul(t, x) + [l11*e1, l21*e1 + l22*e2]
            end if
            do j = 1, m
                pn%tau(i, j) = (2*j - 0.5_dp)/12 - modulo(pn%t(i), 1.0_dp/12)
                pn%tdel(i, j) = pn%t(i) + pn%tau(i, j) + 0.03_dp
                pn%y(i, j) = cnf_log_futures(truth, x, pn%tau(i, j), pn%tdel(i, j), pn%t(i)) + truth%me(j)*normal()
            end do
        end do
        st(1) = truth
        st(1)%lambda = 0
        st(1)%sigma(1:2) = 0.3_dp
        st(1)%kappa(2) = 0.8_dp
        st(1)%corr(1, 2) = 0
        st(1)%corr(2, 1) = 0
        st(1)%vseas = 0
        st(1)%me = 0.01_dp
        use = .true.
        call cnf_fit(pn, st, use, res)
        zmax = 0
        print '(a,i0,a,l1)', 'two factors + seasonal volatility, recovery: iterations ', res%iterations, &
            ', converged ', res%converged
        do k = 1, size(res%value)
            zk = (res%value(k) - tv(k))/res%se(k)
            zmax = max(zmax, abs(zk))
            if (k <= 10) print '(4x,a8,3f11.5,f7.2)', res%names(k), tv(k), res%value(k), res%se(k), zk
        end do
        print '(a,f6.2)', '    largest |estimate - truth|/se over all parameters', zmax
        call expect(zmax < 4 .and. res%converged, 'seasonal volatility recovery')
    end subroutine check_seasonal_vol_recovery

    subroutine chol4(a, l)
        real(dp), intent(in) :: a(4, 4)
        real(dp), intent(out) :: l(4, 4)
        integer :: i, j

        l = 0
        do j = 1, 4
            l(j, j) = sqrt(max(a(j, j) - sum(l(j, 1:j - 1)**2), 0.0_dp))
            do i = j + 1, 4
                if (l(j, j) > 0) l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end subroutine chol4

    subroutine chol3(a, l)
        real(dp), intent(in) :: a(3, 3)
        real(dp), intent(out) :: l(3, 3)
        integer :: i, j

        l = 0
        do j = 1, 3
            l(j, j) = sqrt(a(j, j) - sum(l(j, 1:j - 1)**2))
            do i = j + 1, 3
                l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end subroutine chol3
end program test_commodity_nf

program test_commodity_forecast
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel
    use qf_commodity_nf
    use qf_commodity_pair
    use qf_commodity_dns
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none
    logical :: pass

    pass = .true.
    call check_nf_semigroup()
    call check_nf_forecast_mc()
    call check_nf_edges()
    call check_pair_forecast_mc()
    call check_dns_loadings()
    call check_dns_forecast_mc()
    call check_dns_recovery()
    if (.not. pass) then
        print '(a)', 'test_commodity_forecast: FAILED'
        error stop 1
    end if
    print '(a)', 'test_commodity_forecast: all passed'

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

    pure subroutine chol(a, l)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: l(:, :)
        integer :: i, j

        l = 0
        do j = 1, size(a, 1)
            l(j, j) = sqrt(max(a(j, j) - sum(l(j, 1:j - 1)**2), 0.0_dp))
            do i = j + 1, size(a, 1)
                if (l(j, j) > 0) l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end subroutine chol

    ! a draw from N(m, C) given the Cholesky factor l of C
    function draw(m, l) result(x)
        real(dp), intent(in) :: m(:), l(:, :)
        real(dp) :: x(size(m)), e(size(m))
        integer :: i

        do i = 1, size(m)
            e(i) = normal()
        end do
        x = m + matmul(l, e)
    end function draw

    ! three factors, stochastic seasonal and seasonal volatility
    function nf_model() result(c)
        type(cnf_params) :: c

        c = cnf_init(3, 1, cnf_season_harmonic, 1)
        c%seas(1:2) = [0.05_dp, -0.02_dp]
        c%mu = 0.02_dp
        c%lambda(1:3) = [0.01_dp, -0.04_dp, 0.06_dp]
        c%sigma(1:3) = [0.22_dp, 0.4_dp, 0.6_dp]
        c%kappa(1:3) = [0.0_dp, 1.1_dp, 6.0_dp]
        c%corr(1, 2:3) = [-0.2_dp, 0.1_dp]
        c%corr(2, 3) = 0.35_dp
        c%corr(2:3, 1) = c%corr(1, 2:3)
        c%corr(3, 2) = c%corr(2, 3)
        c%sseas = .true.
        c%kappa_s = 0.6_dp
        c%sigma_s = 0.07_dp
        c%nvharm = 2
        c%vseas(1:4) = [0.3_dp, 0.1_dp, 0.15_dp, -0.05_dp]
    end function nf_model

    function nf_start(ns, a, pc) result(ok)
        integer, intent(in) :: ns
        real(dp), intent(out) :: a(ns), pc(ns, ns)
        logical :: ok
        real(dp) :: b(ns, ns)
        integer :: i, j

        a = [(0.1_dp*i - 0.25_dp, i = 1, ns)]
        a(1) = log(3.5_dp)
        do i = 1, ns
            do j = 1, ns
                b(i, j) = 0.02_dp*sin(1.0_dp*i*j + i)
            end do
        end do
        pc = matmul(b, transpose(b))
        do i = 1, ns
            pc(i, i) = pc(i, i) + 0.0004_dp*i
        end do
        ok = .true.
    end function nf_start

    ! predicting h1 then h2 equals predicting h1 + h2 (exact transitions,
    ! including the seasonal-volatility integrals)
    subroutine check_nf_semigroup()
        type(cnf_params) :: c
        real(dp) :: a(5), pc(5, 5), a1(5), p1(5, 5), a2(5), p2(5, 5), a3(5), p3(5, 5), err
        real(dp), parameter :: t = 2011.62_dp, h1 = 0.137_dp, h2 = 0.418_dp
        logical :: ok

        c = nf_model()
        ok = nf_start(5, a, pc)
        call cnf_predict_state(c, a, pc, t, h1, a1, p1)
        call cnf_predict_state(c, a1, p1, t + h1, h2, a2, p2)
        call cnf_predict_state(c, a, pc, t, h1 + h2, a3, p3)
        err = max(maxval(abs(a2 - a3)), maxval(abs(p2 - p3)))
        print '(a,es10.2)', 'N-factor prediction over h1 then h2 against h1 + h2: largest difference', err
        call expect(err < 1.0e-12_dp, 'N-factor prediction semigroup')
    end subroutine check_nf_semigroup

    ! forecast of ln F(t + h, T) against Monte Carlo: x_t ~ N(a, P), then 13
    ! exact weekly transitions (with seasonal volatility, from each week's start)
    subroutine check_nf_forecast_mc()
        type(cnf_params) :: c
        integer, parameter :: npath = 100000, nw = 13
        real(dp), parameter :: t = 2015.85_dp, tau = 0.9_dp, tdel = t + tau + 0.03_dp
        real(dp) :: a(5), pc(5, 5), l0(5, 5), x(5), cc(5), tt(5, 5), q(5, 5), lq(5, 5, nw), ct(5, nw), &
            ttw(5, 5, nw), y, s, s2, mean, var, fm, fsd, zm, rv, h
        integer :: i, k
        logical :: ok

        call seed(1)
        c = nf_model()
        ok = nf_start(5, a, pc)
        call chol(pc, l0)
        h = nw/52.0_dp
        do k = 1, nw
            call cnf_transition(c, 1.0_dp/52, cc, tt, q, t + (k - 1)/52.0_dp)
            call chol(q, lq(:, :, k))
            ct(:, k) = cc
            ttw(:, :, k) = tt
        end do
        s = 0
        s2 = 0
        do i = 1, npath
            x = draw(a, l0)
            do k = 1, nw
                x = draw(ct(:, k) + matmul(ttw(:, :, k), x), lq(:, :, k))
            end do
            y = cnf_log_futures(c, x, tau - h, tdel, t + h)
            s = s + y
            s2 = s2 + y*y
        end do
        mean = s/npath
        var = s2/npath - mean**2
        call cnf_forecast(c, a, pc, t, h, tau, tdel, fm, fsd)
        zm = (mean - fm)/sqrt(var/npath)
        rv = var/fsd**2 - 1
        print '(a,2f10.5,a,f6.2,a,2f9.5,a,f7.3)', 'N-factor forecast 13 weeks, mean MC/model', mean, fm, '  z', zm, &
            '  sd MC/model', sqrt(var), fsd, '  var ratio - 1', rv
        ! variance of a sample variance ~ 2 var^2 / n: relative s.e. 0.45%
        call expect(abs(zm) < 4 .and. abs(rv) < 4*sqrt(2.0_dp/npath), 'N-factor forecast by Monte Carlo')
    end subroutine check_nf_forecast_mc

    subroutine check_nf_edges()
        type(cnf_params) :: c
        real(dp) :: a(5), pc(5, 5), fm, fsd, d, z(5), err
        real(dp), parameter :: t = 2003.3_dp, tau = 0.6_dp, tdel = t + 0.65_dp
        logical :: ok

        c = nf_model()
        ok = nf_start(5, a, pc)
        call cnf_forecast(c, a, pc, t, 0.0_dp, tau, tdel, fm, fsd)
        call cnf_measurement(c, tau, tdel, d, z, t)
        err = max(abs(fm - (d + dot_product(z, a))), abs(fsd - sqrt(dot_product(z, matmul(pc, z)))))
        call cnf_forecast(c, a, pc, t, tau + 0.01_dp, tau, tdel, fm, fsd)
        print '(a,es10.2,a,l2)', 'N-factor forecast at h = 0 against the measurement: difference', err, &
            ';  expired contract gives NaN', ieee_is_nan(fm)
        call expect(err < 1.0e-14_dp .and. ieee_is_nan(fm), 'N-factor forecast edge cases')
    end subroutine check_nf_edges

    ! common-trend pair: forecast of commodity B's contract by Monte Carlo
    subroutine check_pair_forecast_mc()
        type(cp_params) :: p
        integer, parameter :: npath = 100000
        real(dp), parameter :: h = 0.5_dp, tau = 1.1_dp
        real(dp) :: a(3), pc(3, 3), l0(3, 3), cc(3), tt(3, 3), q(3, 3), lq(3, 3), x(3), d, z(3), y, s, s2, mean, &
            var, fm, fsd, zm, rv
        logical :: mo(12, 2)
        integer :: i

        call seed(2)
        mo = .false.
        p = cp_init(cp_common, 2, 2, 1, 1, [.false., .false.], mo)
        p%mu(1) = 0.03_dp
        p%b = 0.9_dp
        p%cb = 0.2_dp
        p%lambda(1:3) = [0.02_dp, -0.05_dp, 0.04_dp]
        p%sigma(1:3) = [0.25_dp, 0.3_dp, 0.15_dp]
        p%kappa(1:3) = [0.0_dp, 1.2_dp, 3.0_dp]
        p%corr(1, 2:3) = [0.1_dp, -0.2_dp]
        p%corr(2, 3) = 0.5_dp
        p%corr(2:3, 1) = p%corr(1, 2:3)
        p%corr(3, 2) = p%corr(2, 3)
        a = [log(60.0_dp), 0.05_dp, -0.03_dp]
        pc = reshape([0.004_dp, 0.001_dp, 0.0_dp, 0.001_dp, 0.003_dp, 0.0005_dp, 0.0_dp, 0.0005_dp, 0.002_dp], [3, 3])
        call chol(pc, l0)
        call cp_transition(p, h, cc, tt, q)
        call chol(q, lq)
        call cp_measurement(p, 2, tau - h, 0.0_dp, d, z)
        s = 0
        s2 = 0
        do i = 1, npath
            x = draw(a, l0)
            x = draw(cc + matmul(tt, x), lq)
            y = d + dot_product(z, x)
            s = s + y
            s2 = s2 + y*y
        end do
        mean = s/npath
        var = s2/npath - mean**2
        call cp_forecast(p, 2, a, pc, h, tau, 0.0_dp, fm, fsd)
        zm = (mean - fm)/sqrt(var/npath)
        rv = var/fsd**2 - 1
        print '(a,2f10.5,a,f6.2,a,f7.3)', 'pair forecast of B 26 weeks, mean MC/model', mean, fm, '  z', zm, &
            '  var ratio - 1', rv
        call expect(abs(zm) < 4 .and. abs(rv) < 4*sqrt(2.0_dp/npath), 'pair forecast by Monte Carlo')
    end subroutine check_pair_forecast_mc

    subroutine check_dns_loadings()
        real(dp) :: g1, g2, g1b, g2b, x, err
        integer :: k

        call dns_loadings(1.5_dp, 1.0e-9_dp, g1, g2)
        err = max(abs(g1 - 1), abs(g2))
        ! across the series switch (l tau = 1e-4) the loadings are continuous
        x = 1.0e-4_dp/1.5_dp
        call dns_loadings(1.5_dp, x*(1 - 1.0e-9_dp), g1, g2)
        call dns_loadings(1.5_dp, x*(1 + 1.0e-9_dp), g1b, g2b)
        err = max(err, abs(g1 - g1b), abs(g2 - g2b))
        ! g2 peaks where e^{-x}(1 + x + x^2) = 1, x = l tau ~ 1.7933
        call dns_loadings(1.0_dp, 1.7933_dp, g1, g2)
        call dns_loadings(1.0_dp, 1.7833_dp, g1b, g2b)
        k = merge(1, 0, g2 > g2b)
        call dns_loadings(1.0_dp, 1.8033_dp, g1b, g2b)
        k = k + merge(1, 0, g2 > g2b)
        print '(a,es10.2,a,i0)', 'DNS loadings: limits and continuity', err, ', hump at l tau = 1.793: ', k
        call expect(err < 1.0e-8_dp .and. k == 2, 'DNS loadings')
    end subroutine check_dns_loadings

    function dns_model(m) result(p)
        integer, intent(in) :: m
        type(dns_params) :: p
        integer :: j

        p = dns_init(m, .false.)
        p%decay = 1.3_dp
        p%mu = 0.02_dp
        p%theta = [-0.05_dp, 0.02_dp]
        p%kappa = [1.4_dp, 2.5_dp]
        p%sigma = [0.2_dp, 0.35_dp, 0.3_dp]
        p%corr(1, 2:3) = [-0.5_dp, 0.1_dp]
        p%corr(2, 3) = -0.2_dp
        p%corr(2:3, 1) = p%corr(1, 2:3)
        p%corr(3, 2) = p%corr(2, 3)
        p%me = 0.003_dp + 0.001_dp*[(modulo(j, 3), j = 1, m)]
    end function dns_model

    subroutine check_dns_forecast_mc()
        type(dns_params) :: p
        integer, parameter :: npath = 100000, nw = 13
        real(dp), parameter :: tau = 1.4_dp
        real(dp) :: a(3), pc(3, 3), l0(3, 3), cc(3), tt(3, 3), q(3, 3), lq(3, 3), x(3), y, s, s2, mean, var, fm, &
            fsd, zm, rv, h, a1(3), p1(3, 3), a2(3), p2(3, 3), a3(3), p3(3, 3), err
        integer :: i, k

        call seed(3)
        p = dns_model(1)
        a = [log(70.0_dp), 0.04_dp, -0.02_dp]
        pc = reshape([0.003_dp, -0.001_dp, 0.0_dp, -0.001_dp, 0.004_dp, 0.001_dp, 0.0_dp, 0.001_dp, 0.005_dp], [3, 3])
        call chol(pc, l0)
        call dns_transition(p, 1.0_dp/52, cc, tt, q)
        call chol(q, lq)
        h = nw/52.0_dp
        s = 0
        s2 = 0
        do i = 1, npath
            x = draw(a, l0)
            do k = 1, nw
                x = draw(cc + matmul(tt, x), lq)
            end do
            y = dns_log_futures(p, x, tau - h, 0.0_dp)
            s = s + y
            s2 = s2 + y*y
        end do
        mean = s/npath
        var = s2/npath - mean**2
        call dns_forecast(p, a, pc, h, tau, 0.0_dp, fm, fsd)
        zm = (mean - fm)/sqrt(var/npath)
        rv = var/fsd**2 - 1
        call dns_predict_state(p, a, pc, 0.1_dp, a1, p1)
        call dns_predict_state(p, a1, p1, 0.15_dp, a3, p3)
        call dns_predict_state(p, a, pc, 0.25_dp, a2, p2)
        err = max(maxval(abs(a3 - a2)), maxval(abs(p3 - p2)))
        print '(a,2f10.5,a,f6.2,a,f7.3,a,es9.2)', 'DNS forecast 13 weeks, mean MC/model', mean, fm, '  z', zm, &
            '  var ratio - 1', rv, '  semigroup', err
        call expect(abs(zm) < 4 .and. abs(rv) < 4*sqrt(2.0_dp/npath) .and. err < 1.0e-13_dp, &
            'DNS forecast by Monte Carlo')
    end subroutine check_dns_forecast_mc

    subroutine check_dns_recovery()
        type(dns_params) :: truth, st(1)
        type(s97_panel) :: pn
        type(dns_result) :: res
        integer, parameter :: n = 1500, m = 8
        real(dp) :: cc(3), tt(3, 3), q(3, 3), lq(3, 3), x(3), zmax, zk
        real(dp), allocatable :: tv(:)
        integer :: i, j, k
        logical :: use(m)

        call seed(4)
        truth = dns_model(m)
        tv = dns_vector(truth)
        pn%n = n
        pn%m = m
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, m), pn%tdel(n, m), pn%y(n, m))
        pn%date = '2000-01-01'
        pn%r = 0.03_dp
        call dns_transition(truth, 1.0_dp/52, cc, tt, q)
        call chol(q, lq)
        x = [log(50.0_dp), truth%theta(2), truth%theta(3)]
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)/52.0_dp
            if (i > 1) x = draw(cc + matmul(tt, x), lq)
            do j = 1, m
                pn%tau(i, j) = (3*j - 1.5_dp)/12 - modulo(pn%t(i), 1.0_dp/12)
                pn%tdel(i, j) = pn%t(i) + pn%tau(i, j) + 0.03_dp
                pn%y(i, j) = dns_log_futures(truth, x, pn%tau(i, j), pn%tdel(i, j)) + truth%me(j)*normal()
            end do
        end do
        st(1) = dns_init(m, .false.)
        use = .true.
        call dns_fit(pn, st, use, res)
        zmax = 0
        print '(a,i0,a,l1)', 'DNS recovery from 1500 simulated weeks, 8 contracts: iterations ', res%iterations, &
            ', converged ', res%converged
        do k = 1, size(res%value)
            zk = (res%value(k) - tv(k))/res%se(k)
            zmax = max(zmax, abs(zk))
            if (k <= 12) print '(4x,a8,3f11.5,f7.2)', res%names(k), tv(k), res%value(k), res%se(k), zk
        end do
        print '(a,f6.2)', '    largest |estimate - truth|/se over all parameters', zmax
        call expect(zmax < 4 .and. res%converged, 'DNS recovery')
    end subroutine check_dns_recovery
end program test_commodity_forecast

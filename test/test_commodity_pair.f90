program test_commodity_pair
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel
    use qf_commodity_nf
    use qf_commodity_pair
    implicit none
    logical :: pass

    pass = .true.
    call check_independent_sum()
    call check_common_futures_mc()
    call check_return_cov()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_commodity_pair: FAILED'
        error stop 1
    end if
    print '(a)', 'test_commodity_pair: all passed'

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
        s = 6007*k + [(41*n, n = 1, size(s))]
        call random_seed(put=s)
    end subroutine seed

    ! a simulated two-factor panel for one commodity
    subroutine simulate_nf(p, n, m, seedk, pn)
        type(cnf_params), intent(in) :: p
        integer, intent(in) :: n, m, seedk
        type(s97_panel), intent(out) :: pn
        real(dp) :: c(2), t(2, 2), q(2, 2), x(2), l11, l21, l22, e1, e2
        integer :: i, j

        call seed(seedk)
        pn%n = n
        pn%m = m
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, m), pn%tdel(n, m), pn%y(n, m))
        pn%r = 0.03_dp
        x = [log(50.0_dp), 0.0_dp]
        do i = 1, n
            write(pn%date(i), '(i10.10)') i
            pn%t(i) = 2000 + (i - 1)/52.0_dp
            if (i > 1) then
                call cnf_transition(p, 1.0_dp/52, c, t, q)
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
                pn%y(i, j) = cnf_log_futures(p, x, pn%tau(i, j), pn%tdel(i, j)) + p%me(j)*normal()
            end do
        end do
    end subroutine simulate_nf

    ! separate specification with no cross-correlation: the joint
    ! log-likelihood is the sum of the two single-commodity ones
    subroutine check_independent_sum()
        type(cnf_params) :: a, b
        type(cp_params) :: p
        type(s97_panel) :: pa, pb, pj
        logical :: ok, mo(12, 2)
        real(dp) :: la, lb, lj
        logical, allocatable :: ua(:), ub(:), uj(:)

        a = cnf_init(2, 3, cnf_season_none, 0)
        a%mu = 0.02_dp
        a%lambda(1:2) = [0.01_dp, 0.05_dp]
        a%sigma(1:2) = [0.2_dp, 0.35_dp]
        a%kappa(2) = 1.2_dp
        a%corr(1, 2) = -0.2_dp
        a%corr(2, 1) = -0.2_dp
        a%me = [0.01_dp, 0.004_dp, 0.006_dp]
        b = a
        b%mu = -0.01_dp
        b%sigma(1:2) = [0.25_dp, 0.3_dp]
        b%kappa(2) = 2.0_dp
        b%corr(1, 2) = 0.3_dp
        b%corr(2, 1) = 0.3_dp
        b%me = [0.012_dp, 0.005_dp, 0.007_dp]
        call simulate_nf(a, 300, 3, 1, pa)
        call simulate_nf(b, 300, 3, 2, pb)
        pb%date = pa%date
        pb%t = pa%t
        call cp_join(pa, pb, pj, ok)
        mo = .false.
        p = cp_init(cp_separate, 2, 2, 3, 3, [.false., .false.], mo)
        p%mu = [a%mu, b%mu]
        p%lambda(1:4) = [a%lambda(1:2), b%lambda(1:2)]
        p%sigma(1:4) = [a%sigma(1:2), b%sigma(1:2)]
        p%kappa(1:4) = [0.0_dp, a%kappa(2), 0.0_dp, b%kappa(2)]
        p%corr(1, 2) = a%corr(1, 2)
        p%corr(2, 1) = a%corr(1, 2)
        p%corr(3, 4) = b%corr(1, 2)
        p%corr(4, 3) = b%corr(1, 2)
        p%me = [a%me, b%me]
        allocate(ua(3), ub(3), uj(6))
        ua = .true.
        ub = .true.
        uj = .true.
        la = cnf_loglik(a, pa, ua)
        lb = cnf_loglik(b, pb, ub)
        lj = cp_loglik(p, pj, uj)
        print '(a,3f14.6,es10.2)', 'independent pair: loglik A, B, joint, |joint - A - B|', la, lb, lj, &
            abs(lj - la - lb)
        call expect(ok .and. abs(lj - la - lb) < 1.0e-8_dp*abs(lj), 'independent sum')
    end subroutine check_independent_sum

    ! common trend: F_B = E^Q[S_B(T)] by Euler Monte Carlo
    subroutine check_common_futures_mc()
        type(cp_params) :: p
        integer, parameter :: npath = 100000, nstep = 300
        real(dp), parameter :: tmat = 1.0_dp
        real(dp) :: x(3), x0(3), z(3), w(3), l(3, 3), s, s2, mean, se, f, zs, d, zl(3), dt
        integer :: i, j, k
        logical :: mo(12, 2)

        call seed(3)
        mo = .false.
        p = cp_init(cp_common, 2, 2, 1, 1, [.false., .false.], mo)
        p%mu(1) = 0.02_dp
        p%b = 0.9_dp
        p%cb = 0.4_dp
        p%lambda(1:3) = [0.03_dp, -0.05_dp, 0.08_dp]
        p%sigma(1:3) = [0.25_dp, 0.3_dp, 0.2_dp]
        p%kappa(1:3) = [0.0_dp, 1.0_dp, 2.5_dp]
        p%corr(1, 2:3) = [0.2_dp, -0.3_dp]
        p%corr(2, 3) = 0.5_dp
        p%corr(2:3, 1) = p%corr(1, 2:3)
        p%corr(3, 2) = p%corr(2, 3)
        l = 0
        l(1, 1) = 1
        l(2, 1) = p%corr(2, 1)
        l(2, 2) = sqrt(1 - l(2, 1)**2)
        l(3, 1) = p%corr(3, 1)
        l(3, 2) = (p%corr(3, 2) - l(3, 1)*l(2, 1))/l(2, 2)
        l(3, 3) = sqrt(1 - l(3, 1)**2 - l(3, 2)**2)
        x0 = [log(60.0_dp), 0.05_dp, -0.08_dp]
        dt = tmat/nstep
        s = 0
        s2 = 0
        do i = 1, npath
            x = x0
            do j = 1, nstep
                do k = 1, 3
                    z(k) = normal()
                end do
                w = matmul(l, z)
                x = x + (-p%kappa(1:3)*x - p%lambda(1:3))*dt + p%sigma(1:3)*sqrt(dt)*w
                x(1) = x(1) + p%mu(1)*dt
            end do
            f = exp(p%cb + p%b*x(1) + x(3))
            s = s + f
            s2 = s2 + f*f
        end do
        mean = s/npath
        se = sqrt((s2/npath - mean**2)/npath)
        call cp_measurement(p, 2, tmat, 0.0_dp, d, zl)
        f = exp(d + dot_product(zl, x0))
        zs = (mean - f)/se
        print '(a,2f10.4,a,f7.2)', 'common trend E^Q[S_B(T)], F_B:', mean, f, '  z', zs
        call expect(abs(zs) < 4, 'common-trend futures by Monte Carlo')
    end subroutine check_common_futures_mc

    ! instantaneous covariance of d ln F_A, d ln F_B against z_A' Q z_B / dt
    subroutine check_return_cov()
        type(cp_params) :: p
        real(dp) :: c(4), t(4, 4), q(4, 4), da, db, za(4), zb(4), cov, va, vb, num, err
        real(dp), parameter :: dt = 1.0e-7_dp
        logical :: mo(12, 2)

        mo = .false.
        p = cp_init(cp_separate, 2, 2, 1, 1, [.false., .false.], mo)
        p%sigma(1:4) = [0.2_dp, 0.4_dp, 0.25_dp, 0.3_dp]
        p%kappa(1:4) = [0.0_dp, 1.5_dp, 0.0_dp, 0.8_dp]
        p%corr(1, 2:4) = [-0.2_dp, 0.7_dp, 0.1_dp]
        p%corr(2, 3:4) = [0.05_dp, 0.4_dp]
        p%corr(3, 4) = -0.1_dp
        p%corr(2:4, 1) = p%corr(1, 2:4)
        p%corr(3:4, 2) = p%corr(2, 3:4)
        p%corr(4, 3) = p%corr(3, 4)
        call cp_transition(p, dt, c, t, q)
        call cp_measurement(p, 1, 0.4_dp, 0.0_dp, da, za)
        call cp_measurement(p, 2, 0.9_dp, 0.0_dp, db, zb)
        num = dot_product(za, matmul(q, zb))/dt
        call cp_return_cov(p, 0.4_dp, 0.9_dp, cov, va, vb)
        err = abs(cov - num)/abs(cov)
        print '(a,2f12.8,es10.2)', 'return covariance against z_A Q z_B / dt:', cov, num, err
        call expect(err < 1.0e-5_dp, 'return covariance')
    end subroutine check_return_cov

    ! simulate a cointegrated pair (common trend, one OU factor each), fit it
    subroutine check_recovery()
        type(cp_params) :: truth, st(1)
        type(s97_panel) :: pn
        type(cp_result) :: res
        integer, parameter :: n = 1500, ma = 5, mb = 5
        real(dp) :: c(3), t(3, 3), q(3, 3), x(3), l(3, 3), e(3), d, z(3), zmax, zk
        real(dp), allocatable :: tv(:)
        integer :: i, j, k, a
        logical :: mo(12, 2), use(ma + mb)

        call seed(4)
        mo = .false.
        truth = cp_init(cp_common, 2, 2, ma, mb, [.false., .false.], mo)
        truth%mu(1) = 0.03_dp
        truth%b = 0.95_dp
        truth%cb = 0.1_dp
        truth%lambda(1:3) = [0.02_dp, -0.05_dp, 0.04_dp]
        truth%sigma(1:3) = [0.22_dp, 0.3_dp, 0.12_dp]
        truth%kappa(1:3) = [0.0_dp, 1.1_dp, 3.0_dp]
        truth%corr(1, 2:3) = [-0.1_dp, 0.2_dp]
        truth%corr(2, 3) = 0.6_dp
        truth%corr(2:3, 1) = truth%corr(1, 2:3)
        truth%corr(3, 2) = truth%corr(2, 3)
        truth%me = [0.01_dp, 0.003_dp, 0.002_dp, 0.003_dp, 0.005_dp, 0.012_dp, 0.004_dp, 0.003_dp, 0.004_dp, &
            0.006_dp]
        tv = cp_vector(truth)
        pn%n = n
        pn%m = ma + mb
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, ma + mb), pn%tdel(n, ma + mb), pn%y(n, ma + mb))
        pn%date = '2000-01-01'
        pn%r = 0.03_dp
        x = [log(60.0_dp), 0.0_dp, 0.0_dp]
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)/52.0_dp
            if (i > 1) then
                call cp_transition(truth, 1.0_dp/52, c, t, q)
                call chol3(q, l)
                do a = 1, 3
                    e(a) = normal()
                end do
                x = c + matmul(t, x) + matmul(l, e)
            end if
            do j = 1, ma + mb
                k = merge(j, j - ma, j <= ma)
                pn%tau(i, j) = (2*k - 0.5_dp)/12 - modulo(pn%t(i), 1.0_dp/12)
                pn%tdel(i, j) = pn%t(i) + pn%tau(i, j) + 0.03_dp
                call cp_measurement(truth, merge(1, 2, j <= ma), pn%tau(i, j), pn%tdel(i, j), d, z)
                pn%y(i, j) = d + dot_product(z, x) + truth%me(j)*normal()
            end do
        end do
        st(1) = truth
        st(1)%mu = 0
        st(1)%b = 1
        st(1)%cb = 0
        st(1)%lambda = 0
        st(1)%sigma(1:3) = 0.3_dp
        st(1)%kappa(1:3) = [0.0_dp, 0.5_dp, 2.0_dp]
        st(1)%corr = 0
        do i = 1, 3
            st(1)%corr(i, i) = 1
        end do
        st(1)%me = 0.01_dp
        use = .true.
        call cp_fit(pn, st, use, res)
        zmax = 0
        print '(a,i0,a,l1)', 'cointegrated pair, recovery from 1500 simulated weeks: iterations ', res%iterations, &
            ', converged ', res%converged
        do k = 1, size(res%value)
            zk = (res%value(k) - tv(k))/res%se(k)
            zmax = max(zmax, abs(zk))
            if (k <= 14) print '(4x,a10,3f11.5,f7.2)', res%names(k), tv(k), res%value(k), res%se(k), zk
        end do
        print '(a,f6.2)', '    largest |estimate - truth|/se over all parameters', zmax
        call expect(zmax < 4 .and. res%converged, 'cointegrated pair recovery')
    end subroutine check_recovery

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
end program test_commodity_pair

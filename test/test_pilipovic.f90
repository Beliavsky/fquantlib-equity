! Tests of qf_pilipovic: the exact moments against Monte Carlo, the
! futures price as a Q martingale, the Black limit (lambda = 0), the
! inverse-gamma stationary distribution of S/L, the bias of the "exact
! solution" of Quan and Guan (2023), and recovery of the parameters and the
! factors from a simulated futures panel by the quasi-likelihood filter.
program test_pilipovic
    use qf_equity, only: dp, qf_call, black_price
    use qf_schwartz97, only: s97_panel
    use qf_pilipovic
    implicit none
    logical :: pass
    integer :: seed_size
    integer, allocatable :: seed(:)

    pass = .true.
    call random_seed(size=seed_size)
    allocate(seed(seed_size))
    seed = 20261231
    call random_seed(put=seed)
    call check_martingale()
    call check_moments()
    call check_black()
    call check_inverse_gamma()
    call check_quan_guan()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_pilipovic: FAILED'
        error stop 1
    end if
    print '(a)', 'test_pilipovic: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    function base() result(p)
        type(pil_params) :: p
        p%lam = 3
        p%ss = 0.6_dp
        p%sl = 0.25_dp
        p%rho = 0.3_dp
        p%mu = 0.02_dp
        p%pi = 0.5_dp
        p%mus = 0.01_dp
    end function base

    real(dp) function gauss()
        real(dp) :: u1, u2
        call random_number(u1)
        call random_number(u2)
        gauss = sqrt(-2*log(1 - u1))*cos(6.283185307179586_dp*u2)
    end function gauss

    ! F(t, T) is a Q martingale: E_Q[F(dt, T)] = F(0, T) from the exact
    ! means; the formula is continuous where kappa + mu* = 0
    subroutine check_martingale()
        type(pil_params) :: p, q
        real(dp) :: phi(2, 2), m(3, 3), a, b, err, f0, f1, e, tau, dt
        real(dp), parameter :: taus(4) = [0.1_dp, 0.5_dp, 2.0_dp, 7.0_dp]
        integer :: k

        p = base()
        err = 0
        do k = 1, 4
            tau = taus(k)
            dt = 0.3_dp*tau
            call pil_moments(p%lam + p%pi, p%lam, p%mus, p%ss, p%sl, p%rho, dt, phi, m)
            f0 = pil_futures(p, 3.0_dp, 4.0_dp, tau, 0.0_dp)
            call pil_loadings(p, tau - dt, a, b)
            f1 = dot_product([a, b], matmul(phi, [3.0_dp, 4.0_dp]))
            err = max(err, abs(f1/f0 - 1))
        end do
        q = p
        q%mus = -(q%lam + q%pi)
        f0 = pil_futures(q, 3.0_dp, 4.0_dp, 1.0_dp, 0.0_dp)
        q%mus = q%mus*(1 + 1.0e-9_dp)
        f1 = pil_futures(q, 3.0_dp, 4.0_dp, 1.0_dp, 0.0_dp)
        e = 3*exp(-3.5_dp) + 4*3*exp(-3.5_dp)
        print '(a,es9.2,a,es9.2)', 'martingale: max relative error', err, '; kappa + mu* = 0 error', &
            max(abs(f0 - e), abs(f1 - e))
        call expect(err < 1.0e-13_dp, 'futures martingale')
        call expect(max(abs(f0 - e), abs(f1 - e)) < 1.0e-8_dp, 'futures at kappa + mu* = 0')
    end subroutine check_martingale

    ! exact first and second moments against Monte Carlo (fine steps)
    subroutine check_moments()
        type(pil_params) :: p
        integer, parameter :: np = 50000, ns = 200
        real(dp) :: phi(2, 2), m(3, 3), s(np), l(np), t, h, zs, zl, z1, mean(2), mom(3), se(5), v(5), em(2), e2(3)
        real(dp) :: dev
        integer :: i, k

        p = base()
        t = 1
        h = t/ns
        s = 3
        l = 4
        do k = 1, ns
            do i = 1, np
                z1 = gauss()
                zl = gauss()
                zs = p%rho*zl + sqrt(1 - p%rho**2)*z1
                call pil_step(p%lam + p%pi, p%lam, p%mus, p%ss, p%sl, h, zs, zl, s(i), l(i))
            end do
        end do
        call pil_moments(p%lam + p%pi, p%lam, p%mus, p%ss, p%sl, p%rho, t, phi, m)
        em = matmul(phi, [3.0_dp, 4.0_dp])
        e2 = matmul(m, [9.0_dp, 12.0_dp, 16.0_dp])
        mean = [sum(s), sum(l)]/np
        mom = [sum(s*s), sum(s*l), sum(l*l)]/np
        v = [sum((s - mean(1))**2), sum((l - mean(2))**2), sum((s*s - mom(1))**2), sum((s*l - mom(2))**2), &
            sum((l*l - mom(3))**2)]/np
        se = sqrt(v/np)
        dev = maxval(abs([mean - em, mom - e2])/se)
        print '(a,2f9.4,a,2f9.4)', 'moments: E S, E L exact', em, '; simulated', mean
        print '(a,3f9.4,a,3f9.4)', '         E S^2, E SL, E L^2 exact', e2, '; simulated', mom
        print '(a,f6.2)', '         largest difference in standard errors', dev
        call expect(dev < 4, 'exact moments against Monte Carlo')
    end subroutine check_moments

    ! lambda = 0, pi = 0: S is lognormal and F = S, so Black with sigma_S
    subroutine check_black()
        type(pil_params) :: p
        real(dp) :: k(3), c(3), pt(3), f0, ref(3), se(3)

        p = base()
        p%lam = 0
        p%pi = 0
        k = [80.0_dp, 100.0_dp, 125.0_dp]
        call pil_mc_options(p, 100.0_dp, 90.0_dp, 0.5_dp, 0.25_dp, 0.0_dp, k, 50, 100000, c, pt, f0, se)
        ref = black_price(qf_call, 100.0_dp, k, 1.0_dp, p%ss*sqrt(0.5_dp))
        print '(a,3f9.4,a,3f9.4,a,3f7.4)', 'Black limit: Monte Carlo', c, '; Black', ref, '; se', se
        call expect(all(abs(c - ref) < 4*se + 1.0e-3_dp), 'Black limit')
    end subroutine check_black

    ! lower regularized incomplete gamma P(a, x) by its series
    real(dp) function gamma_p(a, x) result(g)
        real(dp), intent(in) :: a, x
        real(dp) :: term, total
        integer :: n
        term = 1/a
        total = term
        do n = 1, 1000
            term = term*x/(a + n)
            total = total + term
            if (term < 1.0e-17_dp*total) exit
        end do
        g = total*exp(a*log(x) - x - log_gamma(a))
    end function gamma_p

    ! L fixed at 1: S is stationary inverse gamma with shape 1 + 2 lambda/
    ! sigma^2 and scale 2 lambda/sigma^2; compare mean, variance and tail
    ! probabilities with a long simulation, and contrast the lognormal tail
    ! with the same mean and variance
    subroutine check_inverse_gamma()
        integer, parameter :: np = 20000, ns = 2000
        real(dp), parameter :: lam = 2, sig = 0.8_dp, t = 10
        real(dp) :: s(np), l(np), h, alpha, beta, v, mean, var, x(3), tail(3), ref(3), logn(3), se(3), sl2, ml
        integer :: i, k

        h = t/ns
        s = 1
        l = 1
        do k = 1, ns
            do i = 1, np
                call pil_step(lam, lam, 0.0_dp, sig, 0.0_dp, h, gauss(), 0.0_dp, s(i), l(i))
            end do
        end do
        alpha = 1 + 2*lam/sig**2
        beta = 2*lam/sig**2
        v = sig**2/(2*lam - sig**2)
        mean = sum(s)/np
        var = sum((s - mean)**2)/np
        x = [1.5_dp, 2.0_dp, 3.0_dp]
        do k = 1, 3
            tail(k) = count(s > x(k))/real(np, dp)
            ref(k) = gamma_p(alpha, beta/x(k))
            sl2 = log(1 + v)
            ml = -0.5_dp*sl2
            logn(k) = 0.5_dp*erfc((log(x(k)) - ml)/sqrt(2*sl2))
            se(k) = sqrt(ref(k)*(1 - ref(k))/np)
        end do
        print '(a,f7.4,a,f7.4,a,f7.4,a,f7.4,a)', 'inverse gamma: mean', mean, ' (1), variance', var, ' (', v, &
            '), shape', alpha, ''
        print '(a,3f8.4)', '   P(S > 1.5, 2, 3) simulated    ', tail
        print '(a,3f8.4)', '                    inverse gamma', ref
        print '(a,3f8.4)', '                    lognormal    ', logn
        call expect(abs(mean - 1) < 0.01_dp, 'stationary mean')
        call expect(abs(var/v - 1) < 0.05_dp, 'stationary variance')
        call expect(all(abs(tail - ref) < 4*se + 5.0e-4_dp), 'inverse-gamma tail')
        call expect(ref(3) > 1.5_dp*logn(3) .and. tail(3) > logn(3) + 3*se(3), 'tail heavier than lognormal')
    end subroutine check_inverse_gamma

    ! Quan and Guan's eq. 6 (the exponential of the matrix [[alpha, lambda t],
    ! [0, beta]] applied to (S0, L0)) is not the solution: its mean is
    ! biased, while their eq. 7 used step by step converges
    subroutine check_quan_guan()
        integer, parameter :: np = 200000, np7 = 40000, ns = 250
        type(pil_params) :: p
        real(dp) :: t, zs, zl, a, b, x6, s7, l7, exact, m6, v6, m7, v7, h, al, be, z1
        integer :: i, k

        p = base()
        p%lam = 2
        p%ss = 0.6_dp
        p%sl = 0.3_dp
        p%mu = 0.05_dp
        t = 1
        exact = 3*exp(-p%lam*t) + 4*p%lam*(exp(p%mu*t) - exp(-p%lam*t))/(p%lam + p%mu)
        m6 = 0
        v6 = 0
        m7 = 0
        v7 = 0
        h = t/ns
        do i = 1, np
            z1 = gauss()
            zl = gauss()
            zs = p%rho*zl + sqrt(1 - p%rho**2)*z1
            a = (-p%lam - 0.5_dp*p%ss**2)*t + p%ss*sqrt(t)*zs
            b = (p%mu - 0.5_dp*p%sl**2)*t + p%sl*sqrt(t)*zl
            x6 = exp(a)*3 + p%lam*t*(exp(b) - exp(a))/(b - a)*4
            m6 = m6 + x6
            v6 = v6 + x6*x6
            if (i > np7) cycle
            s7 = 3
            l7 = 4
            do k = 1, ns
                z1 = gauss()
                zl = gauss()
                zs = p%rho*zl + sqrt(1 - p%rho**2)*z1
                al = (-p%lam - 0.5_dp*p%ss**2)*h + p%ss*sqrt(h)*zs
                be = (p%mu - 0.5_dp*p%sl**2)*h + p%sl*sqrt(h)*zl
                s7 = exp(al)*s7 + p%lam*h*(exp(be) - exp(al))/(be - al)*l7
                l7 = exp(be)*l7
            end do
            m7 = m7 + s7
            v7 = v7 + s7*s7
        end do
        m6 = m6/np
        v6 = sqrt((v6/np - m6**2)/np)
        m7 = m7/np7
        v7 = sqrt((v7/np7 - m7**2)/np7)
        print '(a,f8.4,a,f8.4,a,f7.4,a,f8.4,a,f7.4,a)', 'Quan-Guan: E S_1 exact', exact, '; eq. 6', m6, ' (se', v6, &
            '); eq. 7 in 250 steps', m7, ' (se', v7, ')'
        call expect(abs(m6 - exact) > 10*v6, 'eq. 6 biased')
        call expect(abs(m7 - exact) < 4*v7, 'eq. 7 stepwise unbiased')
    end subroutine check_quan_guan

    ! simulate ten years of daily prices of five constant-maturity contracts
    ! under P (four substeps a day), add measurement noise, fit from a
    ! displaced start and compare
    subroutine check_recovery()
        integer, parameter :: n = 2520, m = 5, sub = 4
        real(dp), parameter :: taus(m) = [0.1_dp, 0.3_dp, 0.6_dp, 1.0_dp, 2.0_dp], me = 0.003_dp
        type(pil_params) :: p, st(2)
        type(s97_panel) :: pn
        type(pil_result) :: res
        real(dp) :: s, l, dt, zs, zl, z1, truth(2, n), state(2, n), ll(n), errs, errl
        real(dp), allocatable :: tv(:)
        logical :: use(m), ok
        integer :: i, j, k

        p = base()
        allocate(p%me(m))
        p%me = me
        pn%n = n
        pn%m = m
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, m), pn%tdel(n, m), pn%y(n, m))
        pn%date = '2000-01-01'
        pn%r = 0
        dt = 1.0_dp/252
        s = 3
        l = 3.2_dp
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)*dt
            if (i > 1) then
                do k = 1, sub
                    z1 = gauss()
                    zl = gauss()
                    zs = p%rho*zl + sqrt(1 - p%rho**2)*z1
                    call pil_step(p%lam, p%lam, p%mu, p%ss, p%sl, dt/sub, zs, zl, s, l)
                end do
            end if
            truth(:, i) = [s, l]
            do j = 1, m
                pn%tau(i, j) = taus(j)
                pn%tdel(i, j) = pn%t(i) + taus(j)
                pn%y(i, j) = log(pil_futures(p, s, l, taus(j), 0.0_dp)) + me*gauss()
            end do
        end do
        use = .true.
        st = p
        st(1)%lam = 1
        st(1)%ss = 0.3_dp
        st(1)%sl = 0.4_dp
        st(1)%rho = 0
        st(1)%pi = 0
        st(1)%mus = 0
        st(1)%mu = 0
        st(1)%me = 0.01_dp
        st(2) = st(1)
        st(2)%lam = 6
        call pil_fit(pn, st, use, res)
        call pil_filter(res%p, pn, use, ll, ok, state)
        errs = sqrt(sum((state(1, :)/truth(1, :) - 1)**2)/n)
        ! the scale of L is identified only through lambda/(kappa + mu*)
        errl = sqrt(sum((state(2, :)*res%p%lam/(res%p%lam + res%p%pi + res%p%mus) &
            /(truth(2, :)*p%lam/(p%lam + p%pi + p%mus)) - 1)**2)/n)
        tv = pil_vector(p)
        print '(a,f12.2,a,i0,a,l1)', 'recovery: log-likelihood', res%loglik, ', iterations ', res%iterations, &
            ', converged ', res%converged
        print '(a)', '   parameter     true   estimate     s.e.'
        do k = 1, 7
            print '(3x,a8,3f10.4)', res%names(k), tv(k), res%value(k), res%se(k)
        end do
        print '(a,5f8.4)', '   me     ', res%p%me
        print '(a,f7.4,a,f7.4)', '   filtered factors: relative RMS error S', errs, ', lambda L/(kappa + mu*)', errl
        call expect(ok .and. all(res%se(1:7) > 0), 'recovery fit')
        do k = 1, 4
            call expect(abs(res%value(k) - tv(k)) < 4*res%se(k) .and. res%se(k) < 0.25_dp*tv(k), &
                'recovery of '//trim(res%names(k)))
        end do
        call expect(abs(res%value(6) - tv(6)) < 4*res%se(6), 'recovery of pi')
        call expect(abs(res%value(7) - tv(7)) < 4*res%se(7), 'recovery of mu*')
        call expect(all(abs(res%p%me/me - 1) < 0.1_dp), 'recovery of measurement s.d.')
        call expect(errs < 0.01_dp .and. errl < 0.01_dp, 'filtered factors')
    end subroutine check_recovery
end program test_pilipovic

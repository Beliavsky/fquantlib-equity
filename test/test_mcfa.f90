! Tests of qf_mcfa: futures coefficients by eigen-decomposition against the
! augmented matrix exponential (real and complex eigenvalues, with a
! seasonal), continuity at a defective drift matrix, the nesting of
! Gibson-Schwartz (model 2 of qf_schwartz97) when all feedbacks are zero,
! and recovery of parameters, including the feedbacks, from a simulated
! weekly panel.
program test_mcfa
    use qf_equity, only: dp
    use qf_mcfa
    use qf_schwartz97, only: s97_params, s97_log_futures
    implicit none
    logical :: pass
    real(dp) :: p0(mc_np)
    real(dp), parameter :: rate = 0.04_dp

    pass = .true.
    p0 = base_params()
    call expect(mcfa_valid(p0), 'base parameters valid')
    call check_eigen()
    call check_defective()
    call check_gs()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_mcfa: FAILED'
        error stop 1
    end if
    print '(a)', 'test_mcfa: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    ! close to their Table 1, panel A (WTI and heating oil), smaller seasonal
    function base_params() result(p)
        real(dp) :: p(mc_np)

        p = 0
        p(mc_b11q:mc_b22q) = [-0.663_dp, 0.609_dp, 1.921_dp, -2.888_dp]
        p(mc_a12) = 0.010_dp
        p(mc_a21) = -0.327_dp
        p(mc_k1) = 1.324_dp
        p(mc_k2) = 0.240_dp
        p(mc_chi1q) = 0.134_dp
        p(mc_chi2q) = -1.811_dp
        p(mc_s1:mc_s1 + 3) = [0.367_dp, 0.352_dp, 0.372_dp, 0.175_dp]
        p(mc_rho12:mc_rho34) = [0.772_dp, 0.837_dp, 0.092_dp, 0.680_dp, -0.179_dp, 0.004_dp]
        p(mc_b11p:mc_b22p) = [-0.472_dp, 0.669_dp, 2.546_dp, -2.188_dp]
        p(mc_mu1p) = -0.212_dp
        p(mc_mu2p) = -0.072_dp
        p(mc_chi1p) = 0.288_dp
        p(mc_chi2p) = -2.798_dp
        p(mc_sc2) = 0.5_dp
        p(mc_ss2) = 0.3_dp
        p(mc_e) = 0.01_dp
    end function base_params

    subroutine check_eigen()
        type(mcfa_eigen) :: e
        real(dp) :: p(mc_np), d1, g1(4), d2, g2(4), err, y(4)
        real(dp), parameter :: taus(5) = [0.02_dp, 0.3_dp, 1.0_dp, 2.5_dp, 6.0_dp]
        integer :: c, i, k
        logical :: complex_seen

        err = 0
        complex_seen = .false.
        y = [3.5_dp, 0.6_dp, 1.2_dp, -1.5_dp]
        do c = 1, 3
            p = p0
            if (c == 2) p(mc_b12q:mc_b21q) = [-2.0_dp, 1.5_dp]     ! complex eigenvalues of B_Q
            if (c == 3) then
                p(mc_sc1) = -0.4_dp
                p(mc_ss1) = 0.7_dp
                p(mc_b11q:mc_b22q) = [0.1_dp, 0.0_dp, 0.0_dp, -0.3_dp]   ! diagonal, one explosive
            end if
            call mcfa_eig(p, rate, e)
            call expect(e%ok, 'eigen-decomposition available')
            if (any(abs(aimag(e%lam)) > 1.0e-8_dp)) complex_seen = .true.
            do k = 1, 2
                do i = 1, size(taus)
                    call mcfa_futures_coef(p, rate, e, k, 2003.37_dp, taus(i), d1, g1)
                    call mcfa_futures_ref(p, rate, k, 2003.37_dp, taus(i), d2, g2)
                    err = max(err, abs(d1 + dot_product(g1, y) - d2 - dot_product(g2, y)))
                end do
            end do
        end do
        print '(a,es10.2)', 'eigen-decomposition against augmented exponential, max error in ln F ', err
        call expect(err < 1.0e-9_dp, 'eigen and augmented futures agree')
        call expect(complex_seen, 'complex eigenvalue case exercised')
    end subroutine check_eigen

    ! k1 equal to minus an eigenvalue of B_Q: the eigenvector matrix is
    ! singular, the reference path is used, and nearby values agree with it.
    subroutine check_defective()
        type(mcfa_eigen) :: e, e2
        real(dp) :: p(mc_np), q(mc_np), d1, g1(4), d2, g2(4), y(4), err
        integer :: i

        p = p0
        p(mc_b12q) = 0
        p(mc_b11q) = -p(mc_k1)                   ! B_Q eigenvalue -k1
        call mcfa_eig(p, rate, e)
        call expect(.not. e%ok, 'defective case detected')
        q = p
        q(mc_k1) = p(mc_k1)*(1 + 1.0e-5_dp)
        call mcfa_eig(q, rate, e2)
        y = [3.5_dp, 0.6_dp, 1.2_dp, -1.5_dp]
        err = 0
        do i = 1, 4
            call mcfa_futures_coef(p, rate, e, 1, 2001.0_dp, 0.5_dp*i, d1, g1)
            call mcfa_futures_coef(q, rate, e2, 1, 2001.0_dp, 0.5_dp*i, d2, g2)
            err = max(err, abs(d1 + dot_product(g1, y) - d2 - dot_product(g2, y)))
        end do
        print '(a,l2,a,es10.2)', 'defective drift: eigen path ok =', e%ok, '; jump to k1(1 + 1e-5) ', err
        call expect(err < 1.0e-4_dp, 'continuity at a defective drift matrix')
    end subroutine check_defective

    subroutine check_gs()
        type(mcfa_eigen) :: e
        type(s97_params) :: s
        real(dp) :: p(mc_np), d, g(4), y(4), err, lf
        integer :: i, k

        p = p0
        p(mc_b11q:mc_b22q) = 0
        p(mc_a12) = 0
        p(mc_a21) = 0
        p(mc_sc2) = 0
        p(mc_ss2) = 0
        call mcfa_eig(p, rate, e)
        y = [3.5_dp, 0.6_dp, 0.08_dp, 0.03_dp]
        err = 0
        do k = 1, 2
            s%model = 2
            s%rate = rate
            s%kappa = p(mc_k1 + k - 1)
            s%alpha = p(mc_chi1q + k - 1)/s%kappa
            s%lambda = 0
            s%sigma1 = p(mc_s1 + k - 1)
            s%sigma2 = p(mc_s1 + k + 1)
            s%rho = merge(p(mc_rho13), p(mc_rho24), k == 1)
            do i = 1, 5
                call mcfa_futures_coef(p, rate, e, k, 2000.0_dp, 0.4_dp*i, d, g)
                lf = s97_log_futures(s, [y(k), y(k + 2)], 0.4_dp*i, 2000.0_dp + 0.4_dp*i, rate)
                err = max(err, abs(d + dot_product(g, y) - lf))
            end do
        end do
        print '(a,es10.2)', 'zero feedbacks against Gibson-Schwartz (qf_schwartz97 model 2), max error ', err
        call expect(err < 1.0e-10_dp, 'Gibson-Schwartz nesting')
    end subroutine check_gs

    subroutine check_recovery()
        type(mcfa_data) :: dat
        type(mcfa_result) :: res, res0
        type(mcfa_eigen) :: e
        real(dp) :: p(mc_np), c(4), tt(4, 4), q(4, 4), l(4, 4), y(4), z4(4), u(8), d, g(4), dt, ltrue, s(mc_np), &
            db(2), ed(2), md(2)
        logical :: free(mc_np)
        integer :: i, j, n
        real(dp), parameter :: mons(4) = [1.0_dp, 4.0_dp, 8.0_dp, 12.0_dp]

        call random_seed_fixed()
        p = p0
        p(mc_sc2) = 0
        p(mc_ss2) = 0
        p(mc_e) = 0.005_dp
        n = 500
        dt = 7/365.25_dp
        dat%n = n
        dat%ns = 8
        dat%r = rate
        allocate(dat%date(n), dat%t(n), dat%tau(n, 8), dat%lf(n, 8))
        dat%com = [1, 1, 1, 1, 2, 2, 2, 2]
        dat%date = '2000-01-01'
        call mcfa_eig(p, rate, e)
        y = [3.5_dp, 0.6_dp, 0.0_dp, 0.0_dp]
        ! eta with delta = 0.03 at the start: -B x - A eta = 0.03
        y(3:4) = solve(reshape([-1.0_dp, p(mc_a21), p(mc_a12), -1.0_dp], [2, 2]), &
            -0.03_dp - matmul(reshape([p(mc_b11q), p(mc_b21q), p(mc_b12q), p(mc_b22q)], [2, 2]), y(1:2)))
        do i = 1, n
            dat%t(i) = 2000 + (i - 1)*dt
            if (i > 1) then
                call mcfa_transition(p, rate, dat%t(i - 1), dt, c, tt, q)
                l = chol4(q)
                call normals(z4)
                y = c + matmul(tt, y) + matmul(l, z4)
            end if
            call normals(u)
            do j = 1, 8
                dat%tau(i, j) = (mons(mod(j - 1, 4) + 1) - 0.5_dp)/12 - mod(i, 4)*dt
                dat%tau(i, j) = max(dat%tau(i, j), 0.01_dp)
                call mcfa_futures_coef(p, rate, e, dat%com(j), dat%t(i), dat%tau(i, j), d, g)
                dat%lf(i, j) = d + dot_product(g, y) + p(mc_e)*u(j)
            end do
        end do
        ltrue = mcfa_loglik(p, dat)
        free = .true.
        free(mc_sc1:mc_ss2) = .false.
        ! start: feedbacks and scales moved, mean curve kept
        dat%xbar = [3.5_dp, 0.6_dp]
        call mcfa_get_means(p, dat%xbar, db, ed, md)
        s = p
        s(mc_b12q) = 0.55_dp
        s(mc_b21q) = 1.75_dp
        s(mc_b12p) = 0.55_dp
        s(mc_b21p) = 2.2_dp
        s(mc_s1:mc_s1 + 3) = 1.05_dp*p(mc_s1:mc_s1 + 3)
        call mcfa_set_means(s, dat%xbar, db, ed, md)
        print '(a,2f14.3)', '  loglik at the start and at the truth ', mcfa_loglik(s, dat), ltrue
        call mcfa_fit(dat, reshape(s, [mc_np, 1]), free, res)
        print '(a,2f14.3,a,l1,a,i0)', 'recovery: loglik at the estimate and at the truth ', res%loglik, ltrue, &
            '  converged ', res%converged, '  iterations ', res%iterations
        print '(a,4(f8.3," (",f6.3,")"))', '  b12Q, b21Q, a21, b21P estimates (se): ', res%p(mc_b12q), &
            res%se(mc_b12q), res%p(mc_b21q), res%se(mc_b21q), res%p(mc_a21), res%se(mc_a21), res%p(mc_b21p), &
            res%se(mc_b21p)
        print '(a,4f8.3)', '  truth:                                 ', p(mc_b12q), p(mc_b21q), p(mc_a21), p(mc_b21p)
        call expect(res%loglik >= ltrue - 1.0e-3_dp, 'recovery: loglik at the estimate >= at the truth')
        do j = 1, 2
            i = merge(mc_b12q, mc_b21q, j == 1)
            call expect(abs(res%p(i) - p(i)) < 4*res%se(i) .and. res%se(i) > 0, 'recovery: '//trim(mc_names(i))// &
                ' within 4 se')
        end do
        ! the correlated-CCD restriction (no cross feedbacks) must be rejected
        free([mc_b12q, mc_b21q, mc_b12p, mc_b21p, mc_a12, mc_a21]) = .false.
        s = res%p
        call mcfa_get_means(s, dat%xbar, db, ed, md)
        s([mc_b12q, mc_b21q, mc_b12p, mc_b21p, mc_a12, mc_a21]) = 0
        call mcfa_set_means(s, dat%xbar, db, ed, md)
        call mcfa_fit(dat, reshape(s, [mc_np, 1]), free, res0)
        print '(a,f12.1)', '  LR of no cross feedbacks (6 df): ', 2*(res%loglik - res0%loglik)
        call expect(2*(res%loglik - res0%loglik) > 16.81_dp, 'recovery: no-feedback restriction rejected')
    end subroutine check_recovery

    pure function solve(m, b) result(x)
        real(dp), intent(in) :: m(2, 2), b(2)
        real(dp) :: x(2), det

        det = m(1, 1)*m(2, 2) - m(1, 2)*m(2, 1)
        x = [m(2, 2)*b(1) - m(1, 2)*b(2), -m(2, 1)*b(1) + m(1, 1)*b(2)]/det
    end function solve

    function chol4(a) result(l)
        real(dp), intent(in) :: a(4, 4)
        real(dp) :: l(4, 4)
        integer :: i, j

        l = 0
        do j = 1, 4
            l(j, j) = sqrt(max(a(j, j) - sum(l(j, 1:j - 1)**2), 0.0_dp))
            do i = j + 1, 4
                if (l(j, j) > 0) l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end function chol4

    subroutine random_seed_fixed()
        integer :: n
        integer, allocatable :: s(:)
        call random_seed(size=n)
        allocate(s(n))
        s = 20130501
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

end program test_mcfa

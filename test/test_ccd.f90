! Tests of qf_ccd: closed-form futures prices against the risk-neutral
! moments by matrix exponential, the nesting of Schwartz (1997) model 3,
! Vasicek yields against an augmented-state moment calculation, the exact
! transition against the Ornstein-Uhlenbeck closed form, and recovery of
! parameters from a simulated weekly panel.
program test_ccd
    use qf_equity, only: dp
    use qf_ccd
    use qf_schwartz97, only: s97_params, s97_log_futures
    implicit none
    logical :: pass
    real(dp), allocatable :: p0(:)
    integer, parameter :: nf = 5, ny = 4

    pass = .true.
    p0 = base_params()
    call check_futures()
    call check_nesting()
    call check_yields()
    call check_transition()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_ccd: FAILED'
        error stop 1
    end if
    print '(a)', 'test_ccd: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    function base_params() result(p)
        real(dp), allocatable :: p(:)

        allocate(p(ccd_ncore + nf + ny))
        p(ccd_kr) = 0.3_dp
        p(ccd_thr) = 0.05_dp
        p(ccd_sr) = 0.012_dp
        p(ccd_kd) = 1.5_dp
        p(ccd_thd) = -1.9_dp
        p(ccd_sd) = 0.35_dp
        p(ccd_alr) = 0.4_dp
        p(ccd_alx) = 0.5_dp
        p(ccd_sx) = 0.30_dp
        p(ccd_rho1) = 0.6_dp
        p(ccd_rho2) = 0.1_dp
        p(ccd_rho3) = -0.1_dp
        p(ccd_lam0:ccd_lam0 + 2) = [0.0_dp, 0.1_dp, 1.95_dp]
        p(ccd_lrr) = 0
        p(ccd_ldd) = 0.2_dp
        p(ccd_lxr) = 0
        p(ccd_lxd) = 0.1_dp
        p(ccd_lxx) = -0.5_dp
        p(ccd_ncore + 1:ccd_ncore + nf) = 0.005_dp
        p(ccd_ncore + nf + 1:) = 0.001_dp
    end function base_params

    subroutine check_futures()
        real(dp) :: d, z(3), mean(3), cov(3, 3), z0(3), err, taus(4), lf
        real(dp), allocatable :: p(:)
        integer :: i, k

        taus = [0.05_dp, 0.5_dp, 2.0_dp, 6.0_dp]
        err = 0
        do k = 1, 3
            p = p0
            if (k == 2) p(ccd_alx) = 1.5_dp              ! alx = kd: the apart() guard
            if (k == 3) p(ccd_alx) = -0.2_dp             ! explosive under Q
            do i = 1, size(taus)
                call ccd_futures_coef(p, taus(i), d, z)
                z0 = [0.04_dp, -1.7_dp, 3.9_dp]
                call ccd_q_moments(p, z0, taus(i), mean, cov)
                lf = mean(3) + 0.5_dp*cov(3, 3)
                err = max(err, abs(d + dot_product(z, z0) - lf))
                z0 = [0.08_dp, -2.2_dp, 4.4_dp]
                call ccd_q_moments(p, z0, taus(i), mean, cov)
                lf = mean(3) + 0.5_dp*cov(3, 3)
                err = max(err, abs(d + dot_product(z, z0) - lf))
            end do
        end do
        print '(a,es10.2)', 'closed-form ln F against matrix-exponential moments, max error ', err
        call expect(err < 1.0e-6_dp, 'futures closed form')
    end subroutine check_futures

    subroutine check_nesting()
        type(s97_params) :: q
        real(dp), allocatable :: p(:)
        real(dp) :: d, z(3), err, x(2), r, tau
        integer :: i

        p = p0
        p(ccd_alr) = 0
        p(ccd_alx) = 0
        p(ccd_thd) = 0.06_dp
        q%model = 3
        q%kappa = p(ccd_kd)
        q%alpha = p(ccd_thd)
        q%lambda = 0
        q%sigma1 = p(ccd_sx)
        q%sigma2 = p(ccd_sd)
        q%rho = p(ccd_rho1)
        q%a_r = p(ccd_kr)
        q%m_r = p(ccd_thr)
        q%sigma3 = p(ccd_sr)
        q%rho13 = p(ccd_rho3)
        q%rho23 = p(ccd_rho2)
        err = 0
        x = [3.9_dp, 0.03_dp]
        r = 0.045_dp
        do i = 1, 6
            tau = 0.1_dp*3**(i - 1)
            call ccd_futures_coef(p, tau, d, z)
            err = max(err, abs(d + dot_product(z, [r, x(2), x(1)]) - s97_log_futures(q, x, tau, 0.0_dp, r)))
        end do
        print '(a,es10.2)', 'alr = alx = 0 against Schwartz (1997) model 3, max error ', err
        call expect(err < 1.0e-9_dp, 'nesting of Schwartz model 3')
    end subroutine check_nesting

    ! yield from the moments of (r, int r) by matrix exponential
    subroutine check_yields()
        real(dp) :: d, z(3), m(4, 4), e(3, 3), m6(4, 4), e6(4, 4), t2(2, 2), c2(2), q2(2, 2), err, tau, r0, y
        real(dp), parameter :: taus(4) = [0.25_dp, 1.0_dp, 5.0_dp, 20.0_dp]
        integer :: i

        err = 0
        r0 = 0.03_dp
        do i = 1, 4
            tau = taus(i)
            ! drift of (r, I): (kr thr - kr r, r)
            m = 0
            m(1, 1) = -p0(ccd_kr)*tau
            m(2, 1) = tau
            m(1, 3) = p0(ccd_kr)*p0(ccd_thr)*tau
            e = ccd_expm(m(1:3, 1:3))
            t2 = e(1:2, 1:2)
            c2 = e(1:2, 3)
            m6 = 0
            m6(1:2, 1:2) = -m(1:2, 1:2)
            m6(1, 3) = p0(ccd_sr)**2*tau
            m6(3:4, 3:4) = transpose(m(1:2, 1:2))
            e6 = ccd_expm(m6(1:4, 1:4))
            q2 = matmul(t2, e6(1:2, 3:4))
            y = (c2(2) + t2(2, 1)*r0 - 0.5_dp*q2(2, 2))/tau
            call ccd_yield_coef(p0, tau, d, z)
            err = max(err, abs(d + z(1)*r0 - y))
        end do
        print '(a,es10.2)', 'Vasicek yields against moments of the integrated rate, max error ', err
        call expect(err < 1.0e-10_dp, 'Vasicek yields')
    end subroutine check_yields

    subroutine check_transition()
        real(dp) :: c(3), t(3, 3), q(3, 3), dt, kr, v, err
        real(dp), allocatable :: p(:)

        dt = 7/365.25_dp
        call ccd_transition(p0, dt, c, t, q)
        kr = p0(ccd_kr) - p0(ccd_lrr)
        v = p0(ccd_sr)**2*(1 - exp(-2*kr*dt))/(2*kr)
        err = abs(q(1, 1) - v)/v + abs(t(1, 1) - exp(-kr*dt))
        err = err + abs(c(1) - (p0(ccd_kr)*p0(ccd_thr) + p0(ccd_lam0))*(1 - exp(-kr*dt))/kr)
        print '(a,es10.2)', 'transition of r against the OU closed form, error ', err
        call expect(err < 1.0e-12_dp, 'OU transition')
        ! no risk premia: physical = risk-neutral
        p = p0
        p(ccd_lam0:ccd_lxx) = 0
        call ccd_transition(p, 0.3_dp, c, t, q)
        block
            real(dp) :: c2(3), t2(3, 3), q2(3, 3)
            call ccd_transition(p, 0.3_dp, c2, t2, q2, physical=.false.)
            call expect(maxval(abs(c - c2)) + maxval(abs(t - t2)) + maxval(abs(q - q2)) < 1.0e-14_dp, &
                'lam = 0 gives P = Q')
        end block
    end subroutine check_transition

    subroutine check_recovery()
        type(ccd_data) :: dat
        type(ccd_result) :: res, res0
        real(dp) :: c(3), t(3, 3), q(3, 3), l(3, 3), zst(3), e(3), dd, zz(3), u(nf + ny), dt, ltrue
        logical, allocatable :: free(:)
        integer :: i, j, n
        real(dp), parameter :: mons(nf) = [1.0_dp, 3.0_dp, 6.0_dp, 12.0_dp, 18.0_dp]

        call random_seed_fixed()
        n = 520
        dt = 7/365.25_dp
        dat%n = n
        dat%nf = nf
        dat%ny = ny
        allocate(dat%date(n), dat%t(n), dat%tau(n, nf), dat%lf(n, nf), dat%y(n, ny))
        dat%date = '2000-01-01'
        dat%ymat = [0.25_dp, 0.5_dp, 1.0_dp, 5.0_dp]
        call ccd_transition(p0, dt, c, t, q)
        l = chol3(q)
        zst = [0.05_dp, -1.85_dp, 3.9_dp]
        do i = 1, n
            dat%t(i) = 2000 + (i - 1)*dt
            if (i > 1) then
                call normals(e)
                zst = c + matmul(t, zst) + matmul(l, e)
            end if
            call normals(u)
            do j = 1, nf
                dat%tau(i, j) = (mons(j) - 0.5_dp)/12 - mod(i, 4)*dt
                dat%tau(i, j) = max(dat%tau(i, j), 0.01_dp)
                call ccd_futures_coef(p0, dat%tau(i, j), dd, zz)
                dat%lf(i, j) = dd + dot_product(zz, zst) + p0(ccd_ncore + j)*u(j)
            end do
            do j = 1, ny
                call ccd_yield_coef(p0, dat%ymat(j), dd, zz)
                dat%y(i, j) = dd + dot_product(zz, zst) + p0(ccd_ncore + nf + j)*u(nf + j)
            end do
        end do
        ltrue = ccd_loglik(p0, dat)
        allocate(free(size(p0)))
        free = .true.
        call ccd_fit(dat, reshape(perturbed(p0), [size(p0), 1]), free, res)
        print '(a,2f14.3,a,l1)', 'recovery: loglik at the estimate and at the truth ', res%loglik, ltrue, &
            '  converged ', res%converged
        print '(a,3(f8.3," (",f6.3,")"))', '  alx, alr, lxx estimates (se): ', res%p(ccd_alx), res%se(ccd_alx), &
            res%p(ccd_alr), res%se(ccd_alr), res%p(ccd_lxx), res%se(ccd_lxx)
        print '(a,3f8.3)', '  truth:                         ', p0(ccd_alx), p0(ccd_alr), p0(ccd_lxx)
        call expect(res%loglik >= ltrue - 1.0e-3_dp, 'recovery: loglik at the estimate >= at the truth')
        call expect(abs(res%p(ccd_alx) - p0(ccd_alx)) < 4*res%se(ccd_alx) .and. res%se(ccd_alx) > 0, &
            'recovery: alx within 4 se')
        call expect(abs(res%p(ccd_alr) - p0(ccd_alr)) < 4*res%se(ccd_alr) .and. res%se(ccd_alr) > 0, &
            'recovery: alr within 4 se')
        ! the alx = alr = 0 restriction must be rejected
        free(ccd_alx) = .false.
        free(ccd_alr) = .false.
        block
            real(dp), allocatable :: s(:)
            s = res%p
            s(ccd_alx) = 0
            s(ccd_alr) = 0
            s(ccd_thd) = 0.05_dp
            call ccd_fit(dat, reshape(s, [size(s), 1]), free, res0)
        end block
        print '(a,f12.1)', '  LR of alx = alr = 0: ', 2*(res%loglik - res0%loglik)
        call expect(2*(res%loglik - res0%loglik) > 13.8_dp, 'recovery: alx = alr = 0 rejected')
    end subroutine check_recovery

    function perturbed(p) result(q)
        real(dp), intent(in) :: p(:)
        real(dp) :: q(size(p))

        q = p
        q(ccd_alx) = 0.8_dp*p(ccd_alx)
        q(ccd_thd) = p(ccd_thd)*0.8_dp
        q(ccd_kd) = 1.2_dp*p(ccd_kd)
        q(ccd_sx) = 1.1_dp*p(ccd_sx)
        q(ccd_lxx) = 0
        q(ccd_lam0 + 2) = 0
    end function perturbed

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

    subroutine random_seed_fixed()
        integer :: n
        integer, allocatable :: s(:)
        call random_seed(size=n)
        allocate(s(n))
        s = 20011111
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

end program test_ccd

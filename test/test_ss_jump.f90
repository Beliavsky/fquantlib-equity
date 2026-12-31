! Tests of qf_ss_jump: the jump term of the futures price against the
! paper's closed form, the filter without jumps against the generic Kalman
! filter, the Gaussian-sum filter with jumps and with volatility regimes
! against a particle filter, and recovery of parameters and jump dates
! from a simulated panel.
program test_ss_jump
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel
    use qf_kalman, only: kalman_predict, kalman_update
    use qf_ss_jump
    implicit none
    logical :: pass
    integer :: seed_size
    integer, allocatable :: seed(:)

    pass = .true.
    call random_seed(size=seed_size)
    allocate(seed(seed_size))
    seed = 20261228
    call random_seed(put=seed)
    call check_closed_form()
    call check_kalman()
    call check_particle(ssj_gauss, ssj_gauss, 1, 'Gaussian x and p jumps')
    call check_particle(ssj_dexp, ssj_none, 1, 'double-exponential x jumps')
    call check_particle(ssj_none, ssj_none, 2, 'volatility regimes')
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_ss_jump: FAILED'
        error stop 1
    end if
    print '(a)', 'test_ss_jump: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    function base_params(m) result(p)
        integer, intent(in) :: m
        type(ssj_params) :: p
        p%k = 1.5_dp
        p%sx = 0.3_dp
        p%sp = 0.2_dp
        p%rho = 0.3_dp
        p%eta = 0.01_dp
        p%phi = 0.05_dp
        p%mus = 0.02_dp
        allocate(p%me(m))
        p%me = 0.002_dp
    end function base_params

    ! daily dates, constant maturities
    function make_panel(n, taus) result(pn)
        integer, intent(in) :: n
        real(dp), intent(in) :: taus(:)
        type(s97_panel) :: pn
        integer :: i
        pn%n = n
        pn%m = size(taus)
        allocate(pn%date(n), pn%t(n), pn%r(n), pn%tau(n, pn%m), pn%tdel(n, pn%m), pn%y(n, pn%m))
        do i = 1, n
            pn%t(i) = 2000 + (i - 1)/252.0_dp
            pn%tau(i, :) = taus
            pn%tdel(i, :) = pn%t(i) + taus
            write(pn%date(i), '(i10)') i
        end do
        pn%r = 0
        pn%y = 0
    end function make_panel

    subroutine check_closed_form()
        type(ssj_params) :: p
        real(dp) :: tau, q, c, err
        integer :: i

        p = base_params(1)
        p%xjump = ssj_dexp
        p%psi = 0.3_dp
        p%alpha = 12
        err = 0
        do i = 1, 6
            tau = 0.25_dp*i
            q = ssj_xjump_integral(p, tau)
            c = ssj_dexp_closed(p%k, tau, p%psi, p%alpha)
            err = max(err, abs(q - c))
        end do
        print '(a,es10.2)', 'double-exponential jump term: max |quadrature - closed form| ', err
        call expect(err < 1.0e-10_dp, 'double-exponential jump term')
    end subroutine check_closed_form

    ! no jumps, one regime: the generic Kalman filter (qf_kalman)
    subroutine check_kalman()
        type(ssj_params) :: p
        type(s97_panel) :: pn
        real(dp) :: ll(300), jx(300), jp(300), st(2, 300), a(2), pc(2, 2), c(2), t(2, 2), q(2, 2), d(3), z(3, 2), &
            h(3), lli, total, dt, ek
        integer :: i, j, nobs
        logical :: ok

        p = base_params(3)
        pn = make_panel(300, [0.1_dp, 0.5_dp, 1.0_dp])
        call ssj_simulate(p, pn, 0.0_dp, 4.0_dp, jx, jp, st)
        pn%y(50, 2) = ieee_nan()
        call ssj_filter(p, pn, [.true., .true., .true.], ll, ok)
        h = p%me**2
        a = [0.0_dp, pn%y(1, 1) - ssj_log_futures_c(p, pn%tau(1, 1), pn%tdel(1, 1))]
        pc = reshape([p%sx**2/(2*p%k) + 0.01_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2])
        total = 0
        do i = 1, pn%n
            if (i > 1) then
                dt = pn%t(i) - pn%t(i - 1)
                ek = exp(-p%k*dt)
                c = [0.0_dp, p%eta*dt]
                t = reshape([ek, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2])
                q(1, 1) = p%sx**2*(1 - exp(-2*p%k*dt))/(2*p%k)
                q(1, 2) = p%rho*p%sx*p%sp*(1 - ek)/p%k
                q(2, 1) = q(1, 2)
                q(2, 2) = p%sp**2*dt
                call kalman_predict(a, pc, c, t, q)
            end if
            do j = 1, 3
                d(j) = ssj_log_futures_c(p, pn%tau(i, j), pn%tdel(i, j))
                z(j, :) = [exp(-p%k*pn%tau(i, j)), 1.0_dp]
            end do
            call kalman_update(a, pc, pn%y(i, :), d, z, h, lli, nobs)
            if (i > 1) total = total + lli
        end do
        print '(a,2f14.6)', 'no jumps: Gaussian-sum filter and qf_kalman log-likelihoods ', sum(ll), total
        call expect(ok .and. abs(sum(ll) - total) < 1.0e-8_dp*abs(total), 'filter without jumps = Kalman filter')
    end subroutine check_kalman

    real(dp) function ieee_nan()
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        ieee_nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function ieee_nan

    real(dp) function gauss()
        real(dp) :: u1, u2
        call random_number(u1)
        call random_number(u2)
        gauss = sqrt(-2*log(1 - u1))*cos(6.283185307179586_dp*u2)
    end function gauss

    ! the Gaussian-sum filter against a bootstrap particle filter (several
    ! independent runs give the particle filter's own noise)
    subroutine check_particle(xk, pk, nreg, label)
        integer, intent(in) :: xk, pk, nreg
        character(len=*), intent(in) :: label
        integer, parameter :: nt = 120, np = 50000, nrun = 4
        type(ssj_params) :: p
        type(s97_panel) :: pn
        real(dp) :: ll(nt), jx(nt), jp(nt), st(2, nt), pf(nrun), mean, sd, diff
        logical :: ok
        integer :: r

        p = base_params(3)
        p%me = 0.01_dp
        p%xjump = xk
        p%pjump = pk
        p%nreg = nreg
        p%lx = 25
        p%mx = -0.02_dp
        p%hx = 0.06_dp
        p%psi = 0.4_dp
        p%alpha = 15
        p%lp = 15
        p%mp = 0.01_dp
        p%hp = 0.04_dp
        p%s = 2.5_dp
        p%p11 = 0.97_dp
        p%p22 = 0.9_dp
        pn = make_panel(nt, [0.1_dp, 0.5_dp, 1.0_dp])
        call ssj_simulate(p, pn, 0.0_dp, 4.0_dp, jx, jp, st)
        call ssj_filter(p, pn, [.true., .true., .true.], ll, ok)
        do r = 1, nrun
            pf(r) = particle(p, pn, np)
        end do
        mean = sum(pf)/nrun
        sd = sqrt(sum((pf - mean)**2)/(nrun - 1))
        diff = sum(ll) - mean
        print '(3a,f12.3,a,f12.3,a,f7.3,a)', 'particle filter, ', label, ': Gaussian-sum', sum(ll), ', particle', mean, &
            ' (s.d. ', sd, ')'
        call expect(ok .and. abs(diff) < max(1.0_dp, 4*sd), 'Gaussian-sum filter vs particle filter, '//label)
    end subroutine check_particle

    real(dp) function particle(p, pn, np) result(total)
        type(ssj_params), intent(in) :: p
        type(s97_panel), intent(in) :: pn
        integer, intent(in) :: np
        real(dp), allocatable :: x(:), pp(:), w(:), xn(:), pnw(:), cw(:)
        integer, allocatable :: reg(:), rn(:)
        real(dp) :: a(2), pc(3), d(3), z(3), h(3), v, f, k1, k2, pz1, pz2, l11, l21, l22, e1, e2, dt, ek, q(3), &
            u, sr, cx, mx, lw, u0, jsz, wmax
        integer :: i, j, k, idx

        allocate(x(np), pp(np), w(np), xn(np), pnw(np), cw(np), reg(np), rn(np))
        h = p%me**2
        ! the exact Gaussian posterior after date 1 (as in the filter)
        a = [0.0_dp, pn%y(1, 1) - ssj_log_futures_c(p, pn%tau(1, 1), pn%tdel(1, 1))]
        pc = [p%sx**2/(2*p%k) + 0.01_dp, 0.0_dp, 1.0_dp]
        do j = 1, 3
            d(j) = ssj_log_futures_c(p, pn%tau(1, j), pn%tdel(1, j))
            z(j) = exp(-p%k*pn%tau(1, j))
            v = pn%y(1, j) - d(j) - z(j)*a(1) - a(2)
            pz1 = pc(1)*z(j) + pc(2)
            pz2 = pc(2)*z(j) + pc(3)
            f = z(j)*pz1 + pz2 + h(j)
            k1 = pz1/f
            k2 = pz2/f
            a = a + [k1, k2]*v
            pc = pc - [k1*pz1, k1*pz2, k2*pz2]
        end do
        l11 = sqrt(pc(1))
        l21 = pc(2)/l11
        l22 = sqrt(max(pc(3) - l21**2, 0.0_dp))
        do k = 1, np
            e1 = gauss()
            e2 = gauss()
            x(k) = a(1) + l11*e1
            pp(k) = a(2) + l21*e1 + l22*e2
            reg(k) = 1
            if (p%nreg == 2) then
                call random_number(u)
                if (u < (1 - p%p11)/(2 - p%p11 - p%p22)) reg(k) = 2
            end if
        end do
        cx = 0
        if (p%xjump == ssj_gauss) cx = p%lx*p%mx
        if (p%xjump == ssj_dexp) cx = p%lx*(2*p%psi - 1)/p%alpha
        total = 0
        do i = 2, pn%n
            dt = pn%t(i) - pn%t(i - 1)
            ek = exp(-p%k*dt)
            do j = 1, 3
                d(j) = ssj_log_futures_c(p, pn%tau(i, j), pn%tdel(i, j))
                z(j) = exp(-p%k*pn%tau(i, j))
            end do
            do k = 1, np
                if (p%nreg == 2) then
                    call random_number(u)
                    if (reg(k) == 1 .and. u > p%p11) then
                        reg(k) = 2
                    else if (reg(k) == 2 .and. u > p%p22) then
                        reg(k) = 1
                    end if
                end if
                sr = merge(1.0_dp, p%s, reg(k) == 1)
                q = sr**2*[p%sx**2*(1 - exp(-2*p%k*dt))/(2*p%k), p%rho*p%sx*p%sp*(1 - ek)/p%k, p%sp**2*dt]
                l11 = sqrt(q(1))
                l21 = q(2)/l11
                l22 = sqrt(max(q(3) - l21**2, 0.0_dp))
                e1 = gauss()
                e2 = gauss()
                x(k) = ek*x(k) - cx*(1 - ek)/p%k + l11*e1
                pp(k) = pp(k) + p%eta*dt + l21*e1 + l22*e2
                if (p%xjump /= ssj_none) then
                    call random_number(u)
                    if (u < 1 - exp(-p%lx*dt)) then
                        if (p%xjump == ssj_gauss) then
                            jsz = p%mx + p%hx*gauss()
                        else
                            call random_number(u)
                            call random_number(u0)
                            jsz = -log(1 - u0)/p%alpha
                            if (u >= p%psi) jsz = -jsz
                        end if
                        x(k) = x(k) + jsz
                    end if
                end if
                if (p%pjump /= ssj_none) then
                    call random_number(u)
                    if (u < 1 - exp(-p%lp*dt)) pp(k) = pp(k) + p%mp + p%hp*gauss()
                end if
                lw = 0
                do j = 1, 3
                    mx = pn%y(i, j) - d(j) - z(j)*x(k) - pp(k)
                    lw = lw - 0.5_dp*(1.8378770664093453_dp + log(h(j)) + mx*mx/h(j))
                end do
                w(k) = lw
            end do
            wmax = maxval(w)
            w = exp(w - wmax)
            total = total + wmax + log(sum(w)/np)
            ! systematic resampling
            cw(1) = w(1)
            do k = 2, np
                cw(k) = cw(k - 1) + w(k)
            end do
            cw = cw/cw(np)
            call random_number(u0)
            idx = 1
            do k = 1, np
                u = (k - 1 + u0)/np
                do while (cw(idx) < u .and. idx < np)
                    idx = idx + 1
                end do
                xn(k) = x(idx)
                pnw(k) = pp(idx)
                rn(k) = reg(idx)
            end do
            x = xn
            pp = pnw
            reg = rn
        end do
    end function particle

    ! simulate 10 years of daily prices with Gaussian jumps in both factors,
    ! fit from a perturbed start, check the estimates and the jump dates
    subroutine check_recovery()
        integer, parameter :: nt = 2520
        type(ssj_params) :: p, s0
        type(s97_panel) :: pn
        type(ssj_result) :: res
        real(dp) :: jx(nt), jp(nt), st(2, nt), ll(nt), px(nt), pp(nt)
        integer :: hitx, nbx, hitp, nbp, fx, fp, i
        logical :: ok

        p = base_params(5)
        p%xjump = ssj_gauss
        p%pjump = ssj_gauss
        p%lx = 6
        p%mx = -0.02_dp
        p%hx = 0.08_dp
        p%lp = 4
        p%mp = 0
        p%hp = 0.05_dp
        pn = make_panel(nt, [1.0_dp/12, 2.0_dp/12, 3.0_dp/12, 0.5_dp, 1.0_dp])
        call ssj_simulate(p, pn, 0.0_dp, 4.0_dp, jx, jp, st)
        s0 = p
        s0%k = 1.0_dp
        s0%sx = 0.4_dp
        s0%sp = 0.25_dp
        s0%lx = 10
        s0%hx = 0.05_dp
        s0%lp = 10
        s0%hp = 0.03_dp
        s0%me = 0.004_dp
        call ssj_fit(pn, [s0], [(.true., i = 1, 5)], res, no_se=.true.)
        print '(a,f12.2,a,f12.2,a,l1)', 'recovery: log-likelihood at the estimate', res%loglik, ', at the truth', &
            ssj_loglik(p, pn, [(.true., i = 1, 5)]), ', converged ', res%converged
        print '(a)', '   parameter      true  estimate'
        do i = 1, 13
            print '(3x,a8,2f10.4)', res%names(i), ssj_vector_value(p, i), res%value(i)
        end do
        call expect(abs(res%p%k/p%k - 1) < 0.15_dp, 'recovery: kappa')
        call expect(abs(res%p%sx/p%sx - 1) < 0.15_dp .and. abs(res%p%sp/p%sp - 1) < 0.15_dp, 'recovery: sigmas')
        call expect(res%p%lx > 3 .and. res%p%lx < 12, 'recovery: lambda_x')
        call expect(res%p%lp > 2 .and. res%p%lp < 8, 'recovery: lambda_p')
        call expect(abs(res%p%hx/p%hx - 1) < 0.3_dp .and. abs(res%p%hp/p%hp - 1) < 0.3_dp, 'recovery: jump sizes')
        call ssj_filter(res%p, pn, [(.true., i = 1, 5)], ll, ok, jx=px, jp=pp)
        ! jumps larger than 3 daily diffusion s.d.
        nbx = count(abs(jx) > 3*p%sx/sqrt(252.0_dp))
        hitx = count(abs(jx) > 3*p%sx/sqrt(252.0_dp) .and. px > 0.5_dp)
        fx = count(jx == 0 .and. px > 0.5_dp)
        nbp = count(abs(jp) > 3*p%sp/sqrt(252.0_dp))
        hitp = count(abs(jp) > 3*p%sp/sqrt(252.0_dp) .and. pp > 0.5_dp)
        fp = count(jp == 0 .and. pp > 0.5_dp)
        print '(a,i0,a,i0,a,i0,a)', 'recovery: x jumps above 3 s.d. found ', hitx, ' of ', nbx, ' (', fx, &
            ' false dates)'
        print '(a,i0,a,i0,a,i0,a)', 'recovery: p jumps above 3 s.d. found ', hitp, ' of ', nbp, ' (', fp, &
            ' false dates)'
        ! jumps above 5 s.d. must be dated
        nbx = count(abs(jx) > 5*p%sx/sqrt(252.0_dp))
        hitx = count(abs(jx) > 5*p%sx/sqrt(252.0_dp) .and. px > 0.5_dp)
        nbp = count(abs(jp) > 5*p%sp/sqrt(252.0_dp))
        hitp = count(abs(jp) > 5*p%sp/sqrt(252.0_dp) .and. pp > 0.5_dp)
        print '(a,i0,a,i0,a,i0,a,i0)', 'recovery: jumps above 5 s.d. found: x ', hitx, ' of ', nbx, ', p ', hitp, &
            ' of ', nbp
        call expect(hitx >= 0.9_dp*nbx .and. hitp >= 0.9_dp*nbp, 'recovery: large jumps dated')
        call expect(fx <= 3 .and. fp <= 3, 'recovery: few false jump dates')
    end subroutine check_recovery

    real(dp) function ssj_vector_value(p, i) result(v)
        type(ssj_params), intent(in) :: p
        integer, intent(in) :: i
        real(dp), allocatable :: w(:)
        w = ssj_vector(p)
        v = w(i)
    end function ssj_vector_value

end program test_ss_jump

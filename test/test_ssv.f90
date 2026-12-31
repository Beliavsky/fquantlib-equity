! Tests of qf_ssv: the seasonal characteristic function with eta = 0
! against Heston's closed form, options against qf_heston and against Monte
! Carlo with a seasonal long-run variance, put-call parity, and recovery of
! the seasonal parameters (with and without realized variance) from a
! simulated daily series. From returns alone the seasonal term is weakly
! identified (the likelihood-ratio statistic is printed, not tested); with
! realized variance it is pinned down.
program test_ssv
    use qf_equity, only: dp, qf_call, qf_put
    use qf_ssv
    use qf_heston, only: heston_parameters, heston_result, heston_price
    implicit none
    logical :: pass

    pass = .true.
    call check_cf()
    call check_heston()
    call check_monte_carlo()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_ssv: FAILED'
        error stop 1
    end if
    print '(a)', 'test_ssv: all passed'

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
        type(ssv_params) :: p
        p%kappa = 3
        p%theta = 0.2_dp
        p%sigma = 0.7_dp
        p%rho = 0.3_dp
        p%lambda = 0.5_dp
    end function base

    subroutine check_cf()
        type(ssv_params) :: p
        complex(dp) :: u
        real(dp) :: err
        integer :: i, j

        p = base()
        err = 0
        do i = 0, 20
            do j = 1, 4
                u = cmplx(0.7_dp*i, -0.5_dp*mod(i, 3), dp)
                err = max(err, abs(ssv_cf(p, u, 0.15_dp, 0.3_dp, 0.25_dp*j) - ssv_cf_constant(p, u, 0.15_dp, 0.25_dp*j)))
            end do
        end do
        print '(a,es10.2)', 'eta = 0: quadrature characteristic function against closed form, max error ', err
        call expect(err < 1.0e-12_dp, 'characteristic function')
    end subroutine check_cf

    subroutine check_heston()
        type(ssv_params) :: p
        type(heston_parameters) :: h
        type(heston_result) :: hr
        real(dp) :: err, c, pu, perr, k
        integer :: i, j

        p = base()
        ! Q parameters of Heston: kappa* = kappa + lambda, theta* = kappa theta/kappa*
        h = heston_parameters(0.15_dp, p%kappa + p%lambda, p%kappa*p%theta/(p%kappa + p%lambda), p%sigma, p%rho)
        err = 0
        perr = 0
        do i = 1, 5
            k = 70 + 15*(i - 1)
            do j = 1, 3
                c = ssv_option(p, qf_call, 100.0_dp, k, 0.97_dp, 0.15_dp, 0.1_dp, 0.25_dp*j**2)
                hr = heston_price(qf_call, 100.0_dp, k, 0.25_dp*j**2, 0.03_dp, 0.03_dp, h, 1.0e-12_dp)
                err = max(err, abs(c*exp(-0.03_dp*0.25_dp*j**2)/0.97_dp - hr%price))
                pu = ssv_option(p, qf_put, 100.0_dp, k, 0.97_dp, 0.15_dp, 0.1_dp, 0.25_dp*j**2)
                perr = max(perr, abs(c - pu - 0.97_dp*(100 - k)))
            end do
        end do
        print '(a,es10.2,a,es10.2)', 'eta = 0: options against qf_heston, max error ', err, '; put-call parity ', perr
        call expect(err < 1.0e-8_dp, 'options against qf_heston')
        call expect(perr < 1.0e-12_dp, 'put-call parity')
    end subroutine check_heston

    ! Euler (full truncation) Monte Carlo under Q with a strong seasonal,
    ! from the trough of theta, for a 9-month option
    subroutine check_monte_carlo()
        type(ssv_params) :: p
        integer, parameter :: npath = 200000, nstep = 1000
        real(dp), parameter :: t0 = 0.0_dp, tau = 0.75_dp, v0 = 0.1_dp
        real(dp) :: dt, x, v, z1, z2, vp, ks(3), s1(3), s2(3), c, se, cs(3), zs(2, nstep)
        integer :: ip, k, i, an

        p = base()
        p%a = 0.6_dp
        p%b = -0.4_dp
        ks = [85.0_dp, 100.0_dp, 120.0_dp]
        call seed()
        dt = tau/nstep
        s1 = 0
        s2 = 0
        do ip = 1, npath/2
            do an = 1, 2
                x = 0
                v = v0
                do k = 1, nstep
                    if (an == 1) then
                        call normal2(z1, z2)
                        zs(:, k) = [z1, z2]
                    else
                        z1 = -zs(1, k)
                        z2 = -zs(2, k)
                    end if
                    vp = max(v, 0.0_dp)
                    x = x - 0.5_dp*vp*dt + sqrt(vp*dt)*z1
                    v = v + (p%kappa*ssv_theta(p, t0 + (k - 1)*dt) - (p%kappa + p%lambda)*vp)*dt &
                        + p%sigma*sqrt(vp*dt)*(p%rho*z1 + sqrt(1 - p%rho**2)*z2)
                end do
                do i = 1, 3
                    c = max(100*exp(x) - ks(i), 0.0_dp)
                    s1(i) = s1(i) + c
                    s2(i) = s2(i) + c*c
                end do
            end do
        end do
        print '(a)', 'seasonal theta (a 0.6, b -0.4): strike, formula, Monte Carlo, se, constant-theta formula'
        do i = 1, 3
            s1(i) = s1(i)/npath
            se = sqrt((s2(i)/npath - s1(i)**2)/npath)
            cs(i) = ssv_option(p, qf_call, 100.0_dp, ks(i), 1.0_dp, v0, t0, tau)
            print '(f8.0,2f10.4,f8.4,f10.4)', ks(i), cs(i), s1(i), se, ssv_option(base(), qf_call, 100.0_dp, ks(i), &
                1.0_dp, v0, t0, tau)
            call expect(abs(cs(i) - s1(i)) < 4*se + 0.01_dp, 'seasonal option against Monte Carlo')
        end do
    end subroutine check_monte_carlo

    ! simulate 12 years of daily returns (and RV) under P, fit SV and SSV
    subroutine check_recovery()
        type(ssv_params) :: tr, st(2), s0
        type(ssv_data) :: d
        type(ssv_result) :: sv, ssv, ssvr
        integer, parameter :: n = 3024
        real(dp) :: v, z1, z2, eta, zeta, eta0, zeta0, lr
        integer :: k

        tr%kappa = 4
        tr%theta = 0.12_dp
        tr%a = 0.25_dp
        tr%b = 0.35_dp
        tr%sigma = 0.6_dp
        tr%rho = 0.3_dp
        tr%mu = 0.05_dp
        tr%rvc = -0.2_dp
        tr%rvs = 0.4_dp
        call seed()
        d%n = n
        allocate(d%t(n), d%r(n), d%rv(n))
        d%have_rv = .true.
        v = tr%theta
        do k = 1, n
            d%t(k) = 2000 + (k - 1)*ssv_delta
            call normal2(z1, z2)
            d%r(k) = tr%mu*ssv_delta + sqrt(v*ssv_delta)*z1
            call normal2(z2, eta)
            d%rv(k) = v*ssv_delta*exp(tr%rvc + tr%rvs*eta)
            call normal2(eta, zeta)
            v = max(v + tr%kappa*(ssv_theta(tr, d%t(k)) - v)*ssv_delta + tr%sigma*sqrt(v*ssv_delta)* &
                (tr%rho*z1 + sqrt(1 - tr%rho**2)*z2), 1.0e-4_dp)
        end do
        s0%kappa = 2
        s0%theta = sum(d%r**2)/(n*ssv_delta)
        s0%sigma = 0.4_dp
        call ssv_fit(d, [s0], .false., .false., sv, no_se=.true.)
        st(1) = sv%p
        st(1)%a = 0.1_dp
        call ssv_fit(d, st(1:1), .true., .false., ssv)
        lr = 2*(ssv%loglik - sv%loglik)
        call ssv_eta_zeta(tr, eta0, zeta0)
        call ssv_eta_zeta(ssv%p, eta, zeta)
        print '(a,2f12.2,a,f8.2)', 'recovery, returns only: log-likelihood SV, SSV ', sv%loglik, ssv%loglik, '   LR ', lr
        print '(a)', '   parameter      true  estimate      s.e.'
        print '(3x,a8,3f10.4)', ssv%names(1), tr%kappa, ssv%value(1), ssv%se(1)
        print '(3x,a8,3f10.4)', ssv%names(2), tr%theta, ssv%value(2), ssv%se(2)
        print '(3x,a8,3f10.4)', ssv%names(3), tr%sigma, ssv%value(3), ssv%se(3)
        print '(3x,a8,3f10.4)', ssv%names(4), tr%rho, ssv%value(4), ssv%se(4)
        print '(3x,a8,3f10.4)', ssv%names(8), tr%a, ssv%value(8), ssv%se(8)
        print '(3x,a8,3f10.4)', ssv%names(9), tr%b, ssv%value(9), ssv%se(9)
        print '(3x,a8,2f10.4)', 'eta     ', eta0, eta
        print '(3x,a8,2f10.4)', 'zeta    ', zeta0, zeta
        call expect(all(abs(ssv%value([1, 2, 3, 4, 8, 9]) - [tr%kappa, tr%theta, tr%sigma, tr%rho, tr%a, tr%b]) &
            < 3*ssv%se([1, 2, 3, 4, 8, 9])), 'returns only: estimates within 3 s.e. of the truth')
        call expect(lr > 0, 'returns only: SSV improves on SV')
        call ssv_fit(d, [ssv%p], .true., .true., ssvr, no_se=.true.)
        call ssv_eta_zeta(ssvr%p, eta, zeta)
        print '(a)', 'recovery with realized variance: kappa, theta, sigma, rho, eta, zeta, rv_c, rv_s (truth)'
        print '(8f9.4)', ssvr%p%kappa, ssvr%p%theta, ssvr%p%sigma, ssvr%p%rho, eta, zeta, ssvr%p%rvc, ssvr%p%rvs
        print '(8f9.4)', tr%kappa, tr%theta, tr%sigma, tr%rho, eta0, zeta0, tr%rvc, tr%rvs
        call expect(abs(ssvr%p%kappa - tr%kappa) < 1.5_dp .and. abs(ssvr%p%sigma - tr%sigma) < 0.1_dp .and. &
            abs(eta - eta0) < 0.1_dp .and. abs(ssvr%p%rvs - tr%rvs) < 0.03_dp, 'recovery with realized variance')
    end subroutine check_recovery

    subroutine seed()
        integer :: n
        integer, allocatable :: s(:)
        call random_seed(size=n)
        allocate(s(n))
        s = 1879109
        call random_seed(put=s)
    end subroutine seed

    subroutine normal2(z1, z2)
        real(dp), intent(out) :: z1, z2
        real(dp) :: u1, u2
        call random_number(u1)
        call random_number(u2)
        u1 = max(u1, 1.0e-300_dp)
        z1 = sqrt(-2*log(u1))*cos(6.283185307179586_dp*u2)
        z2 = sqrt(-2*log(u1))*sin(6.283185307179586_dp*u2)
    end subroutine normal2

end program test_ssv

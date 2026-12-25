! Tests of NAGARCH-range and the OHLC variance (qf_garch_fit): the range
! estimators against hand values, gamma = 0 against NAGARCH, and recovery of
! simulated parameters with the analytic-gradient fit.
program test_garch_range
    use qf_equity, only: dp, qf_ok
    use qf_garch_fit
    implicit none
    logical :: pass

    pass = .true.
    call check_ohlc()
    call check_nagarch_limit()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_garch_range: FAILED'
        error stop 1
    end if
    print '(a)', 'test_garch_range: all passed'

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

    ! O 100, H 102, L 99, C 101, previous close 100.5; and a bar whose high is
    ! below the close (widened) and a degenerate one
    subroutine check_ohlc()
        real(dp), parameter :: ln2 = 0.6931471805599453_dp
        real(dp) :: p, gk, rs, ov, e

        p = log(102.0_dp/99)**2/(4*ln2)
        gk = 0.5_dp*log(102.0_dp/99)**2 - (2*ln2 - 1)*log(1.01_dp)**2
        rs = log(1.02_dp)*(log(1.02_dp) - log(1.01_dp)) + log(0.99_dp)*(log(0.99_dp) - log(1.01_dp))
        ov = log(100/100.5_dp)**2
        e = max(abs(ohlc_variance(100.0_dp, 102.0_dp, 99.0_dp, 101.0_dp, 100.5_dp, 1, .false.) - p), &
            abs(ohlc_variance(100.0_dp, 102.0_dp, 99.0_dp, 101.0_dp, 100.5_dp, 2, .true.) - gk - ov), &
            abs(ohlc_variance(100.0_dp, 102.0_dp, 99.0_dp, 101.0_dp, 100.5_dp, 3, .true.) - rs - ov), &
            abs(ohlc_variance(100.0_dp, 100.5_dp, 99.0_dp, 101.0_dp, 100.5_dp, 1, .false.) - &
            log(101.0_dp/99)**2/(4*ln2)))
        print '(a,es10.2,a,l2)', 'ohlc_variance: max error against hand values', e, '; degenerate bar NaN', &
            ohlc_variance(100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp, 1, .true.) /= &
            ohlc_variance(100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp, 1, .true.)
        call expect(e < 1.0e-15_dp .and. .not. (ohlc_variance(100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp, &
            1, .true.) >= 0), 'OHLC variance')
    end subroutine check_ohlc

    ! the gamma = 0 path gives the NAGARCH likelihood
    subroutine check_nagarch_limit()
        integer, parameter :: n = 500
        real(dp) :: y(n), h(n), f1, f2
        integer :: t

        call random_seed(put=[(31*t + 5, t = 1, 64)])
        do t = 1, n
            y(t) = 0.01_dp*normal()
        end do
        call nagarch_range_path(y, y**2, 2.0e-6_dp, 0.05_dp, 0.0_dp, 0.9_dp, 0.7_dp, h)
        f1 = sum(0.9189385332046727_dp + 0.5_dp*(log(h) + y**2/h))/n
        f2 = nagarch_nll(y, 2.0e-6_dp, 0.05_dp, 0.9_dp, 0.7_dp)
        print '(a,es10.2)', 'gamma = 0 path against nagarch_nll: difference', abs(f1 - f2)
        call expect(abs(f1 - f2) < 1.0e-13_dp, 'NAGARCH limit')
    end subroutine check_nagarch_limit

    ! simulate h_t = omega + alpha (y - theta sqrt h)^2 + gamma x + beta h with
    ! x_t = h_t (0.5 z_t^2 + 0.5 w_t), w_t lognormal with mean 1, and refit
    subroutine check_recovery()
        integer, parameter :: n = 20000
        real(dp) :: y(n), x(n), h, z, w, ll_true, hp(n)
        real(dp), parameter :: om = 1.0e-6_dp, al = 0.03_dp, ga = 0.12_dp, be = 0.80_dp, th = 0.8_dp
        type(nagarch_range_fit_result) :: f
        integer :: t

        call random_seed(put=[(17*t + 3, t = 1, 64)])
        h = om/(1 - al*(1 + th**2) - ga - be)
        do t = 1, n
            z = normal()
            w = exp(0.5_dp*normal() - 0.125_dp)
            y(t) = sqrt(h)*z
            x(t) = h*(0.5_dp*z*z + 0.5_dp*w)
            h = om + al*(y(t) - th*sqrt(h))**2 + ga*x(t) + be*h
        end do
        f = nagarch_range_fit(y, x)
        call nagarch_range_path(y, x, om, al, ga, be, th, hp)
        ll_true = -sum(0.9189385332046727_dp + 0.5_dp*(log(hp) + y**2/hp))
        print '(a,5f9.4,a,f10.2)', 'recovery: alpha, gamma, beta, theta, persistence', f%alpha, f%gamma, f%beta, &
            f%theta, f%alpha*(1 + f%theta**2) + f%gamma + f%beta, '; loglik minus true', f%loglik - ll_true
        print '(a,5f9.4)', '    truth                                       ', al, ga, be, th, al*(1 + th**2) + ga + be
        call expect(f%status == qf_ok .and. abs(f%gamma - ga) < 0.04_dp .and. abs(f%alpha - al) < 0.015_dp .and. &
            abs(f%beta - be) < 0.05_dp .and. abs(f%theta - th) < 0.3_dp .and. f%loglik >= ll_true - 1.0e-6_dp, &
            'NAGARCH-range recovery')
    end subroutine check_recovery
end program test_garch_range

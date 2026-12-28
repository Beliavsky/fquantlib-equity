program test_coint
    use qf_equity, only: dp
    use qf_coint
    implicit none
    logical :: pass

    pass = .true.
    call coint_seed(11)
    call check_adf()
    call check_df_quantile()
    call check_eg()
    call check_johansen()
    call check_johansen_quantiles()
    call check_chi2()
    if (.not. pass) then
        print '(a)', 'test_coint: FAILED'
        error stop 1
    end if
    print '(a)', 'test_coint: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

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

    subroutine walk(y)
        real(dp), intent(out) :: y(:)
        integer :: i
        call normals(y)
        do i = 2, size(y)
            y(i) = y(i - 1) + y(i)
        end do
    end subroutine walk

    subroutine ar1(y, rho)
        real(dp), intent(out) :: y(:)
        real(dp), intent(in) :: rho
        real(dp) :: z(size(y))
        integer :: i
        call normals(z)
        y(1) = z(1)
        do i = 2, size(y)
            y(i) = rho*y(i - 1) + z(i)
        end do
    end subroutine ar1

    ! a stationary AR(1) is rejected, a random walk is not; BIC picks lag 0
    ! for an AR(1)
    subroutine check_adf()
        integer, parameter :: nt = 1000
        real(dp) :: y(nt), d(nt, 1)
        type(adf_result) :: r1, r2

        d = 1
        call ar1(y, 0.9_dp)
        call coint_adf(y, d, 8, r1)
        call walk(y)
        call coint_adf(y, d, 8, r2)
        print '(a,f8.3,a,i0,a,f8.3,a,i0)', 'ADF: AR(0.9) t', r1%t, ' lag ', r1%p, ';  random walk t', r2%t, ' lag ', r2%p
        call expect(r1%t < -4 .and. r1%p <= 1 .and. abs(r1%a - (0.9_dp - 1)) < 0.04_dp, 'ADF stationary')
        call expect(r2%t > -2.86_dp, 'ADF random walk')
    end subroutine check_adf

    ! simulated Dickey-Fuller 5% point with a constant, T = 500: about -2.87
    subroutine check_df_quantile()
        integer, parameter :: nt = 500, reps = 4000
        real(dp) :: d(nt, 1), ts(reps), q

        d = 1
        call coint_adf_sim(nt, d, 0, reps, ts)
        q = coint_quantile(ts, 0.05_dp)
        print '(a,f8.3,a)', 'simulated DF 5% point with constant (T = 500)', q, ' (tables: -2.87)'
        call expect(abs(q + 2.87_dp) < 0.08_dp, 'DF quantile')
    end subroutine check_df_quantile

    ! y1 = 1 + 2 y2 + AR(0.7) noise: coefficient about 2, strong rejection
    subroutine check_eg()
        integer, parameter :: nt = 1000
        real(dp) :: y(nt, 2), u(nt), d(nt, 1), b(2), ts(1000), q
        type(adf_result) :: r

        d = 1
        call walk(y(:, 2))
        call ar1(u, 0.7_dp)
        y(:, 1) = 1 + 2*y(:, 2) + u
        call coint_eg(y, d, 8, b, r)
        call coint_eg_sim(nt, 2, d, 0, 1000, ts)
        q = coint_quantile(ts, 0.05_dp)
        print '(a,2f9.4,a,f8.3,a,f8.3,a)', 'EG: constant, slope', b, '; residual t', r%t, &
            '; simulated 5% point', q, ' (tables: -3.34)'
        call expect(abs(b(2) - 2) < 0.02_dp .and. r%t < -8, 'EG cointegrated pair')
        call expect(abs(q + 3.34_dp) < 0.12_dp, 'EG quantile')
    end subroutine check_eg

    ! y3 = 0.5 + y1 + y2 + AR(0.5): rank 1 with beta proportional to
    ! (1, 1, -1, 0.5); the LR test accepts it and rejects (1, -1, -1, c)
    subroutine check_johansen()
        integer, parameter :: nt = 2000
        real(dp) :: y(nt, 3), u(nt), none(nt, 0), h(4, 2), lr, br(4), b(4)
        type(johansen_result) :: r
        integer :: df, k
        logical :: ok

        call walk(y(:, 1))
        call walk(y(:, 2))
        call ar1(u, 0.5_dp)
        y(:, 3) = 0.5_dp + y(:, 1) + y(:, 2) + u
        k = coint_var_bic(y, 6, none)
        call coint_johansen(y, k, none, r)
        b = r%beta(:, 1)/r%beta(3, 1)*(-1)
        print '(a,i0,a,3f8.4,a,3f9.2)', 'Johansen: k ', k, ', eigenvalues', r%lambda, ', trace', r%trace
        print '(a,4f9.4)', '  beta (y3 coefficient -1)', b
        call expect(r%ok .and. r%trace(1) > 100 .and. r%trace(2) < 20.3_dp, 'Johansen rank')
        call expect(abs(b(1) - 1) < 0.03_dp .and. abs(b(2) - 1) < 0.03_dp .and. abs(b(4) - 0.5_dp) < 0.3_dp, &
            'Johansen beta')
        h = 0
        h(1:3, 1) = [1.0_dp, 1.0_dp, -1.0_dp]
        h(4, 2) = 1
        call coint_johansen_lr(y, k, none, h, lr, df, br, ok)
        print '(a,f9.3,a,i0,a,f7.4)', '  LR true vector', lr, ' df ', df, ' p', coint_chi2_p(lr, df)
        call expect(ok .and. df == 2 .and. coint_chi2_p(lr, df) > 0.001_dp, 'LR true vector')
        h(1:3, 1) = [1.0_dp, -1.0_dp, -1.0_dp]
        call coint_johansen_lr(y, k, none, h, lr, df, br, ok)
        print '(a,f9.3)', '  LR wrong vector', lr
        call expect(lr > 50, 'LR wrong vector')
    end subroutine check_johansen

    ! simulated 95% trace points, case 2: 9.16 (m = 1), 20.26 (m = 2)
    subroutine check_johansen_quantiles()
        integer, parameter :: nt = 500, reps = 2000
        real(dp) :: tr(reps), mx(reps), none(nt, 0), q1, q2

        call coint_johansen_sim(nt, 1, 1, none, reps, tr, mx)
        q1 = coint_quantile(tr, 0.95_dp)
        call coint_johansen_sim(nt, 2, 1, none, reps, tr, mx)
        q2 = coint_quantile(tr, 0.95_dp)
        print '(a,2f8.2,a)', 'simulated 95% trace points (m = 1, 2)', q1, q2, ' (tables: 9.16, 20.26)'
        call expect(abs(q1 - 9.16_dp) < 0.6_dp .and. abs(q2 - 20.26_dp) < 1.0_dp, 'Johansen quantiles')
    end subroutine check_johansen_quantiles

    subroutine check_chi2()
        print '(a,2f8.4)', 'chi-square p: 5.991 (2 df), 3.841 (1 df)', coint_chi2_p(5.991_dp, 2), coint_chi2_p(3.841_dp, 1)
        call expect(abs(coint_chi2_p(5.991_dp, 2) - 0.05_dp) < 1.0e-3_dp .and. &
            abs(coint_chi2_p(3.841_dp, 1) - 0.05_dp) < 1.0e-3_dp, 'chi-square')
    end subroutine check_chi2

end program test_coint

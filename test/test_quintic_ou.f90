program test_quintic_ou
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, iv_result
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_implied_vol
    use qf_schobel_zhu, only: sz_parameters, sz_result, sz_vix_result, sz_price_strip, sz_vix_future, &
        sz_vix_option_strip
    use qf_quintic_ou, only: quintic_parameters, quintic_result, quintic_vix_result, quintic_price_strip, &
        quintic_vix_future, quintic_vix_option_strip, quintic_forward_variance
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, quintic_joint_fit_result, fit_quintic_spx_vix, &
        quintic_spx_vix_residuals
    implicit none
    ! Parameters close to Abi Jaber, Illand and Li's SPX/VIX calibration.
    type(quintic_parameters), parameter :: paper = quintic_parameters(-0.65_dp, -0.1_dp, 1.0_dp/52, 0.01_dp, &
        1.0_dp, 0.214_dp, 0.227_dp, 0.03_dp, 0.05_dp, 3.0_dp)
    real(dp) :: worst = 0

    call schobel_zhu_limit(-0.1_dp, 1.0_dp/52, 1.6_dp)
    call schobel_zhu_limit(0.1_dp, 0.1_dp, 0.4_dp)
    call vix_references()
    call spx_checks()
    call joint_recovery()
    print '(a,es9.2)', 'test_quintic_ou: all passed, worst relative error ', worst
contains
    subroutine check(value, ref, tol, label)
        real(dp), intent(in) :: value, ref, tol
        character(*), intent(in) :: label
        real(dp) :: e

        e = abs(value - ref)/max(abs(ref), 1.0e-300_dp)
        worst = max(worst, e)
        if (.not. (e <= tol)) then
            print *, label, value, ref, e
            error stop 'mismatch'
        end if
    end subroutine check

    ! p(x) = x and xi0(t) = c Var X_t make g0 constant, so sigma = sqrt(c) X:
    ! Schobel-Zhu with sigma0 = theta = 0, kappa = (1/2 - H)/eps,
    ! nu = sqrt(c) eps^(H - 1/2). VIX prices must agree to quadrature accuracy,
    ! SPX prices within the Monte Carlo error.
    subroutine schobel_zhu_limit(h, eps, nu)
        real(dp), intent(in) :: h, eps, nu
        type(quintic_parameters) :: q
        type(sz_parameters) :: z
        type(sz_vix_result) :: zf, zo(3)
        type(quintic_vix_result) :: qf, qo(3)
        type(sz_result) :: r(5)
        type(quintic_result) :: o(5)
        real(dp) :: kap, k(5), kv(3)
        integer :: i, ev

        kap = (0.5_dp - h)/eps
        q = quintic_parameters(-0.7_dp, h, eps, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, nu**2/(2*kap), 2*kap)
        z = sz_parameters(0.0_dp, kap, 0.0_dp, nu, -0.7_dp)
        zf = sz_vix_future(z, 0.1_dp)
        qf = quintic_vix_future(q, 0.1_dp)
        call check(qf%future, zf%future, 1.0e-12_dp, 'SZ limit VIX future')
        call check(qf%expected_square, zf%expected_square, 1.0e-12_dp, 'SZ limit E[VIX^2]')
        kv = [0.8_dp, 1.0_dp, 1.4_dp]*zf%future
        call sz_vix_option_strip([qf_put, qf_call, qf_call], z, kv, 0.1_dp, 0.02_dp, zo)
        call quintic_vix_option_strip([qf_put, qf_call, qf_call], q, kv, 0.1_dp, 0.02_dp, qo)
        do i = 1, 3
            call check(qo(i)%price, zo(i)%price, 1.0e-11_dp, 'SZ limit VIX option')
        end do
        k = [4500.0_dp, 4800.0_dp, 5000.0_dp, 5200.0_dp, 5500.0_dp]
        call sz_price_strip([qf_put, qf_put, qf_call, qf_call, qf_call], 5000.0_dp, k, 0.1_dp, 0.04_dp, 0.012_dp, &
            z, r, ev, 1.0e-11_dp)
        call quintic_price_strip([qf_put, qf_put, qf_call, qf_call, qf_call], 5000.0_dp, k, 0.1_dp, 0.04_dp, &
            0.012_dp, q, o, 65536, 1000)
        if (any(o%status /= qf_ok)) error stop 'quintic SPX status'
        do i = 1, 5
            if (abs(o(i)%price - r(i)%price) > 4*o(i)%standard_error + 2.0e-3_dp*r(i)%price) then
                print *, i, o(i)%price, r(i)%price, o(i)%standard_error
                error stop 'SZ limit SPX price'
            end if
        end do
    end subroutine schobel_zhu_limit

    ! References: scipy, with E[p(X_u)^2 | X_T] by 40-point Gauss-Hermite (exact
    ! for degree 10), the time integral by adaptive quadrature, and the
    ! outer integral split at the roots (an independent route to the
    ! polynomial coefficients).
    subroutine vix_references()
        type(quintic_vix_result) :: f, o(2)
        real(dp) :: t(3), k(3), fref(3), cref(3), ev, iv(2), mk(2)
        type(iv_result) :: ivr
        integer :: i, j

        t = [0.1_dp, 0.1_dp, 0.5_dp]
        k = [18.0_dp, 30.0_dp, 25.0_dp]
        fref = [17.908017722091614_dp, 17.908017722091614_dp, 19.966003685043574_dp]
        cref = [1.758556660728762_dp, 0.513367234597682_dp, 1.1515260210823073_dp]
        do i = 1, 3
            f = quintic_vix_future(paper, t(i))
            call check(f%future, fref(i), 1.0e-11_dp, 'quintic VIX future')
            call quintic_vix_option_strip([qf_call, qf_put], paper, [k(i), k(i)], t(i), 0.02_dp, o)
            call check(o(1)%price, cref(i), 1.0e-9_dp, 'quintic VIX call')
            call check(o(1)%price - o(2)%price, exp(-0.02_dp*t(i))*(f%future - k(i)), 1.0e-12_dp, 'VIX parity')
            ! E[VIX^2] = 1e4/tau int_T^{T+tau} xi0: g0 normalizes E[sigma^2] to xi0.
            ev = 0
            do j = 1, 2000
                ev = ev + quintic_forward_variance(paper, t(i) + (j - 0.5_dp)*vix_term_30d/2000)
            end do
            call check(f%expected_square, 1.0e4_dp*ev/2000, 1.0e-7_dp, 'E[VIX^2] = forward variance')
        end do
        ! The VIX smile slopes up: implied volatility at 1.4 F exceeds that at F.
        f = quintic_vix_future(paper, 0.1_dp)
        mk = [1.0_dp, 1.4_dp]*f%future
        call quintic_vix_option_strip([qf_call, qf_call], paper, mk, 0.1_dp, 0.0_dp, o)
        do i = 1, 2
            ivr = vix_option_implied_vol(qf_call, f%future, mk(i), 0.1_dp, 0.0_dp, o(i)%price)
            iv(i) = ivr%vol
        end do
        if (.not. (iv(2) > iv(1) + 0.1_dp)) error stop 'quintic VIX smile should slope up'
    end subroutine vix_references

    ! Put-call parity (exact, from the forward control), reproducibility, and
    ! a different seed within the error.
    subroutine spx_checks()
        type(quintic_result) :: o(6), o2(6), o3(6)
        real(dp) :: k(3)
        integer :: i

        k = [4500.0_dp, 5000.0_dp, 5400.0_dp]
        call quintic_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, paper, o, 16384, 500)
        do i = 1, 3
            call check(o(i)%price - o(i+3)%price, 5000*exp(-0.012_dp*0.25_dp) - k(i)*exp(-0.04_dp*0.25_dp), &
                1.0e-11_dp, 'SPX parity')
        end do
        call quintic_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, paper, o2, 16384, 500)
        if (any(o2%price /= o%price)) error stop 'quintic SPX not reproducible'
        call quintic_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 5000.0_dp, [k, k], 0.25_dp, &
            0.04_dp, 0.012_dp, paper, o3, 16384, 500, 99_int64)
        if (any(abs(o3%price - o%price) > 5*sqrt(o%standard_error**2 + o3%standard_error**2))) &
            error stop 'quintic SPX seeds disagree'
    end subroutine spx_checks

    ! A small market priced by the model with the fit's own Monte Carlo
    ! settings: the residuals vanish at the truth, and the fit from a start
    ! about 10% off returns to it.
    subroutine joint_recovery()
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        integer, parameter :: paths = 4096, steps = 250
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(2)
        type(quintic_result) :: p(5)
        type(quintic_vix_result) :: f, o(4)
        type(quintic_joint_fit_result) :: fit
        type(quintic_parameters) :: start, lower, upper
        real(dp) :: ft(2), fp(2), res(5*2 + 2 + 4*2), b(3), mny(5), vm(4)
        integer :: k
        logical :: ok

        mny = [0.85_dp, 0.95_dp, 1.0_dp, 1.05_dp, 1.12_dp]
        vm = [0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        do k = 1, 2
            sl(k)%spot = s0
            sl(k)%maturity = merge(0.1_dp, 0.4_dp, k == 1)
            sl(k)%rate = r
            sl(k)%dividend_yield = q
            sl(k)%strike = s0*exp((r - q)*sl(k)%maturity)*mny
            sl(k)%side = merge(qf_call, qf_put, mny >= 1)
            call quintic_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, paper, p, paths, steps)
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = quintic_vix_future(paper, ft(k))
            fp(k) = f%future
            vl(k)%maturity = ft(k)
            vl(k)%rate = r
            vl(k)%futures = fp(k)
            vl(k)%strike = fp(k)*vm
            vl(k)%side = merge(qf_call, qf_put, vm >= 1)
            call quintic_vix_option_strip(vl(k)%side, paper, vl(k)%strike, ft(k), r, o)
            vl(k)%price = o%price
        end do
        call quintic_spx_vix_residuals(paper, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok, paths, steps)
        if (.not. ok .or. maxval(b) > 1.0e-12_dp) error stop 'quintic residuals at the truth'
        start = paper
        start%rho = -0.6_dp
        start%h = -0.05_dp
        start%eps = 0.021_dp
        start%a3 = 0.19_dp
        start%a5 = 0.25_dp
        start%xi0 = 0.033_dp
        start%xi_inf = 0.046_dp
        start%xi_kappa = 3.3_dp
        lower = quintic_parameters(-0.99_dp, -0.45_dp, 0.001_dp, 0.001_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.001_dp, &
            0.001_dp, 0.01_dp)
        upper = quintic_parameters(0.5_dp, 0.45_dp, 1.0_dp, 1.0_dp, 1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp, 1.0_dp, 50.0_dp)
        fit = fit_quintic_spx_vix(sl, ft, fp, vl, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp], paths=paths, &
            steps_per_year=steps)
        print '(a,i0,a,i0,a,i0,a,i0,a,es9.2)', 'quintic joint fit: status ', fit%status, ', ', fit%iterations, &
            ' iterations, ', fit%evaluations, ' evaluations, rank ', fit%rank, ', rmse ', fit%rmse
        print '(a,9f10.5)', '  fitted', fit%model%rho, fit%model%h, fit%model%eps, fit%model%a0, fit%model%a3, &
            fit%model%a5, fit%model%xi0, fit%model%xi_inf, fit%model%xi_kappa
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'quintic joint fit'
    end subroutine joint_recovery
end program test_quintic_ou

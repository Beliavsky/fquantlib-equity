program test_vix_models
    use qf_equity, only: dp, qf_call, qf_put, qf_ok
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_black76
    use qf_vix_standalone, only: gl_vix_parameters, log_ou_vix_parameters, vix_model_result, gl_vix_future, &
        gl_vix_option, log_ou_vix_future, log_ou_vix_option_strip, log_ou_vix_cf
    use qf_schobel_zhu, only: sz_parameters, sz_result, sz_vix_result, sz_cf, sz_price_strip, sz_vix_future, &
        sz_vix_option_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, sz_joint_fit_result, fit_sz_spx_vix, sz_spx_vix_residuals
    implicit none
    real(dp) :: worst = 0

    call grunbichler_longstaff()
    call log_ou()
    call sz_spx()
    call sz_vix()
    call sz_joint_recovery()
    print '(a,es9.2)', 'test_vix_models: all passed, worst relative error ', worst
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

    ! References: scipy.stats.ncx2 density integrated by quad.
    subroutine grunbichler_longstaff()
        type(gl_vix_parameters) :: m(3)
        real(dp) :: t(3), k(3), r(3), fref(3), cref(3)
        type(vix_model_result) :: c, p, f
        integer :: i

        m = [gl_vix_parameters(18.0_dp, 3.0_dp, 20.0_dp, 6.0_dp), gl_vix_parameters(25.0_dp, 5.0_dp, 19.0_dp, 9.0_dp), &
            gl_vix_parameters(15.0_dp, 2.0_dp, 21.0_dp, 4.0_dp)]
        t = [0.1_dp, 0.25_dp, 0.5_dp]
        k = [22.0_dp, 18.0_dp, 30.0_dp]
        r = [0.03_dp, 0.0_dp, 0.02_dp]
        fref = [1.851836355863657e+01_dp, 2.071902878116114e+01_dp, 1.879272335297135e+01_dp]
        cref = [1.507878077698802e+00_dp, 6.206862042003527e+00_dp, 4.652321049020814e-01_dp]
        do i = 1, 3
            f = gl_vix_future(m(i), t(i))
            call check(f%future, fref(i), 1.0e-14_dp, 'GL future')
            c = gl_vix_option(qf_call, m(i), k(i), t(i), r(i))
            if (c%status /= qf_ok) error stop 'GL status'
            call check(c%price, cref(i), 1.0e-9_dp, 'GL call')
            p = gl_vix_option(qf_put, m(i), k(i), t(i), r(i))
            call check(c%price - p%price, exp(-r(i)*t(i))*(f%future - k(i)), 1.0e-12_dp, 'GL parity')
        end do
        ! Expiry, and a strike far below the distribution: call = df (F - K).
        c = gl_vix_option(qf_call, m(1), 20.0_dp, 0.0_dp, 0.03_dp)
        if (abs(c%price) > 0) error stop 'GL expired'
        c = gl_vix_option(qf_call, m(1), 0.01_dp, 0.1_dp, 0.03_dp)
        f = gl_vix_future(m(1), 0.1_dp)
        call check(c%price, exp(-0.003_dp)*(f%future - 0.01_dp), 1.0e-12_dp, 'GL deep call')
    end subroutine grunbichler_longstaff

    ! References: mpmath Gil-Pelaez inversion of the same characteristic
    ! function (an independent formula), and Black-76 when lambda = 0.
    subroutine log_ou()
        type(log_ou_vix_parameters) :: m(3)
        real(dp) :: t(3), k(3), r(3), fref(3), cref(3), s, kb(5)
        type(vix_model_result) :: f, o(2), b(5)
        integer :: i

        m = [log_ou_vix_parameters(18.0_dp, 3.0_dp, log(20.0_dp), 0.8_dp, 2.0_dp, 0.1_dp), &
            log_ou_vix_parameters(25.0_dp, 6.0_dp, log(19.0_dp), 1.1_dp, 4.0_dp, 0.15_dp), &
            log_ou_vix_parameters(15.0_dp, 2.0_dp, log(21.0_dp), 0.6_dp, 0.0_dp, 0.1_dp)]
        t = [0.1_dp, 0.25_dp, 0.5_dp]
        k = [22.0_dp, 18.0_dp, 30.0_dp]
        r = [0.03_dp, 0.0_dp, 0.02_dp]
        fref = [19.310907035512464_dp, 23.086122339046226_dp, 19.291240477203854_dp]
        cref = [0.82269470570147536_dp, 5.9512226232740526_dp, 0.15964455779341554_dp]
        do i = 1, 3
            f = log_ou_vix_future(m(i), t(i))
            call check(f%future, fref(i), 1.0e-14_dp, 'log-OU future')
            call log_ou_vix_option_strip([qf_call, qf_put], m(i), [k(i), k(i)], t(i), r(i), o)
            if (any(o%status /= qf_ok)) error stop 'log-OU status'
            call check(o(1)%price, cref(i), 1.0e-9_dp, 'log-OU call')
            call check(o(1)%price - o(2)%price, exp(-r(i)*t(i))*(f%future - k(i)), 1.0e-11_dp, 'log-OU parity')
        end do
        ! No jumps: lognormal VIX, Black-76 with volatility s / sqrt(T).
        f = log_ou_vix_future(m(3), 0.5_dp)
        s = 0.6_dp*sqrt(-expm1_(-2*2.0_dp*0.5_dp)/(2*2.0_dp)/0.5_dp)
        kb = [12.0_dp, 16.0_dp, 19.0_dp, 25.0_dp, 40.0_dp]
        call log_ou_vix_option_strip([qf_call, qf_put, qf_call, qf_put, qf_call], m(3), kb, 0.5_dp, 0.02_dp, b)
        do i = 1, 5
            call check(b(i)%price, vix_option_black76(merge(qf_call, qf_put, mod(i, 2) == 1), f%future, kb(i), &
                0.5_dp, 0.02_dp, s), 1.0e-9_dp, 'log-OU Black')
        end do
        ! eta >= 1 has no finite future.
        f = log_ou_vix_future(log_ou_vix_parameters(18.0_dp, 3.0_dp, 3.0_dp, 0.8_dp, 2.0_dp, 1.0_dp), 0.1_dp)
        if (f%status == qf_ok) error stop 'log-OU eta = 1'
    end subroutine log_ou

    ! Characteristic function against an mpmath ODE solution of the Riccati
    ! system; martingale; Black-Scholes limit as nu -> 0; parity.
    subroutine sz_spx()
        complex(dp) :: v
        integer :: st, ev, i
        type(sz_result) :: o(6)
        real(dp) :: kk(3), w, tt

        call sz_cf((0.7_dp, -0.5_dp), sz_parameters(0.2_dp, 2.0_dp, 0.25_dp, 0.3_dp, -0.7_dp), 0.5_dp, v, st)
        call check(real(v), 0.98929089538570409053_dp, 1.0e-13_dp, 'SZ cf re')
        call check(aimag(v), 0.00052362090450201854826_dp, 1.0e-10_dp, 'SZ cf im')
        call sz_cf((3.0_dp, -0.5_dp), sz_parameters(0.15_dp, 4.0_dp, 0.2_dp, 0.5_dp, -0.5_dp), 1.0_dp, v, st)
        call check(real(v), 0.77425594556195534896_dp, 1.0e-13_dp, 'SZ cf re 2')
        call check(aimag(v), 0.041142175425413773101_dp, 1.0e-12_dp, 'SZ cf im 2')
        call sz_cf((12.0_dp, -0.5_dp), sz_parameters(0.25_dp, 1.0_dp, 0.2_dp, 0.6_dp, -0.8_dp), 2.0_dp, v, st)
        call check(real(v), -0.0022267049000160165609_dp, 1.0e-10_dp, 'SZ cf re 3')
        call check(aimag(v), -0.018079728308484791686_dp, 1.0e-11_dp, 'SZ cf im 3')
        call sz_cf((0.0_dp, -1.0_dp), sz_parameters(0.2_dp, 2.0_dp, 0.25_dp, 0.3_dp, -0.7_dp), 0.5_dp, v, st)
        call check(real(v), 1.0_dp, 1.0e-14_dp, 'SZ martingale')

        ! nu -> 0 with rho = 0 (rho nu moves prices at first order in nu): deterministic sigma(t) = theta + (sigma0 - theta) e^{-kappa t};
        ! Black-Scholes with the integrated variance.
        tt = 0.75_dp
        w = bs_total_variance(0.3_dp, 1.5_dp, 0.2_dp, tt)
        kk = [80.0_dp, 100.0_dp, 125.0_dp]
        call sz_price_strip([qf_put, qf_call, qf_call], 100.0_dp, kk, tt, 0.03_dp, 0.01_dp, &
            sz_parameters(0.3_dp, 1.5_dp, 0.2_dp, 1.0e-6_dp, 0.0_dp), o(1:3), ev, 1.0e-12_dp)
        do i = 1, 3
            call check(o(i)%price, black_scholes(merge(qf_put, qf_call, i == 1), 100.0_dp, kk(i), tt, 0.03_dp, &
                0.01_dp, w), 1.0e-8_dp, 'SZ Black-Scholes limit')
        end do
        ! Put-call parity with a skew.
        call sz_price_strip([qf_call, qf_call, qf_call, qf_put, qf_put, qf_put], 100.0_dp, [kk, kk], 0.5_dp, &
            0.03_dp, 0.01_dp, sz_parameters(0.2_dp, 2.0_dp, 0.25_dp, 0.3_dp, -0.7_dp), o, ev)
        if (any(o%status /= qf_ok)) error stop 'SZ strip status'
        do i = 1, 3
            call check(o(i)%price - o(i+3)%price, 100*exp(-0.01_dp*0.5_dp) - kk(i)*exp(-0.03_dp*0.5_dp), 1.0e-9_dp, &
                'SZ parity')
        end do
    end subroutine sz_spx

    ! VIX against mpmath (E[sigma^2] integrated directly, not via e1, e2); and
    ! E[VIX^2] against the SPX log contracts from the characteristic function.
    subroutine sz_vix()
        type(sz_parameters) :: m(3)
        real(dp) :: t(3), k(3), r(3), fref(3), cref(3), pref(3), lc1, lc2, fv
        type(sz_vix_result) :: f, o(2)
        integer :: i

        m = [sz_parameters(0.2_dp, 2.0_dp, 0.25_dp, 0.3_dp, -0.7_dp), sz_parameters(0.15_dp, 4.0_dp, 0.2_dp, 0.5_dp, &
            0.0_dp), sz_parameters(-0.05_dp, 1.0_dp, 0.18_dp, 0.4_dp, 0.3_dp)]
        t = [0.1_dp, 0.25_dp, 0.5_dp]
        k = [24.0_dp, 20.0_dp, 30.0_dp]
        r = [0.03_dp, 0.0_dp, 0.02_dp]
        fref = [22.169575987353879_dp, 22.553682859353655_dp, 20.227801796423508_dp]
        cref = [2.1848296296673815_dp, 5.5750918758943332_dp, 1.8993808816210084_dp]
        pref = [4.0097705989528872_dp, 3.0214090165406785_dp, 11.574344088435833_dp]
        do i = 1, 3
            f = sz_vix_future(m(i), t(i))
            call check(f%future, fref(i), 1.0e-13_dp, 'SZ VIX future')
            call sz_vix_option_strip([qf_call, qf_put], m(i), [k(i), k(i)], t(i), r(i), o)
            if (any(o%status /= qf_ok)) error stop 'SZ VIX status'
            call check(o(1)%price, cref(i), 1.0e-12_dp, 'SZ VIX call')
            call check(o(2)%price, pref(i), 1.0e-12_dp, 'SZ VIX put')
            ! E[VIX_T^2] = 1e4 (2/tau) (E ln(S_T/F_T) - E ln(S_{T+tau}/F_{T+tau})).
            lc1 = log_mean(m(i), t(i))
            lc2 = log_mean(m(i), t(i) + vix_term_30d)
            fv = 2*(lc1 - lc2)/vix_term_30d
            call check(f%expected_square, 1.0e4_dp*fv, 1.0e-7_dp, 'SZ VIX^2 = log contract')
        end do
    end subroutine sz_vix

    ! A small market priced by Schobel-Zhu: two SPX expiries of five strikes,
    ! two futures, four VIX options. The joint fit recovers the parameters.
    subroutine sz_joint_recovery()
        type(sz_parameters), parameter :: tz = sz_parameters(0.2_dp, 3.0_dp, 0.22_dp, 0.6_dp, -0.7_dp)
        real(dp), parameter :: s0 = 100, r = 0.03_dp, q = 0.01_dp
        type(heston_price_slice) :: sl(2)
        type(vix_option_slice) :: vl(1)
        type(sz_result) :: p(5)
        type(sz_vix_result) :: f, o(4)
        type(sz_joint_fit_result) :: fit
        real(dp) :: ft(2), fp(2), res(16), b(3), mny(5), vm(4), est(5), tru(5)
        integer :: k, calls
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
            call sz_price_strip(sl(k)%side, s0, sl(k)%strike, sl(k)%maturity, r, q, tz, p, calls, 1.0e-11_dp)
            if (any(p%status /= qf_ok)) error stop 'SZ market prices'
            sl(k)%price = p%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f = sz_vix_future(tz, ft(k))
            fp(k) = f%future
        end do
        vl(1)%maturity = ft(1)
        vl(1)%rate = r
        vl(1)%futures = fp(1)
        vl(1)%strike = fp(1)*vm
        vl(1)%side = merge(qf_call, qf_put, vm >= 1)
        call sz_vix_option_strip(vl(1)%side, tz, vl(1)%strike, ft(1), r, o)
        vl(1)%price = o%price
        call sz_spx_vix_residuals(tz, sl, ft, fp, vl, [1.0_dp, 1.0_dp, 1.0_dp], res, b, ok)
        if (.not. ok .or. maxval(b) > 1.0e-8_dp) error stop 'SZ residuals at the truth'
        fit = fit_sz_spx_vix(sl, ft, fp, vl, sz_parameters(0.18_dp, 2.6_dp, 0.2_dp, 0.54_dp, -0.63_dp), &
            sz_parameters(0.01_dp, 0.1_dp, 0.01_dp, 0.05_dp, -0.99_dp), sz_parameters(1.0_dp, 20.0_dp, 1.0_dp, &
            3.0_dp, 0.99_dp), [1.0_dp, 1.0_dp, 1.0_dp])
        est = [fit%model%sigma0, fit%model%kappa, fit%model%theta, fit%model%nu, fit%model%rho]
        tru = [tz%sigma0, tz%kappa, tz%theta, tz%nu, tz%rho]
        if (fit%status /= qf_ok .or. fit%rank /= 5) then
            print *, fit%status, fit%rank, est
            error stop 'SZ joint fit status'
        end if
        call check(maxval(abs(est/tru - 1)) + 1, 1.0_dp, 1.0e-4_dp, 'SZ joint recovery')
        print '(a,i0,a,i0,a)', 'SZ joint recovery: ', fit%iterations, ' iterations, ', fit%evaluations, ' evaluations'
    end subroutine sz_joint_recovery

    ! E[ln(S_T/F)] = Im(log phi(h))/h to O(h^2), central in h.
    real(dp) function log_mean(m, t)
        type(sz_parameters), intent(in) :: m
        real(dp), intent(in) :: t
        complex(dp) :: a, b
        integer :: st
        real(dp), parameter :: h = 1.0e-4_dp

        call sz_cf(cmplx(h, 0.0_dp, dp), m, t, a, st)
        call sz_cf(cmplx(-h, 0.0_dp, dp), m, t, b, st)
        log_mean = (aimag(log(a)) - aimag(log(b)))/(2*h)
    end function log_mean

    real(dp) function bs_total_variance(s0, kappa, theta, t)
        real(dp), intent(in) :: s0, kappa, theta, t
        real(dp) :: a

        ! int_0^t (theta + (s0 - theta) e^{-kappa s})^2 ds
        a = s0 - theta
        bs_total_variance = theta**2*t + 2*theta*a*(1 - exp(-kappa*t))/kappa + a*a*(1 - exp(-2*kappa*t))/(2*kappa)
    end function bs_total_variance

    real(dp) function black_scholes(side, s, k, t, r, q, w)
        integer, intent(in) :: side
        real(dp), intent(in) :: s, k, t, r, q, w
        real(dp) :: f, d1, d2

        f = s*exp((r - q)*t)
        d1 = (log(f/k) + 0.5_dp*w)/sqrt(w)
        d2 = d1 - sqrt(w)
        black_scholes = exp(-r*t)*side*(f*ncdf(side*d1) - k*ncdf(side*d2))
    end function black_scholes

    elemental real(dp) function ncdf(x)
        real(dp), intent(in) :: x

        ncdf = 0.5_dp*erfc(-x/sqrt(2.0_dp))
    end function ncdf

    elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x

        expm1_ = exp(x) - 1
    end function expm1_
end program test_vix_models

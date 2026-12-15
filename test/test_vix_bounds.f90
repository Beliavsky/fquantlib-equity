program test_vix_bounds
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid
    use qf_sparse_lp, only: sparse_lp, lp_start, lp_maximize, lp_optimal, lp_infeasible
    use qf_heston, only: heston_parameters, heston_result, heston_price_strip
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_black76, vix_option_implied_vol
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_vix_bounds, only: call_law, vix_future_bounds, vix_future_bounds_result, vix_joint_adjustment, &
        vix_joint_adjustment_result
    implicit none
    real(dp), parameter :: tau = vix_term_30d

    call lp_checks()
    call law_checks()
    call forced_coupling()
    call constant_volatility()
    call heston_markets()
    print '(a)', 'test_vix_bounds: all passed'
contains
    ! max x1 + x2 st x1 + 2 x2 <= 4, 3 x1 + x2 <= 6: (1.6, 1.2), value 2.8.
    ! A duplicated row is redundant; a contradictory one is infeasible.
    subroutine lp_checks()
        type(sparse_lp) :: lp
        real(dp) :: x(4), value, y(3)
        integer :: st

        call lp_start(lp, 2, [1, 3, 5, 6, 7], [1, 2, 1, 2, 1, 2], [1.0_dp, 3.0_dp, 2.0_dp, 1.0_dp, 1.0_dp, &
            1.0_dp], [4.0_dp, 6.0_dp])
        if (lp%status /= lp_optimal) error stop 'lp start'
        call lp_maximize(lp, [1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], x, value, st)
        if (st /= lp_optimal .or. abs(value - 2.8_dp) > 1.0e-12_dp .or. any(abs(x(1:2) - [1.6_dp, 1.2_dp]) > &
            1.0e-12_dp)) error stop 'lp optimum'
        ! Warm start with a new objective: max x2 gives (0, 2).
        call lp_maximize(lp, [0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], x, value, st)
        if (st /= lp_optimal .or. abs(value - 2) > 1.0e-12_dp) error stop 'lp warm start'
        ! Row 3 repeats row 1 as an equality (no slack): same optimum.
        call lp_start(lp, 3, [1, 4, 7, 8, 9], [1, 2, 3, 1, 2, 3, 1, 2], [1.0_dp, 3.0_dp, 1.0_dp, 2.0_dp, &
            1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp], [4.0_dp, 6.0_dp, 4.0_dp])
        if (lp%status /= lp_optimal) error stop 'lp redundant'
        call lp_maximize(lp, [1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], x, value, st, y=y)
        if (st /= lp_optimal .or. abs(value - 2.8_dp) > 1.0e-12_dp) error stop 'lp redundant optimum'
        ! x1 + x2 = 1 and x1 + x2 = 2: infeasible.
        call lp_start(lp, 2, [1, 3, 5], [1, 2, 1, 2], [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], [1.0_dp, 2.0_dp])
        if (lp%status /= lp_infeasible) error stop 'lp infeasible'
    end subroutine lp_checks

    subroutine law_checks()
        real(dp) :: k(41), c(41), p(41)
        integer :: st, j

        k = [(0.5_dp + 1.2_dp*j/40, j = 0, 40)]
        c = bs(k, 0.08_dp)
        call call_law(k, c, p, st)
        if (st /= qf_ok .or. abs(sum(p) - 1) > 1.0e-14_dp .or. abs(sum(p*k) - 1) > 1.0e-14_dp) error stop 'law'
        if (any(p < 0)) error stop 'law sign'
        ! The law reprices the calls inside the grid.
        do j = 5, 35
            if (abs(sum(p*max(k - k(j), 0.0_dp)) - c(j)) > 1.0e-6_dp) error stop 'law calls'
        end do
        c(20) = c(20) + 1.0e-2_dp
        call call_law(k, c, p, st)
        if (st /= qf_invalid) error stop 'nonconvex calls'
    end subroutine law_checks

    ! mu2 on two points: the conditional laws are forced, so the lower and
    ! upper bounds coincide with the closed form, below the classical bound
    ! (the classical-bound system is infeasible, so Frank-Wolfe runs).
    subroutine forced_coupling()
        real(dp) :: x(4), mu1(4), mu2(4), v1, v2, exact, scale
        type(vix_future_bounds_result) :: r

        x = [0.6_dp, 0.8_dp, 1.2_dp, 1.4_dp]
        mu1 = [0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp]
        mu2 = [0.5_dp, 0.0_dp, 0.0_dp, 0.5_dp]
        scale = 100*sqrt(2/tau)
        v1 = scale*sqrt(0.75_dp*ell(0.6_dp/0.8_dp) + 0.25_dp*ell(1.4_dp/0.8_dp))
        v2 = scale*sqrt(0.25_dp*ell(0.6_dp/1.2_dp) + 0.75_dp*ell(1.4_dp/1.2_dp))
        exact = 0.5_dp*(v1 + v2)
        call vix_future_bounds(x, mu1, mu2, tau, r)
        if (r%status /= qf_ok) error stop 'forced status'
        if (r%iterations < 1) error stop 'forced: Frank-Wolfe ran'
        if (abs(r%lower - exact) > 1.0e-9_dp*exact .or. abs(r%upper_attained - exact) > 1.0e-9_dp*exact) &
            error stop 'forced bounds'
        if (abs(r%upper - exact) > 1.0e-4_dp .or. .not. (r%classical > exact + 0.1_dp)) error stop 'forced upper'
        ! A middle node frees the coupling: lower <= attained <= upper <= classical.
        mu2 = [0.4_dp, 0.0_dp, 0.0_dp, 0.4_dp]
        call vix_future_bounds([0.6_dp, 0.8_dp, 1.0_dp, 1.2_dp, 1.4_dp], [0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp, 0.0_dp], &
            [0.4_dp, 0.0_dp, 0.2_dp, 0.0_dp, 0.4_dp], tau, r)
        if (r%status /= qf_ok) error stop 'free status'
        if (.not. (r%lower < r%upper_attained .and. r%upper_attained <= r%upper .and. &
            r%upper <= r%classical + 1.0e-9_dp)) error stop 'free order'
        if (r%upper - r%upper_attained > 1.0e-4_dp) error stop 'free gap'
    end subroutine forced_coupling

    ! Constant volatility: VIX = 100 sigma; the upper bound is the classical
    ! one, which the grid puts within 0.05 of it.
    subroutine constant_volatility()
        real(dp), parameter :: sig = 0.2_dp, t1 = 0.1_dp
        real(dp) :: x(41), mu1(41), mu2(41)
        type(vix_future_bounds_result) :: r
        integer :: st, j

        x = [(0.5_dp + 1.2_dp*j/40, j = 0, 40)]
        x(minloc(abs(x - 1), 1)) = 1
        call call_law(x, bs(x, sig*sqrt(t1)), mu1, st)
        call call_law(x, bs(x, sig*sqrt(t1 + tau)), mu2, st)
        call vix_future_bounds(x, mu1, mu2, tau, r)
        if (r%status /= qf_ok .or. r%iterations /= 0) error stop 'constant vol status'
        if (abs(r%upper - r%classical) > 1.0e-12_dp .or. abs(r%classical - 100*sig) > 0.05_dp) &
            error stop 'constant vol upper'
        if (.not. (r%lower > 0 .and. r%lower < 0.5_dp*r%upper)) error stop 'constant vol lower'
    end subroutine constant_volatility

    ! Heston SPX smiles: the Heston VIX future lies in the bounds, Heston VIX
    ! options are consistent (distance at the discretization floor), and the
    ! upward-sloping smile of the joint-fit examples is not.
    subroutine heston_markets()
        type(heston_parameters), parameter :: h = heston_parameters(0.05_dp, 2.5_dp, 0.045_dp, 0.7_dp, -0.7_dp)
        real(dp), parameter :: t1 = 0.05_dp
        integer, parameter :: n = 19, nk = 11
        real(dp) :: x(n), c1(n), c2(n), mu1(n), mu2(n), kv(nk), cv(nk), wv(nk), fut, vol(nk)
        type(heston_result) :: hr(n)
        type(heston_vix_future_result) :: hf
        type(heston_vix_option_result) :: ho(nk)
        type(vix_future_bounds_result) :: r
        type(vix_joint_adjustment_result) :: ja
        integer(int64) :: ne
        integer :: nf, st, j, sides(n)

        x = [(0.55_dp + 0.9_dp*j/(n - 1), j = 0, n - 1)]
        x(minloc(abs(x - 1), 1)) = 1
        sides = qf_call
        call heston_price_strip(sides, 1.0_dp, x, t1, 0.0_dp, 0.0_dp, h, hr, ne, nf, 1.0e-12_dp)
        c1 = hr%price
        call heston_price_strip(sides, 1.0_dp, x, t1 + tau, 0.0_dp, 0.0_dp, h, hr, ne, nf, 1.0e-12_dp)
        c2 = hr%price
        call call_law(x, c1, mu1, st)
        if (st /= qf_ok) error stop 'heston law 1'
        call call_law(x, c2, mu2, st)
        if (st /= qf_ok) error stop 'heston law 2'
        hf = heston_vix_future(h, t1)
        fut = hf%price
        call vix_future_bounds(x, mu1, mu2, tau, r)
        if (r%status /= qf_ok) error stop 'heston bounds status'
        if (.not. (r%lower < fut .and. fut < r%upper + 0.05_dp)) error stop 'heston future in bounds'

        kv = [(14.0_dp + 2*j, j = 0, nk - 1)]
        call heston_vix_option_strip([(qf_call, j = 1, nk)], h, kv, t1, 0.0_dp, ho)
        cv = ho%price
        do j = 1, nk
            associate (iv => vix_option_implied_vol(qf_call, fut, kv(j), t1, 0.0_dp, cv(j)))
                if (iv%status /= qf_ok) error stop 'heston vix iv'
                vol(j) = iv%vol
            end associate
        end do
        wv = vega(fut, kv, t1, vol)
        call vix_joint_adjustment(x, mu1, mu2, tau, fut, kv, cv, wv, ja)
        if (ja%status /= qf_ok) error stop 'heston joint status'
        if (ja%distance > 0.005_dp) error stop 'heston joint consistent'
        if (abs(ja%model_future - fut) > ja%distance*fut + 1.0e-9_dp) error stop 'heston joint future'
        if (any(abs(ja%model_call - cv) > ja%distance*wv*fut + 1.0e-8_dp)) error stop 'heston joint calls'

        vol = 0.9_dp + 0.8_dp*log(kv/fut)
        cv = vix_option_black76(qf_call, fut, kv, t1, 0.0_dp, vol)
        wv = vega(fut, kv, t1, vol)
        call vix_joint_adjustment(x, mu1, mu2, tau, fut, kv, cv, wv, ja, groups=1)
        if (ja%status /= qf_ok) error stop 'skewed joint status'
        if (ja%distance < 0.1_dp) error stop 'skewed joint arbitrage'
    end subroutine heston_markets

    pure elemental real(dp) function vega(f, k, t, s) result(w)
        real(dp), intent(in) :: f, k, t, s
        real(dp) :: d1

        d1 = (log(f/k) + 0.5_dp*s*s*t)/(s*sqrt(t))
        w = exp(-0.5_dp*d1*d1)/sqrt(8*atan(1.0_dp))*sqrt(t)
    end function vega

    pure elemental real(dp) function ell(y)
        real(dp), intent(in) :: y

        ell = -log(y) + y - 1
    end function ell

    pure elemental real(dp) function bs(k, s)
        real(dp), intent(in) :: k, s
        real(dp) :: d1

        d1 = (-log(k) + s*s/2)/s
        bs = 0.5_dp*erfc(-d1/sqrt(2.0_dp)) - k*0.5_dp*erfc(-(d1 - s)/sqrt(2.0_dp))
    end function bs
end program test_vix_bounds

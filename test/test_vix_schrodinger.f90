program test_vix_schrodinger
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, bsm_implied_vol, black_price, iv_result
    use qf_heston, only: heston_parameters, heston_price, heston_result
    use qf_vix, only: vix_term_30d
    use qf_vix_futures, only: heston_vix_future, heston_vix_future_result, heston_vix_option_strip, heston_vix_option_result
    use qf_vix_schrodinger
    implicit none
    type(heston_parameters), parameter :: hm = heston_parameters(0.05_dp, 2.5_dp, 0.045_dp, 0.7_dp, -0.7_dp)
    real(dp), parameter :: t1 = 0.05_dp, tau = vix_term_30d
    type(schrodinger_quotes) :: full, half
    type(schrodinger_result) :: fit, again, coarse
    type(schrodinger_reference) :: ref
    real :: c0, c1
    integer :: j

    call heston_quotes(full, [(-3 + 0.5_dp*j, j = 0, 10)], [(-2 + 0.5_dp*j, j = 0, 8)])
    call heston_quotes(half, [(-3 + 1.0_dp*j, j = 0, 5)], [(-2 + 1.0_dp*j, j = 0, 4)])

    call cpu_time(c0)
    call schrodinger_fit(half, ref, fit)
    call cpu_time(c1)
    call report('heston, every other strike', fit, half, c1 - c0)
    call exact_checks(fit, half)
    call forward_check(fit)

    call recovery(fit)
    call cpu_time(c0)
    call schrodinger_fit(half, ref, coarse, n1=41, nv=31, n2=121)
    call cpu_time(c1)
    call report('heston, coarse grid', coarse, half, c1 - c0)
    call exact_checks(coarse, half)
    print '(a,2f12.8)', 'forward ATM call, fine and coarse grid:', schrodinger_forward_call(fit, 1.0_dp), &
        schrodinger_forward_call(coarse, 1.0_dp)
    if (abs(schrodinger_forward_call(fit, 1.0_dp)/schrodinger_forward_call(coarse, 1.0_dp) - 1) > 0.01_dp) &
        error stop 'forward call moves more than 1% between grids'

    call inconsistent()
    print '(a)', 'test_vix_schrodinger: all passed'
contains
    ! Heston quotes, r = q = 0 and spot 1: SPX OTM options at k = exp(sd z)
    ! with sd = 0.22 sqrt(T), VIX OTM options at F exp(0.2 zv).
    subroutine heston_quotes(q, z, zv)
        type(schrodinger_quotes), intent(out) :: q
        real(dp), intent(in) :: z(:), zv(:)
        type(heston_vix_option_result), allocatable :: o(:)
        type(heston_result), allocatable :: hr(:)
        type(heston_vix_future_result) :: fut
        real(dp) :: sd1, sd2, sdv
        sd1 = 0.22_dp*sqrt(t1)
        sd2 = 0.22_dp*sqrt(t1 + tau)
        sdv = 0.2_dp
        q%tau = tau
        q%strike1 = exp(sd1*z)
        q%side1 = merge(qf_call, qf_put, q%strike1 >= 1)
        hr = heston_price(q%side1, 1.0_dp, q%strike1, t1, 0.0_dp, 0.0_dp, hm)
        q%price1 = hr%price
        q%strike2 = exp(sd2*z)
        q%side2 = merge(qf_call, qf_put, q%strike2 >= 1)
        hr = heston_price(q%side2, 1.0_dp, q%strike2, t1 + tau, 0.0_dp, 0.0_dp, hm)
        q%price2 = hr%price
        fut = heston_vix_future(hm, t1)
        q%future = fut%price
        q%strike_v = q%future*exp(sdv*zv)
        q%side_v = merge(qf_call, qf_put, q%strike_v >= q%future)
        allocate(o(size(zv)))
        call heston_vix_option_strip(q%side_v, hm, q%strike_v, t1, 0.0_dp, o)
        q%price_v = o%price
    end subroutine heston_quotes

    subroutine report(label, r, q, seconds)
        character(*), intent(in) :: label
        type(schrodinger_result), intent(in) :: r
        type(schrodinger_quotes), intent(in) :: q
        real, intent(in) :: seconds

        print '(a)', label
        print '(a,i0,a,i0,a,i0,a,i0,a,es10.2,a,f0.2,a)', '  status ', r%status, ', iterations ', r%iterations, &
            ', evaluations ', r%evaluations, ', node failures ', r%node_failures, ', gradient ', r%gradient, ', ', &
            seconds, ' s'
        print '(a,3es11.3)', '  max |model - quote|: spx T1, T2, vix', maxval(abs(r%model1 - q%price1)), &
            maxval(abs(r%model2 - q%price2)), maxval(abs([r%model_future - q%future, r%model_v - q%price_v]))
        print '(a,es12.4,a,es12.4,a,es10.2)', '  dual ', r%dual, ', entropy ', r%entropy, ', node violation ', &
            r%node_violation
        print '(a,3i5)', '  grid sizes x1, v, x2:', size(r%x1), size(r%v), size(r%x2)
    end subroutine report

    subroutine exact_checks(r, q)
        type(schrodinger_result), intent(in) :: r
        type(schrodinger_quotes), intent(in) :: q
        real(dp) :: mean2

        if (r%status /= qf_ok) error stop 'exact fit did not converge'
        if (r%node_failures /= 0) error stop 'node constraints failed'
        if (maxval(abs(r%model1 - q%price1)) > 1.0e-11_dp) error stop 'T1 SPX not repriced'
        if (maxval(abs(r%model2 - q%price2)) > 1.0e-11_dp) error stop 'T2 SPX not repriced'
        if (abs(r%model_future - q%future) > 1.0e-9_dp) error stop 'VIX future not repriced'
        if (maxval(abs(r%model_v - q%price_v)) > 1.0e-9_dp) error stop 'VIX options not repriced'
        if (abs(r%model_forward - 1) > 1.0e-11_dp) error stop 'forward not repriced'
        if (abs(sum(r%p) - 1) > 1.0e-12_dp) error stop 'mass is not 1'
        if (r%node_violation > 1.0e-12_dp) error stop 'martingale or VIX constraint violated'
        if (abs(r%entropy - r%dual) > 1.0e-8_dp*max(1.0_dp, r%entropy)) error stop 'primal and dual differ'
        mean2 = sum(sum(sum(r%p, 2), 2)*r%x2)
        if (abs(mean2 - 1) > 1.0e-11_dp) error stop 'E[X2] is not 1'
        if (abs(sum(r%v_law*r%v) - q%future) > 1.0e-9_dp) error stop 'E[V] is not the future'
    end subroutine exact_checks

    ! Forward-start ATM call against Heston's, by Monte Carlo on v_T1 (exact
    ! enough with 400 Euler steps) and the Heston formula from each v_T1.
    subroutine forward_check(r)
        type(schrodinger_result), intent(in) :: r
        integer, parameter :: npath = 4000, nstep = 400
        real(dp) :: v(npath), dt, z, u1, u2, sum1, sum2, val, se, fit_value
        type(heston_result) :: h1
        integer :: i, s

        dt = t1/nstep
        v = hm%v0
        call random_seed()
        do s = 1, nstep
            do i = 1, npath, 2
                call random_number(u1)
                call random_number(u2)
                u1 = max(u1, 1.0e-300_dp)
                z = sqrt(-2*log(u1))*cos(8*atan(1.0_dp)*u2)
                v(i) = max(v(i) + hm%kappa*(hm%theta - v(i))*dt + hm%sigma*sqrt(v(i)*dt)*z, 0.0_dp)
                v(i+1) = max(v(i+1) + hm%kappa*(hm%theta - v(i+1))*dt - hm%sigma*sqrt(v(i+1)*dt)*z, 0.0_dp)
            end do
        end do
        sum1 = 0
        sum2 = 0
        do i = 1, npath
            h1 = heston_price(qf_call, 1.0_dp, 1.0_dp, tau, 0.0_dp, 0.0_dp, &
                heston_parameters(max(v(i), 1.0e-8_dp), hm%kappa, hm%theta, hm%sigma, hm%rho))
            val = h1%price
            sum1 = sum1 + val
            sum2 = sum2 + val**2
        end do
        val = sum1/npath
        se = sqrt(max(sum2/npath - val**2, 0.0_dp)/npath)
        fit_value = schrodinger_forward_call(r, 1.0_dp)
        print '(a,f10.6,a,f10.6,a,f9.6,a)', 'forward ATM call: fit ', fit_value, ', Heston ', val, ' (se ', se, ')'
        print '(a,2f8.4)', '  implied vols, fit and Heston:', ivol(1.0_dp, 1.0_dp, tau, fit_value), &
            ivol(1.0_dp, 1.0_dp, tau, val)
        if (abs(fit_value/val - 1) > 0.05_dp) error stop 'forward ATM call more than 5% from Heston'
    end subroutine forward_check

    ! Prices from the fitted law at every strike: the projection onto the
    ! larger set of quotes is the same law, with zero multipliers on the
    ! added instruments.
    subroutine recovery(r)
        type(schrodinger_result), intent(in) :: r
        type(schrodinger_quotes) :: q
        integer :: j

        q = full
        do j = 1, size(q%strike1)
            q%price1(j) = law_price(r, 1, q%side1(j), q%strike1(j))
            q%price2(j) = law_price(r, 2, q%side2(j), q%strike2(j))
        end do
        q%future = sum(r%v_law*r%v)
        do j = 1, size(q%strike_v)
            q%price_v(j) = sum(r%v_law*max(q%side_v(j)*(r%v - q%strike_v(j)), 0.0_dp))
        end do
        call schrodinger_fit(q, ref, again)
        call report('recovery from the fitted law at all strikes', again, q, 0.0)
        call exact_checks(again, q)
        print '(a,es10.2,a,es10.2)', '  max |law difference| ', maxval(abs(again%p - r%p)), &
            ', entropy difference ', again%entropy - r%entropy
        if (any(shape(again%p) /= shape(r%p))) error stop 'grids differ'
        if (maxval(abs(again%p - r%p)) > 1.0e-7_dp) error stop 'the law is not recovered'
        if (abs(again%entropy - r%entropy) > 1.0e-7_dp) error stop 'the entropy is not recovered'
    end subroutine recovery

    real(dp) function law_price(r, which, side, k) result(p)
        type(schrodinger_result), intent(in) :: r
        integer, intent(in) :: which, side
        real(dp), intent(in) :: k

        if (which == 1) then
            p = sum(sum(sum(r%p, 1), 2)*max(side*(r%x1 - k), 0.0_dp))
        else
            p = sum(sum(sum(r%p, 2), 2)*max(side*(r%x2 - k), 0.0_dp))
        end if
    end function law_price

    ! The skewed fixture's VIX smile (Black vol 0.9 + 0.8 ln(K/F)) with
    ! Heston SPX smiles: no exact fit; with tolerances the fit settles, each
    ! model price is quote - s^2 theta, and the model's VIX calls are richer
    ! than the quotes.
    subroutine inconsistent()
        type(schrodinger_quotes) :: q
        type(schrodinger_result) :: r
        real(dp) :: vol, sd, d1, rel
        integer :: j

        ! Dense strikes, as in the skewed fixture: SPX z = -4..3 by 0.25, VIX
        ! 0.6 F to 3 F.
        call heston_quotes(q, [(-4 + 0.25_dp*j, j = 0, 28)], [(log(0.6_dp)/0.2_dp + log(5.0_dp)/0.2_dp*j/14, &
            j = 0, 14)])
        do j = 1, size(q%strike_v)
            vol = 0.9_dp + 0.8_dp*log(q%strike_v(j)/q%future)
            q%price_v(j) = black_price(q%side_v(j), q%future, q%strike_v(j), 1.0_dp, vol*sqrt(t1))
        end do
        call cpu_time(c0)
        call schrodinger_fit(q, ref, r, n1=41, nv=31, n2=121, max_iterations=6)
        call cpu_time(c1)
        call report('skewed VIX smile, exact', r, q, c1 - c0)
        if (r%status == qf_ok) error stop 'an exact fit to inconsistent quotes converged'

        ! Tolerances: 1 vol point of Black vega on every option.
        allocate(q%tol1(size(q%strike1)), q%tol2(size(q%strike2)), q%tol_v(size(q%strike_v)))
        do j = 1, size(q%strike1)
            sd = ivol(1.0_dp, q%strike1(j), t1, q%price1(j), q%side1(j))*sqrt(t1)
            d1 = -log(q%strike1(j))/sd + sd/2
            q%tol1(j) = 0.01_dp*sqrt(t1)*exp(-d1**2/2)/sqrt(8*atan(1.0_dp))
            sd = ivol(1.0_dp, q%strike2(j), t1 + tau, q%price2(j), q%side2(j))*sqrt(t1 + tau)
            d1 = -log(q%strike2(j))/sd + sd/2
            q%tol2(j) = 0.01_dp*sqrt(t1 + tau)*exp(-d1**2/2)/sqrt(8*atan(1.0_dp))
        end do
        do j = 1, size(q%strike_v)
            vol = 0.9_dp + 0.8_dp*log(q%strike_v(j)/q%future)
            d1 = log(q%future/q%strike_v(j))/(vol*sqrt(t1)) + vol*sqrt(t1)/2
            q%tol_v(j) = 0.01_dp*q%future*sqrt(t1)*exp(-d1**2/2)/sqrt(8*atan(1.0_dp))
        end do
        call cpu_time(c0)
        call schrodinger_fit(q, ref, r, n1=41, nv=31, n2=121)
        call cpu_time(c1)
        call report('skewed VIX smile, 1 vol point tolerance', r, q, c1 - c0)
        if (r%status /= qf_ok) error stop 'the penalized fit did not converge'
        rel = maxval(abs(r%model_v - (q%price_v - q%tol_v**2*r%theta(size(q%strike1)+3:size(q%strike1)+2 &
            + size(q%strike_v)))))
        if (rel > 1.0e-9_dp) error stop 'VIX model prices are not quote - s^2 theta'
        rel = maxval(abs(r%model1 - (q%price1 - q%tol1**2*r%theta(2:size(q%strike1)+1))))
        if (rel > 1.0e-11_dp) error stop 'SPX model prices are not quote - s^2 theta'
        print '(a)', '  VIX strike, quote vol, model vol'
        do j = 1, size(q%strike_v)
            print '(f12.4,2f10.4)', q%strike_v(j), 0.9_dp + 0.8_dp*log(q%strike_v(j)/q%future), &
                ivol(q%future, q%strike_v(j), t1, r%model_v(j), q%side_v(j))
        end do
        ! No exact fit exists, so the fit trades entropy against errors: some
        ! instrument's multiplier is clearly nonzero.
        if (.not. maxval(abs(r%theta)*[0.0_dp, q%tol1, 0.0_dp, q%tol_v, q%tol2]) > 1.0e-3_dp) &
            error stop 'the penalized fit should leave some quote unmatched'
    end subroutine inconsistent

    real(dp) function ivol(f, k, t, price, side) result(vol)
        real(dp), intent(in) :: f, k, t, price
        integer, intent(in), optional :: side
        type(iv_result) :: iv
        integer :: sd

        sd = qf_call
        if (present(side)) sd = side
        iv = bsm_implied_vol(sd, f, k, t, 0.0_dp, 0.0_dp, price)
        vol = iv%vol
    end function ivol
end program test_vix_schrodinger

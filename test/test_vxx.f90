! The two-factor VIX curve model and VXX options:
! - calendar: standard monthly VIX expiries match Cboe's;
! - futures repriced exactly; simulated futures and the excess-return index
!   are martingales; the VXX forward is VXX_0 exp((r - q) T);
! - VIX options: one-factor Gaussian limit against shifted Black; two-factor
!   NIG COS prices against Monte Carlo of the factors;
! - the index schedule: weights in [0, 1], 1 at the start of a roll period,
!   falling by 1/dt a business day, never holding a contract on its expiry;
! - a VXX that holds one future is an option on that future: Monte Carlo
!   against shifted Black;
! - American VXX options: no early exercise value at r = q = 0, a put
!   premium at a high rate, a call premium at a high borrow cost;
! - calibration recovers a model from its own VIX option prices.
program test_vxx
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_call, qf_put
    use qf_vix_two_factor
    use qf_vxx
    implicit none
    type(vix2_market) :: mk
    integer, allocatable :: hol(:), exps(:)
    real(dp) :: fut(8)
    integer :: i

    call calendar()
    hol = [vx_day_number(2027, 1, 1), vx_day_number(2027, 1, 18), vx_day_number(2027, 2, 15), &
        vx_day_number(2027, 3, 26), vx_day_number(2027, 5, 31), vx_day_number(2027, 6, 18), &
        vx_day_number(2027, 7, 5)]
    allocate(exps(8))
    do i = 1, 8
        exps(i) = vx_monthly_expiry(2027, i, hol)
    end do
    fut = [16.5_dp, 17.6_dp, 18.4_dp, 19.0_dp, 19.5_dp, 19.8_dp, 20.1_dp, 20.3_dp]
    mk = vix2_market_make(vx_day_number(2026, 12, 17), exps, fut, hol)
    if (mk%status /= qf_ok) error stop 'market'
    print '(a,a,a,i0,a)', 'previous expiry ', vx_iso(mk%previous_expiry), ', grid of ', mk%n, ' business days'
    call schedule_checks()
    call gaussian_vix_options()
    call nig_vix_options_and_martingales()
    call single_contract()
    call american()
    call calibration()
    print '(a)', 'test_vxx: all passed'
contains
    subroutine calendar()
        integer, allocatable :: none(:)

        allocate(none(0))
        if (vx_iso(vx_monthly_expiry(2013, 1, none)) /= '2013-01-16') error stop 'expiry 2013-01'
        if (vx_iso(vx_monthly_expiry(2025, 1, none)) /= '2025-01-22') error stop 'expiry 2025-01'
        if (vx_iso(vx_monthly_expiry(2025, 7, none)) /= '2025-07-16') error stop 'expiry 2025-07'
        ! the third Friday of April 2025 was Good Friday, so March 2025 expired on Tuesday the 18th
        if (vx_iso(vx_monthly_expiry(2025, 3, [vx_day_number(2025, 4, 18)])) /= '2025-03-18') &
            error stop 'expiry 2025-03'
    end subroutine calendar

    subroutine schedule_checks()
        type(vxx_schedule) :: s
        integer :: k

        s = vxx_standard_schedule(mk)
        if (s%status /= qf_ok) error stop 'schedule'
        print '(a,i0,a,a)', 'schedule covers ', s%last, ' days, to ', vx_iso(mk%day(s%last))
        do k = 0, s%last - 1
            if (s%weight(k) < 0 .or. s%weight(k) > 1) error stop 'weight range'
            if (mk%day(mk%expiry(s%first(k))) <= mk%day(k)) error stop 'holding an expired contract'
            if (k > 0) then
                if (s%first(k) == s%first(k-1)) then
                    if (s%weight(k) >= s%weight(k-1)) error stop 'weight should fall within a roll period'
                else
                    if (abs(s%weight(k) - 1) > 1.0e-12_dp) error stop 'weight 1 at a roll start'
                end if
            end if
        end do
    end subroutine schedule_checks

    subroutine gaussian_vix_options()
        type(vix2_model) :: p
        type(vix2_tables) :: tb
        real(dp) :: ks(5) = [12.0_dp, 16.0_dp, 19.0_dp, 24.0_dp, 32.0_dp], cl(5), pt(5), v, s, a, fc, kc, d1, bl, e
        integer :: j, l, i

        p = vix2_model(6.0_dp, 3.0_dp, 0.5_dp, 1.4_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        tb = vix2_prepare(p, mk)
        if (tb%status /= qf_ok) error stop 'prepare'
        e = 0
        do i = 1, 8
            e = max(e, abs(vix2_future(p, mk, tb, i, 0, 0.0_dp, 0.0_dp) - fut(i)))
        end do
        if (e > 1.0e-12_dp) error stop 'futures not repriced'
        i = 3
        call vix2_vix_options(p, mk, tb, i, ks, cl, pt)
        v = 0
        do j = 0, mk%expiry(i) - 1
            s = mk%t(mk%expiry(i)) - 0.5_dp*(mk%t(j) + mk%t(j+1))
            v = v + (mk%t(j+1) - mk%t(j))*(p%sigma1*exp(-p%kappa1*s))**2
        end do
        e = 0
        do l = 1, 5
            fc = fut(i) - p%c
            kc = ks(l) - p%c
            a = sqrt(v)
            d1 = (log(fc/kc) + 0.5_dp*v)/a
            bl = fc*0.5_dp*erfc(-d1/sqrt(2.0_dp)) - kc*0.5_dp*erfc(-(d1 - a)/sqrt(2.0_dp))
            e = max(e, abs(cl(l) - bl), abs(cl(l) - pt(l) - (fut(i) - ks(l))))
        end do
        print '(a,es10.2)', 'Gaussian one-factor VIX options against shifted Black: largest error', e
        if (e > 1.0e-7_dp) error stop 'Gaussian VIX options'
    end subroutine gaussian_vix_options

    subroutine nig_vix_options_and_martingales()
        integer, parameter :: np = 40000
        type(vix2_model) :: p
        type(vix2_tables) :: tb
        type(vxx_schedule) :: s
        type(vxx_paths) :: ps
        real(dp) :: ks(3) = [15.0_dp, 19.0_dp, 26.0_dp], cl(3), pt(3), x(np), m, se
        integer :: k, l, i

        p = vix2_model(6.0_dp, 8.0_dp, 0.8_dp, 1.6_dp, 0.5_dp, 6.0_dp, 1.5_dp, 8.0_dp, 1.0_dp, 0.3_dp)
        tb = vix2_prepare(p, mk)
        if (tb%status /= qf_ok) error stop 'prepare NIG'
        s = vxx_standard_schedule(mk)
        k = mk%expiry(2)
        ps = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.04_dp, 0.01_dp, k, np, 9_int64)
        if (ps%status /= qf_ok) error stop 'simulate'
        ! VIX options at the second expiry against the simulated factors
        call vix2_vix_options(p, mk, tb, 2, ks, cl, pt)
        do l = 1, 3
            do i = 1, np
                x(i) = max(vix2_future(p, mk, tb, 2, k, ps%y1(k, i), ps%y2(k, i)) - ks(l), 0.0_dp)
            end do
            call stats(x, m, se)
            print '(a,f6.1,3f10.5)', 'NIG two-factor VIX call, K, COS, MC, se:', ks(l), cl(l), m, se
            if (abs(cl(l) - m) > 4*se + 1.0e-3_dp) error stop 'VIX option COS against MC'
        end do
        ! futures 2..5 are martingales; ER mean 1; VXX forward
        do l = 3, 5
            do i = 1, np
                x(i) = vix2_future(p, mk, tb, l, k, ps%y1(k, i), ps%y2(k, i))
            end do
            call stats(x, m, se)
            print '(a,i0,3f10.5)', 'future ', l, fut(l), m, se
            if (abs(m - fut(l)) > 4*se) error stop 'future not a martingale'
        end do
        call stats(ps%er(k, :), m, se)
        print '(a,2f10.6)', 'ER mean and se', m, se
        if (abs(m - 1) > 4*se) error stop 'ER not a martingale'
        call stats(ps%vxx(k, :), m, se)
        print '(a,3f10.5)', 'VXX forward, mean, se', 30*exp(0.03_dp*mk%t(k)), m, se
        if (abs(m - 30*exp(0.03_dp*mk%t(k))) > 4*se) error stop 'VXX forward'
    end subroutine nig_vix_options_and_martingales

    subroutine single_contract()
        integer, parameter :: np = 40000
        type(vix2_model) :: p
        type(vix2_tables) :: tb
        type(vxx_schedule) :: s
        type(vxx_paths) :: ps
        type(vxx_option_result) :: o
        real(dp) :: v, sd, scale, fc, kc, d1, bl, a, strikes(3) = [24.0_dp, 30.0_dp, 38.0_dp], t3
        integer :: k, j, l

        p = vix2_model(6.0_dp, 3.0_dp, 0.5_dp, 1.4_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        tb = vix2_prepare(p, mk)
        k = mk%expiry(2) + 5
        allocate(s%first(0:mk%n-1), s%second(0:mk%n-1), s%weight(0:mk%n-1))
        s%first = 3
        s%second = 4
        s%weight = 1
        s%last = mk%expiry(3) - 1
        s%status = qf_ok
        ps = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.04_dp, 0.01_dp, k, np, 21_int64)
        t3 = mk%t(mk%expiry(3))
        v = 0
        do j = 0, k - 1
            a = t3 - 0.5_dp*(mk%t(j) + mk%t(j+1))
            v = v + (mk%t(j+1) - mk%t(j))*(p%sigma1*exp(-p%kappa1*a))**2
        end do
        sd = sqrt(v)
        scale = 30*exp(0.03_dp*mk%t(k))/fut(3)
        do l = 1, 3
            o = vxx_european(ps, mk, qf_call, strikes(l), k, 0.04_dp)
            fc = fut(3) - p%c
            kc = strikes(l)/scale - p%c
            d1 = (log(fc/kc) + 0.5_dp*v)/sd
            bl = exp(-0.04_dp*mk%t(k))*scale*(fc*0.5_dp*erfc(-d1/sqrt(2.0_dp)) - kc*0.5_dp*erfc(-(d1 - sd)/sqrt(2.0_dp)))
            print '(a,f6.1,3f10.5)', 'single-contract VXX call, K, MC, closed form, se:', strikes(l), o%price, bl, &
                o%standard_error
            if (abs(o%price - bl) > 4*o%standard_error + 1.0e-4_dp) error stop 'single-contract limit'
        end do
    end subroutine single_contract

    subroutine american()
        type(vix2_model) :: p
        type(vix2_tables) :: tb
        type(vxx_schedule) :: s
        type(vxx_paths) :: tr, pr
        type(vxx_option_result) :: o
        integer :: k

        p = vix2_model(6.0_dp, 8.0_dp, 0.8_dp, 1.6_dp, 0.5_dp, 6.0_dp, 1.5_dp, 8.0_dp, 1.0_dp, 0.3_dp)
        tb = vix2_prepare(p, mk)
        s = vxx_standard_schedule(mk)
        k = 42
        ! r = q = 0: VXX a martingale, no early exercise value
        tr = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.0_dp, 0.0_dp, k, 20000, 31_int64)
        pr = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.0_dp, 0.0_dp, k, 20000, 32_int64)
        o = vxx_american(tr, pr, mk, qf_put, 30.0_dp, k, 0.0_dp)
        print '(a,4f10.5)', 'r = q = 0 put: American, se, European, se', o%price, o%standard_error, o%european, &
            o%european_se
        if (o%price > o%european + 4*(o%standard_error + o%european_se)) error stop 'early exercise at r = q = 0'
        if (o%price < o%european) error stop 'American below European'
        ! high rate: put early exercise
        tr = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.25_dp, 0.0_dp, k, 20000, 33_int64)
        pr = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.25_dp, 0.0_dp, k, 20000, 34_int64)
        o = vxx_american(tr, pr, mk, qf_put, 40.0_dp, k, 0.25_dp)
        print '(a,4f10.5)', 'r = 0.25 deep put: American, se, European, se', o%price, o%standard_error, &
            o%european, o%european_se
        if (.not. (o%price > o%european + 2*o%standard_error)) error stop 'no put premium at a high rate'
        ! high borrow cost: call early exercise
        tr = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.0_dp, 0.4_dp, k, 20000, 35_int64)
        pr = vxx_simulate(p, mk, tb, s, 30.0_dp, 0.0_dp, 0.4_dp, k, 20000, 36_int64)
        o = vxx_american(tr, pr, mk, qf_call, 20.0_dp, k, 0.0_dp)
        print '(a,4f10.5)', 'q = 0.4 deep call: American, se, European, se', o%price, o%standard_error, &
            o%european, o%european_se
        if (.not. (o%price > o%european + 2*o%standard_error)) error stop 'no call premium at a high borrow cost'
    end subroutine american

    subroutine calibration()
        type(vix2_model) :: truth
        type(vix2_tables) :: tb
        type(vix2_slice) :: sl(3)
        type(vix2_fit_result) :: f
        real(dp) :: lo(vix2_nparam), hi(vix2_nparam), start(vix2_nparam), cl(7), pt(7), ks(7), v(vix2_nparam)
        integer :: q

        truth = vix2_model(6.0_dp, 8.0_dp, 0.8_dp, 1.6_dp, 0.5_dp, 6.0_dp, 1.5_dp, 0.0_dp, 0.0_dp, 0.3_dp)
        tb = vix2_prepare(truth, mk)
        do q = 1, 3
            ks = fut(q)*[0.8_dp, 0.9_dp, 1.0_dp, 1.15_dp, 1.3_dp, 1.6_dp, 2.0_dp]
            call vix2_vix_options(truth, mk, tb, q, ks, cl, pt)
            sl(q)%future = q
            sl(q)%strike = ks
            sl(q)%kind = [qf_put, qf_put, qf_call, qf_call, qf_call, qf_call, qf_call]
            sl(q)%price = exp(-0.04_dp*mk%t(mk%expiry(q)))*merge(pt, cl, sl(q)%kind == qf_put)
        end do
        ! free: kappa1, sigma1, sigma2, alpha1, beta1; held: c, kappa2, lambda, Brownian L2
        v = vix2_vector(truth)
        lo = v
        hi = v
        lo(2) = 1
        hi(2) = 30
        lo(4) = 0.3_dp
        hi(4) = 4
        lo(5) = 0.05_dp
        hi(5) = 2
        lo(6) = 2.5_dp
        hi(6) = 30
        lo(7) = -2
        hi(7) = 2
        start = v
        start([2, 4, 5, 6, 7]) = [5.0_dp, 1.2_dp, 0.8_dp, 10.0_dp, 0.5_dp]
        f = vix2_calibrate(mk, sl, 0.04_dp, start, lo, hi, 100)
        print '(a,i0,a,es10.2,a,5f9.4)', 'calibration: ', f%iterations, ' iterations, rmse vol ', f%rmse_vol, &
            '; kappa1, sigma1, sigma2, alpha1, beta1', f%model%kappa1, f%model%sigma1, f%model%sigma2, &
            f%model%alpha1, f%model%beta1
        if (f%status /= qf_ok) error stop 'calibration status'
        if (f%rmse_vol > 1.0e-4_dp) error stop 'calibration rmse'
        if (abs(f%model%kappa1/8 - 1) > 0.02_dp .or. abs(f%model%sigma1/1.6_dp - 1) > 0.02_dp .or. &
            abs(f%model%alpha1/6 - 1) > 0.05_dp) error stop 'calibration parameters'
    end subroutine calibration

    subroutine stats(x, m, se)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: m, se

        m = sum(x)/size(x)
        se = sqrt(sum((x - m)**2)/(size(x) - 1)/size(x))
    end subroutine stats
end program test_vxx

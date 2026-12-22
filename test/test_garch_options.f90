! GARCH SPX and VIX options (qf_garch_options):
! - normal Heston-Nandi: Monte Carlo SPX options against the semi-closed form;
! - normal Heston-Nandi and NAGARCH: the tabulated VIX against the closed form
!   (1/tau) sum E[h], E[h'] affine in h;
! - NIG NAGARCH: S/F a martingale and the 21-day log contract equal to
!   VIX^2 tau/2e4 (the cumulant, the sampler and the VIX table agree);
! - VIX future at 0 equals spot VIX; VIX call - put parity; the NIG VIX smile;
! - joint SPX + VIX calibration (fit_garch_spx_vix) recovers a normal NAGARCH
!   from its own prices (same paths), with the NIG shape held;
! - Realized GARCH (log-linear, with the variance's own noise eta): the VIX
!   table against the closed form E[h_{1+k}] = e^{omega sum beta^i}
!   h^{beta^k} prod M(beta^i), M(c) = E[e^{c (tau1 z + tau2 (z^2 - 1) + eta u)}],
!   the martingale and log-contract checks, and joint recovery.
program test_garch_options
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_call, qf_put
    use qf_garch_options
    use qf_cf_models, only: cfm_black_vol
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_joint, only: vix_option_slice, garch_joint_fit_result, fit_garch_spx_vix
    implicit none
    real(dp), parameter :: ks(9) = [80, 85, 90, 95, 100, 105, 110, 115, 120]
    type(garch_q_parameters) :: hn, nag, nig, rg

    hn = garch_q_parameters(garch_hn, 0.18_dp**2*garch_dt, 1.5e-5_dp, 1.32e-6_dp, 0.589_dp, 421.39_dp, 0.0_dp, &
        0.0_dp)
    nag = garch_q_parameters(garch_nagarch, 1.6e-4_dp, 2.6e-6_dp, 0.11_dp, 0.71_dp, 1.2_dp, 0.0_dp, 0.0_dp)
    nig = nag
    nig%nig_alpha = 1.5_dp
    nig%nig_beta = -0.4_dp
    rg = garch_q_parameters(garch_rg, 1.6e-4_dp, 0.05_dp*(-9.3_dp), 0.05_dp, 0.95_dp, -0.15_dp, 0.0_dp, 0.0_dp, &
        0.2_dp)
    if (.not. all(garch_q_valid([hn, nag, nig, rg]))) error stop 'valid'
    call hn_closed_form()
    call vix_closed_form(hn, 'Heston-Nandi')
    call vix_closed_form(nag, 'NAGARCH')
    call log_contract(nig, 'NIG NAGARCH')
    call log_contract(nag, 'normal NAGARCH')
    call vix_options(nig)
    call recovery(nag, garch_q_parameters(garch_nagarch, 2.5e-4_dp, 4.0e-6_dp, 0.08_dp, 0.75_dp, 0.8_dp, &
        0.0_dp, 0.0_dp), garch_q_parameters(garch_nagarch, 1.0e-5_dp, 1.0e-7_dp, 0.01_dp, 0.3_dp, -1.0_dp, &
        0.0_dp, 0.0_dp), garch_q_parameters(garch_nagarch, 2.0e-3_dp, 5.0e-5_dp, 0.3_dp, 0.95_dp, 3.0_dp, &
        0.0_dp, 0.0_dp), 'NAGARCH')
    call rg_closed_form(rg)
    call log_contract(rg, 'Realized GARCH')
    call recovery(rg, garch_q_parameters(garch_rg, 2.5e-4_dp, -0.7_dp, 0.02_dp, 0.93_dp, -0.1_dp, 0.0_dp, &
        0.0_dp, 0.1_dp), garch_q_parameters(garch_rg, 1.0e-5_dp, -2.0_dp, -0.2_dp, 0.5_dp, -0.6_dp, 0.0_dp, &
        0.0_dp, 0.01_dp), garch_q_parameters(garch_rg, 2.0e-3_dp, 0.0_dp, 0.3_dp, 0.995_dp, 0.2_dp, 0.0_dp, &
        0.0_dp, 0.8_dp), 'Realized GARCH')
    print '(a)', 'test_garch_options: all passed'
contains
    subroutine hn_closed_form()
        type(garch_q_result) :: cf(9), mc(9)
        real(dp) :: t
        integer :: l, j

        do l = 1, 2
            t = merge(0.25_dp, 1.0_dp, l == 1)
            call garch_hn_price_strip([(qf_put, j = 1, 4), (qf_call, j = 1, 5)], 100.0_dp, ks, t, 0.04_dp, &
                0.015_dp, hn, cf)
            call garch_q_price_strip([(qf_put, j = 1, 4), (qf_call, j = 1, 5)], 100.0_dp, ks, t, 0.04_dp, &
                0.015_dp, hn, mc, 40000)
            if (any(cf%status /= qf_ok) .or. any(mc%status /= qf_ok)) error stop 'HN status'
            print '(a,f5.2,a,f8.4,a)', 'Heston-Nandi T =', t, ': largest |MC - closed form|/se', &
                maxval(abs(mc%price - cf%price)/mc%standard_error), ' (9 strikes)'
            do j = 1, 9
                print '(4x,f6.1,2f11.5,f9.5)', ks(j), cf(j)%price, mc(j)%price, mc(j)%standard_error
            end do
            if (.not. all(abs(mc%price - cf%price) <= 4*mc%standard_error + 1.0e-4_dp)) &
                error stop 'HN MC against closed form'
        end do
    end subroutine hn_closed_form

    subroutine vix_closed_form(m, name)
        type(garch_q_parameters), intent(in) :: m
        character(*), intent(in) :: name
        type(garch_vix_table) :: t
        real(dp) :: hs(4), c0, c1, eh, s, exact, e
        integer :: i, k

        t = garch_q_vix_table(m)
        if (t%status /= qf_ok) error stop 'table'
        if (m%kind == garch_hn) then
            c0 = m%omega + m%alpha
        else
            c0 = m%omega
        end if
        c1 = garch_q_persistence(m)
        hs = [0.08_dp, 0.15_dp, 0.3_dp, 0.8_dp]**2*garch_dt
        e = 0
        do i = 1, 4
            eh = hs(i)
            s = 0
            do k = 1, garch_vix_days
                s = s + eh
                eh = c0 + c1*eh
            end do
            exact = 100*sqrt(s/(garch_vix_days*garch_dt))
            e = max(e, abs(garch_q_vix(t, hs(i))/exact - 1))
        end do
        print '(a,a,a,es10.2)', 'normal ', name, ' VIX table against closed form: largest relative error', e
        if (.not. (e <= 1.0e-9_dp)) error stop 'VIX table'
    end subroutine vix_closed_form

    subroutine log_contract(m, name)
        type(garch_q_parameters), intent(in) :: m
        character(*), intent(in) :: name
        type(garch_vix_table) :: t
        real(dp) :: r, rse, lc, lse, expect, km, kse

        call garch_q_log_contract(m, garch_vix_days, 800000, r, rse, lc, lse, kmean=km, kmean_se=kse)
        t = garch_q_vix_table(m)
        expect = garch_q_vix(t, m%h1)**2*garch_vix_days*garch_dt/2.0e4_dp
        print '(a,a,2f10.6,a,3es12.4)', name, ': E[S/F], se', r, rse, '; log contract, VIX^2 tau/2e4, se', lc, &
            expect, lse
        if (.not. (abs(r - 1) <= 4*rse)) error stop 'not a martingale'
        print '(4x,a,2es14.6,a,es10.2)', 'pathwise sum kappa(sqrt h), table:', km, expect, ', se', kse
        if (.not. (abs(lc - expect) <= 4*lse)) error stop 'log contract against VIX table'
        if (.not. (abs(km - expect) <= 4*kse)) error stop 'pathwise log contract against VIX table'
    end subroutine log_contract

    subroutine vix_options(m)
        type(garch_q_parameters), intent(in) :: m
        type(garch_q_vix_result) :: f0, c(5), p(5)
        type(garch_vix_table) :: t
        real(dp) :: kv(5), d
        integer :: j

        t = garch_q_vix_table(m)
        f0 = garch_q_vix_future(m, 0.0_dp)
        print '(a,2f10.5)', 'spot VIX, future at 0:', garch_q_vix(t, m%h1), f0%future
        if (.not. (abs(f0%future - garch_q_vix(t, m%h1)) <= 1.0e-12_dp)) error stop 'future at 0'
        kv = [0.8_dp, 0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]*garch_q_vix(t, m%h1)
        call garch_q_vix_option_strip([(qf_call, j = 1, 5)], m, kv, 0.25_dp, 0.04_dp, c, 40000)
        call garch_q_vix_option_strip([(qf_put, j = 1, 5)], m, kv, 0.25_dp, 0.04_dp, p, 40000)
        d = exp(-0.01_dp)
        if (.not. (maxval(abs(c%price - p%price - d*(c(1)%future - kv))) <= 1.0e-10_dp)) error stop 'VIX parity'
        print '(a,f9.4)', 'NIG NAGARCH 3-month VIX future', c(1)%future
        do j = 1, 5
            print '(4x,a,f7.2,a,f8.4,a,f7.4)', 'K', kv(j), '  call', c(j)%price, '  Black vol', &
                cfm_black_vol(qf_call, c(j)%price, c(1)%future, kv(j), 0.25_dp, d)
        end do
    end subroutine vix_options

    subroutine rg_closed_form(m)
        type(garch_q_parameters), intent(in) :: m
        type(garch_vix_table) :: t
        real(dp) :: hs(4), s, exact, e, lmean, pw, prodm, c
        integer :: i, k, j

        t = garch_q_vix_table(m)
        if (t%status /= qf_ok) error stop 'table'
        hs = [0.08_dp, 0.15_dp, 0.3_dp, 0.8_dp]**2*garch_dt
        e = 0
        do i = 1, 4
            s = 0
            do k = 0, garch_vix_days - 1
                lmean = 0
                prodm = 1
                do j = 0, k - 1
                    c = m%beta**j
                    lmean = lmean + m%omega*c
                    prodm = prodm*exp(-c*m%alpha)/sqrt(1 - 2*c*m%alpha)*exp(c*c*m%asym**2/(2*(1 - 2*c*m%alpha)) &
                        + 0.5_dp*c*c*m%eta**2)
                end do
                pw = m%beta**k
                s = s + exp(lmean + pw*log(hs(i)))*prodm
            end do
            exact = 100*sqrt(s/(garch_vix_days*garch_dt))
            e = max(e, abs(garch_q_vix(t, hs(i))/exact - 1))
        end do
        print '(a,es10.2)', 'normal Realized GARCH VIX table against closed form: largest relative error', e
        ! E[h'] is a power of h, not affine, so linear interpolation in h on the
        ! 241-point grid is not exact: about 3e-4 relative after 20 steps
        if (.not. (e <= 1.0e-3_dp)) error stop 'Realized GARCH VIX table'
    end subroutine rg_closed_form

    subroutine recovery(truth, start, lo, hi, name)
        type(garch_q_parameters), intent(in) :: truth, start, lo, hi
        character(*), intent(in) :: name
        integer, parameter :: np = 4096
        type(heston_price_slice) :: spx(2)
        type(vix_option_slice) :: vix(1)
        type(garch_q_result) :: r(5)
        type(garch_q_vix_result) :: f, o(5)
        type(garch_joint_fit_result) :: fit
        real(dp) :: ft(3), fp(3), e(garch_q_np), tv(garch_q_np), fv(garch_q_np)
        integer :: i, j

        do i = 1, 2
            spx(i)%spot = 100
            spx(i)%maturity = merge(1.0_dp/12, 0.5_dp, i == 1)
            spx(i)%rate = 0.04_dp
            spx(i)%dividend_yield = 0.015_dp
            spx(i)%side = [qf_put, qf_put, qf_call, qf_call, qf_call]
            spx(i)%strike = [85.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 112.0_dp]
            call garch_q_price_strip(spx(i)%side, 100.0_dp, spx(i)%strike, spx(i)%maturity, 0.04_dp, 0.015_dp, &
                truth, r, np)
            spx(i)%price = r%price
        end do
        ft = [1.0_dp, 2.0_dp, 4.0_dp]/12
        do i = 1, 3
            f = garch_q_vix_future(truth, ft(i), np)
            fp(i) = f%future
        end do
        vix(1)%maturity = 1.0_dp/12
        vix(1)%rate = 0.04_dp
        vix(1)%futures = fp(1)
        vix(1)%side = [(qf_call, j = 1, 5)]
        vix(1)%strike = [0.9_dp, 1.0_dp, 1.15_dp, 1.3_dp, 1.6_dp]*fp(1)
        call garch_q_vix_option_strip(vix(1)%side, truth, vix(1)%strike, vix(1)%maturity, vix(1)%rate, o, np)
        vix(1)%price = o%price
        fit = fit_garch_spx_vix(spx, ft, fp, vix, start, lo, hi, [1.0_dp, 1.0_dp, 1.0_dp], paths=np)
        tv = garch_q_vector(truth)
        fv = garch_q_vector(fit%model)
        e = 0
        where (tv /= 0) e = abs(fv/tv - 1)
        print '(a,a,i0,a,i0,a,es10.2,a,es10.2)', name, ' joint recovery: status ', fit%status, ', iterations ', &
            fit%iterations, ', rmse', fit%rmse, ', largest relative parameter error', maxval(e)
        print '(4x,a,8es12.4)', 'fitted h1 omega alpha beta asym nig_a nig_b eta:', fv
        if (.not. (fit%rmse <= 1.0e-8_dp .and. maxval(e) <= 1.0e-4_dp)) error stop 'GARCH joint recovery'
        if (fit%model%nig_alpha /= 0) error stop 'held NIG shape moved'
    end subroutine recovery
end program test_garch_options

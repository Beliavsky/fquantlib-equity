program test_vix_joint
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid
    use qf_heston, only: heston_parameters, heston_result, heston_price_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option
    use qf_vix_options, only: vix_option_black76
    use qf_vix_joint, only: vix_option_slice, vix_joint_fit_result, fit_heston_spx_vix, heston_spx_vix_residuals, &
        three_halves_joint_fit_result, fit_three_halves_spx_vix, three_halves_spx_vix_residuals, &
        four_two_joint_fit_result, fit_four_two_spx_vix, four_two_spx_vix_residuals, svvj_joint_fit_result, &
        fit_svvj_spx_vix, fit_svcj_spx_vix, svvj_spx_vix_residuals, svcj_staged_result, fit_svcj_staged
    use qf_three_halves, only: three_halves_parameters, three_halves_result, three_halves_price_strip, &
        three_halves_vix_future_result, three_halves_vix_future, three_halves_vix_option_result, &
        three_halves_vix_option_strip
    use qf_four_two, only: four_two_parameters, four_two_result, four_two_price_strip, four_two_vix_future_result, &
        four_two_vix_future, four_two_vix_option_result, four_two_vix_option_strip
    use qf_svvj, only: svvj_parameters, svvj_result, svvj_price_strip, svvj_vix_future_result, svvj_vix_future, &
        svvj_vix_option_result, svvj_vix_option_strip
    implicit none
    real(dp), parameter :: s0 = 5000, r = 0.04_dp, q = 0.012_dp
    real(dp), parameter :: spx_t(3) = [0.1_dp, 0.25_dp, 0.5_dp], fut_t(3) = [0.05_dp, 0.13_dp, 0.21_dp]
    real(dp), parameter :: moneyness(9) = [0.8_dp, 0.85_dp, 0.9_dp, 0.95_dp, 1.0_dp, 1.04_dp, 1.08_dp, 1.12_dp, &
        1.16_dp]
    real(dp), parameter :: vix_m(5) = [0.85_dp, 1.0_dp, 1.15_dp, 1.3_dp, 1.5_dp]
    type(heston_parameters), parameter :: truth = heston_parameters(0.05_dp, 2.5_dp, 0.045_dp, 0.7_dp, -0.7_dp)
    type(heston_parameters), parameter :: start = heston_parameters(0.03_dp, 1.5_dp, 0.06_dp, 0.4_dp, -0.4_dp)
    type(heston_parameters), parameter :: lower = heston_parameters(0.001_dp, 0.05_dp, 0.001_dp, 0.05_dp, -0.99_dp)
    type(heston_parameters), parameter :: upper = heston_parameters(1.0_dp, 15.0_dp, 1.0_dp, 3.0_dp, 0.99_dp)
    type(heston_price_slice) :: spx(3)
    type(vix_option_slice) :: vix(2), skewed(2)
    type(heston_vix_future_result) :: fut
    type(heston_vix_option_result) :: opt
    type(heston_result) :: hr(9)
    type(vix_joint_fit_result) :: joint, spx_only, bad
    real(dp) :: fut_price(3), res(9*3 + 3 + 5*2), blocks(3), f
    integer :: i, j, nf
    integer(int64) :: ne
    logical :: ok

    ! Consistent synthetic market from one Heston parameter set.
    do i = 1, 3
        spx(i)%spot = s0
        spx(i)%maturity = spx_t(i)
        spx(i)%rate = r
        spx(i)%dividend_yield = q
        f = s0*exp((r - q)*spx_t(i))
        spx(i)%strike = f*moneyness
        spx(i)%side = merge(qf_call, qf_put, moneyness >= 1)
        call heston_price_strip(spx(i)%side, s0, spx(i)%strike, spx_t(i), r, q, truth, hr, ne, nf)
        if (any(hr%status /= qf_ok)) error stop 'SPX prices'
        spx(i)%price = hr%price
    end do
    do i = 1, 3
        fut = heston_vix_future(truth, fut_t(i))
        fut_price(i) = fut%price
    end do
    do i = 1, 2
        vix(i)%maturity = fut_t(i)
        vix(i)%rate = r
        vix(i)%futures = fut_price(i)
        vix(i)%strike = fut_price(i)*vix_m
        vix(i)%side = merge(qf_call, qf_put, vix_m >= 1)
        allocate(vix(i)%price(5))
        do j = 1, 5
            opt = heston_vix_option(vix(i)%side(j), truth, vix(i)%strike(j), fut_t(i), r)
            vix(i)%price(j) = opt%price
        end do
    end do

    ! Residuals vanish at the truth, in every block.
    call heston_spx_vix_residuals(truth, spx, fut_t, fut_price, vix, [1.0_dp, 1.0_dp, 1.0_dp], res, blocks, ok)
    if (.not. ok .or. maxval(blocks) > 1.0e-9_dp) error stop 'residuals at the truth'

    ! Joint fit recovers the generating parameters.
    joint = fit_heston_spx_vix(spx, fut_t, fut_price, vix, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp])
    if (joint%status /= qf_ok .or. joint%rank /= 5) error stop 'joint fit status'
    if (maxval(abs([joint%model%v0/truth%v0, joint%model%kappa/truth%kappa, joint%model%theta/truth%theta, &
        joint%model%sigma/truth%sigma, joint%model%rho/truth%rho] - 1)) > 1.0e-4_dp) error stop 'joint recovery'

    ! Inconsistent market: VIX options with an upward-sloping smile (Black-76 on
    ! the Heston futures, vol rising with strike). Heston cannot produce it.
    do i = 1, 2
        skewed(i) = vix(i)
        skewed(i)%price = vix_option_black76(vix(i)%side, vix(i)%futures, vix(i)%strike, vix(i)%maturity, r, &
            0.9_dp + 0.8_dp*log(vix_m))
    end do
    spx_only = fit_heston_spx_vix(spx, fut_t, fut_price, skewed, start, lower, upper, [1.0_dp, 0.0_dp, 0.0_dp])
    joint = fit_heston_spx_vix(spx, fut_t, fut_price, skewed, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp])
    if (spx_only%status /= qf_ok .or. joint%status /= qf_ok) error stop 'diagnostic fit status'
    ! SPX alone is Heston: it fits, and the VIX futures follow for free.
    if (spx_only%spx_rmse > 1.0e-8_dp .or. spx_only%futures_rmse > 1.0e-6_dp) error stop 'SPX-only fit'
    ! The skewed VIX smile is far from the SPX-implied one ...
    if (spx_only%options_rmse < 1.0e-2_dp) error stop 'VIX smile mismatch under the SPX fit'
    ! ... and fitting it jointly trades SPX error for a smaller (still large) VIX error.
    if (.not. (joint%options_rmse < spx_only%options_rmse)) error stop 'joint lowers the VIX error'
    if (.not. (joint%spx_rmse > spx_only%spx_rmse)) error stop 'at a cost on SPX'
    if (joint%options_rmse < 1.0e-3_dp) error stop 'Heston cannot fit an upward VIX smile'

    ! Input checks.
    bad = fit_heston_spx_vix(spx, fut_t, fut_price, vix, start, lower, upper, [0.0_dp, 0.0_dp, 0.0_dp])
    if (bad%status /= qf_invalid) error stop 'all-zero weights'
    bad = fit_heston_spx_vix(spx, fut_t, fut_price(1:2), vix, start, lower, upper, [1.0_dp, 1.0_dp, 1.0_dp])
    if (bad%status /= qf_invalid) error stop 'futures size mismatch'
    call three_halves_recovery()
    call four_two_fit()
    call svvj_fit(svvj_parameters(0.04_dp, 3.0_dp, 0.03_dp, 0.5_dp, -0.7_dp, 2.0_dp, 0.05_dp), .false.)
    call svvj_fit(svvj_parameters(0.04_dp, 3.0_dp, 0.03_dp, 0.5_dp, -0.5_dp, 2.0_dp, 0.05_dp, -0.04_dp, -1.0_dp, &
        0.05_dp), .true.)
contains
    ! A small SVVJ (svcj = .false.) or SVCJ market: residuals vanish at the
    ! truth, and a fit from a perturbed start returns to it. lambda and eta are
    ! tied together by these 16 rows (the VIX futures fix lambda eta/kappa),
    ! so the test checks the fit and the identified combination, not each
    ! parameter. The ten-parameter SVCJ fit, on 16 rows, is checked for
    ! progress only.
    subroutine svvj_fit(tsv, svcj)
        type(svvj_parameters), intent(in) :: tsv
        logical, intent(in) :: svcj
        type(svvj_parameters), parameter :: losv = svvj_parameters(0.001_dp, 0.1_dp, 0.001_dp, 0.05_dp, -0.99_dp, &
            0.01_dp, 0.001_dp, -0.5_dp, -5.0_dp, 0.001_dp)
        type(svvj_parameters), parameter :: hisv = svvj_parameters(1.0_dp, 50.0_dp, 1.0_dp, 5.0_dp, 0.9_dp, &
            50.0_dp, 1.0_dp, 0.5_dp, 5.0_dp, 0.5_dp)
        type(svvj_parameters) :: st
        type(heston_price_slice) :: ssv(2)
        type(vix_option_slice) :: vsv(1)
        type(svvj_result) :: psv(5)
        type(svvj_vix_future_result) :: fsv
        type(svvj_vix_option_result) :: osv(4)
        type(svvj_joint_fit_result) :: fit
        type(svcj_staged_result) :: staged
        real(dp) :: ft(2), fp(2), rsv(5*2 + 2 + 4), bsv(3), mny5(5), vm4(4), rmse0
        integer :: k, calls

        mny5 = [0.85_dp, 0.95_dp, 1.0_dp, 1.05_dp, 1.12_dp]
        vm4 = [0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        do k = 1, 2
            ssv(k)%spot = s0
            ssv(k)%maturity = merge(0.1_dp, 0.4_dp, k == 1)
            ssv(k)%rate = r
            ssv(k)%dividend_yield = q
            ssv(k)%strike = s0*exp((r - q)*ssv(k)%maturity)*mny5
            ssv(k)%side = merge(qf_call, qf_put, mny5 >= 1)
            call svvj_price_strip(ssv(k)%side, s0, ssv(k)%strike, ssv(k)%maturity, r, q, tsv, psv, calls)
            if (any(psv%status /= qf_ok)) error stop 'SVVJ SPX prices'
            ssv(k)%price = psv%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            fsv = svvj_vix_future(tsv, ft(k))
            if (fsv%status /= qf_ok) error stop 'SVVJ future'
            fp(k) = fsv%price
        end do
        vsv(1)%maturity = ft(1)
        vsv(1)%rate = r
        vsv(1)%futures = fp(1)
        vsv(1)%strike = fp(1)*vm4
        vsv(1)%side = merge(qf_call, qf_put, vm4 >= 1)
        call svvj_vix_option_strip(vsv(1)%side, tsv, vsv(1)%strike, ft(1), r, osv)
        if (any(osv%status /= qf_ok)) error stop 'SVVJ VIX options'
        vsv(1)%price = osv%price
        call svvj_spx_vix_residuals(tsv, ssv, ft, fp, vsv, [1.0_dp, 1.0_dp, 1.0_dp], rsv, bsv, ok)
        if (.not. ok .or. maxval(bsv) > 1.0e-9_dp) error stop 'SVVJ residuals at the truth'
        st = svvj_parameters(0.042_dp, 2.8_dp, 0.032_dp, 0.47_dp, -0.66_dp, 1.7_dp, 0.056_dp)
        if (svcj) then
            st = svvj_parameters(0.042_dp, 2.8_dp, 0.032_dp, 0.47_dp, -0.47_dp, 1.8_dp, 0.054_dp, -0.036_dp, &
                -0.9_dp, 0.055_dp)
            call svvj_spx_vix_residuals(st, ssv, ft, fp, vsv, [1.0_dp, 1.0_dp, 1.0_dp], rsv, bsv, ok)
            rmse0 = sqrt(sum(rsv**2)/size(rsv))
            fit = fit_svcj_spx_vix(ssv, ft, fp, vsv, st, losv, hisv, [1.0_dp, 1.0_dp, 1.0_dp], 15)
            if (fit%status == qf_invalid .or. fit%iterations < 1) error stop 'SVCJ joint fit ran'
            if (.not. (fit%rmse < 1.0e-2_dp*rmse0)) error stop 'SVCJ joint fit progress'
            st%rho_j = 25
            fit = fit_svcj_spx_vix(ssv, ft, fp, vsv, st, losv, hisv, [1.0_dp, 1.0_dp, 1.0_dp])
            if (fit%status /= qf_invalid) error stop 'SVCJ invalid start'
            ! Staged from a generic start: Heston, then SVVJ, then SVCJ from
            ! start's price jumps and two more.
            staged = fit_svcj_staged(ssv, ft, fp, vsv, svvj_parameters(0.05_dp, 2.0_dp, 0.04_dp, 0.6_dp, -0.6_dp, &
                1.0_dp, 0.05_dp, -0.02_dp, -0.5_dp, 0.03_dp), losv, hisv, [1.0_dp, 1.0_dp, 1.0_dp], 15, &
                reshape([-0.05_dp, 5.0_dp, 0.05_dp, -0.03_dp, -1.0_dp, 0.04_dp], [3, 2]))
            if (any([staged%heston%status, staged%svvj%status, staged%svcj%status] == qf_invalid)) &
                error stop 'staged SVCJ ran'
            if (staged%svcj_start < 1 .or. staged%svcj_start > 3) error stop 'staged SVCJ start index'
            if (.not. (staged%svvj%rmse <= staged%heston%rmse .and. staged%svcj%rmse <= staged%svvj%rmse)) &
                error stop 'staged SVCJ improves by stage'
            ! 15 iterations a stage from this generic start reach about 6e-4
            ! (Heston 9.3e-4, SVVJ 6.9e-4): progress, not convergence.
            if (.not. (staged%svcj%rmse < 0.8_dp*staged%heston%rmse)) error stop 'staged SVCJ progress'
            if (staged%evaluations < staged%heston%evaluations + staged%svvj%evaluations + &
                staged%svcj%evaluations) error stop 'staged SVCJ evaluations'
            return
        end if
        fit = fit_svvj_spx_vix(ssv, ft, fp, vsv, st, losv, hisv, [1.0_dp, 1.0_dp, 1.0_dp], 40)
        if (fit%status == qf_invalid .or. fit%iterations < 1) error stop 'SVVJ joint fit ran'
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop 'SVVJ joint fit rmse'
        ! The long-run mean variance theta + lambda eta/kappa is identified.
        if (abs((fit%model%theta + fit%model%lambda*fit%model%eta/fit%model%kappa)/ &
            (tsv%theta + tsv%lambda*tsv%eta/tsv%kappa) - 1) > 1.0e-3_dp) error stop 'SVVJ long-run variance'
        fit = fit_svvj_spx_vix(ssv, ft, fp, vsv, svvj_parameters(0.04_dp, 3.0_dp, 0.03_dp, 0.5_dp, -0.7_dp, &
            -1.0_dp, 0.05_dp), losv, hisv, [1.0_dp, 1.0_dp, 1.0_dp])
        if (fit%status /= qf_invalid) error stop 'SVVJ invalid start'
    end subroutine svvj_fit

    ! A small 4/2 market (VIX floor about 13 points): residuals vanish at the
    ! truth, a fit from 2% off returns to the pricers' noise, and a start that
    ! breaks Feller with b > 0 is rejected. Seven parameters on 16 rows are not
    ! all identified, so the test checks the fit, not the parameters.
    subroutine four_two_fit()
        type(four_two_parameters), parameter :: t42 = four_two_parameters(0.04_dp, 3.0_dp, 0.05_dp, 0.4_dp, &
            -0.6_dp, 0.9_dp, 0.005_dp)
        type(four_two_parameters), parameter :: lo42 = four_two_parameters(0.001_dp, 0.1_dp, 0.001_dp, 0.05_dp, &
            -0.99_dp, 0.01_dp, 1.0e-4_dp)
        type(four_two_parameters), parameter :: hi42 = four_two_parameters(1.0_dp, 50.0_dp, 1.0_dp, 5.0_dp, 0.9_dp, &
            3.0_dp, 1.0_dp)
        type(heston_price_slice) :: s42(2)
        type(vix_option_slice) :: v42(1)
        type(four_two_result) :: p42(5)
        type(four_two_vix_future_result) :: f42
        type(four_two_vix_option_result) :: o42(4)
        type(four_two_joint_fit_result) :: fit
        real(dp) :: ft(2), fp(2), r42(5*2 + 2 + 4), b42(3), mny5(5), vm4(4)
        integer :: k, calls

        mny5 = [0.85_dp, 0.95_dp, 1.0_dp, 1.05_dp, 1.12_dp]
        vm4 = [0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        do k = 1, 2
            s42(k)%spot = s0
            s42(k)%maturity = merge(0.1_dp, 0.4_dp, k == 1)
            s42(k)%rate = r
            s42(k)%dividend_yield = q
            s42(k)%strike = s0*exp((r - q)*s42(k)%maturity)*mny5
            s42(k)%side = merge(qf_call, qf_put, mny5 >= 1)
            call four_two_price_strip(s42(k)%side, s0, s42(k)%strike, s42(k)%maturity, r, q, t42, p42, calls)
            if (any(p42%status /= qf_ok)) error stop '4/2 SPX prices'
            s42(k)%price = p42%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f42 = four_two_vix_future(t42, ft(k))
            if (f42%status /= qf_ok) error stop '4/2 future'
            fp(k) = f42%price
        end do
        v42(1)%maturity = ft(1)
        v42(1)%rate = r
        v42(1)%futures = fp(1)
        v42(1)%strike = fp(1)*vm4
        v42(1)%side = merge(qf_call, qf_put, vm4 >= 1)
        call four_two_vix_option_strip(v42(1)%side, t42, v42(1)%strike, ft(1), r, o42)
        if (any(o42%status /= qf_ok)) error stop '4/2 VIX options'
        v42(1)%price = o42%price
        call four_two_spx_vix_residuals(t42, s42, ft, fp, v42, [1.0_dp, 1.0_dp, 1.0_dp], r42, b42, ok)
        if (.not. ok .or. maxval(b42) > 1.0e-9_dp) error stop '4/2 residuals at the truth'
        fit = fit_four_two_spx_vix(s42, ft, fp, v42, four_two_parameters(0.0408_dp, 2.94_dp, 0.051_dp, 0.392_dp, &
            -0.612_dp, 0.918_dp, 0.0049_dp), lo42, hi42, [1.0_dp, 1.0_dp, 1.0_dp], 20)
        if (fit%status == qf_invalid .or. fit%iterations < 1) error stop '4/2 joint fit ran'
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop '4/2 joint fit rmse'
        if (fit%start_index /= 1) error stop '4/2 start index'
        fit = fit_four_two_spx_vix(s42, ft, fp, v42, four_two_parameters(0.04_dp, 3.0_dp, 0.05_dp, 0.6_dp, &
            -0.6_dp, 0.9_dp, 0.005_dp), lo42, hi42, [1.0_dp, 1.0_dp, 1.0_dp])
        if (fit%status /= qf_invalid) error stop '4/2 start breaking Feller'
        ! Multi-start: an invalid extra start is skipped, and the best fit is kept.
        fit = fit_four_two_spx_vix(s42, ft, fp, v42, four_two_parameters(0.0408_dp, 2.94_dp, 0.051_dp, 0.392_dp, &
            -0.612_dp, 0.918_dp, 0.0049_dp), lo42, hi42, [1.0_dp, 1.0_dp, 1.0_dp], 20, &
            [four_two_parameters(0.04_dp, 3.0_dp, 0.05_dp, 0.6_dp, -0.6_dp, 0.9_dp, 0.005_dp), &
            four_two_parameters(0.039_dp, 3.05_dp, 0.0495_dp, 0.405_dp, -0.59_dp, 0.89_dp, 0.0051_dp)])
        if (fit%status == qf_invalid .or. fit%start_index == 2) error stop '4/2 multi-start'
        if (.not. (fit%rmse < 1.0e-6_dp)) error stop '4/2 multi-start rmse'
    end subroutine four_two_fit

    ! A small market from one 3/2 parameter set: residuals vanish there, and the
    ! joint fit recovers it from a perturbed start.
    subroutine three_halves_recovery()
        type(three_halves_parameters), parameter :: t32 = three_halves_parameters(0.05_dp, 15.0_dp, 0.06_dp, &
            6.0_dp, -0.8_dp)
        type(heston_price_slice) :: s32(2)
        type(vix_option_slice) :: v32(1)
        type(three_halves_result) :: p32(5)
        type(three_halves_vix_future_result) :: f32
        type(three_halves_vix_option_result) :: o32(4)
        type(three_halves_joint_fit_result) :: fit
        real(dp) :: ft(2), fp(2), r32(5*2 + 2 + 4), b32(3), mny5(5), vm4(4), est(5), tru(5)
        integer :: k, calls

        mny5 = [0.85_dp, 0.95_dp, 1.0_dp, 1.05_dp, 1.12_dp]
        vm4 = [0.9_dp, 1.0_dp, 1.2_dp, 1.5_dp]
        do k = 1, 2
            s32(k)%spot = s0
            s32(k)%maturity = merge(0.1_dp, 0.4_dp, k == 1)
            s32(k)%rate = r
            s32(k)%dividend_yield = q
            s32(k)%strike = s0*exp((r - q)*s32(k)%maturity)*mny5
            s32(k)%side = merge(qf_call, qf_put, mny5 >= 1)
            call three_halves_price_strip(s32(k)%side, s0, s32(k)%strike, s32(k)%maturity, r, q, t32, p32, calls)
            if (any(p32%status /= qf_ok)) error stop '3/2 SPX prices'
            s32(k)%price = p32%price
        end do
        ft = [0.05_dp, 0.15_dp]
        do k = 1, 2
            f32 = three_halves_vix_future(t32, ft(k))
            fp(k) = f32%price
        end do
        v32(1)%maturity = ft(1)
        v32(1)%rate = r
        v32(1)%futures = fp(1)
        v32(1)%strike = fp(1)*vm4
        v32(1)%side = merge(qf_call, qf_put, vm4 >= 1)
        call three_halves_vix_option_strip(v32(1)%side, t32, v32(1)%strike, ft(1), r, o32)
        v32(1)%price = o32%price
        call three_halves_spx_vix_residuals(t32, s32, ft, fp, v32, [1.0_dp, 1.0_dp, 1.0_dp], r32, b32, ok)
        if (.not. ok .or. maxval(b32) > 1.0e-9_dp) error stop '3/2 residuals at the truth'
        fit = fit_three_halves_spx_vix(s32, ft, fp, v32, three_halves_parameters(0.045_dp, 13.0_dp, 0.055_dp, 5.4_dp, &
            -0.72_dp), three_halves_parameters(0.001_dp, 0.1_dp, 0.001_dp, 0.5_dp, -0.99_dp), &
            three_halves_parameters(1.0_dp, 100.0_dp, 1.0_dp, 30.0_dp, 0.5_dp), [1.0_dp, 1.0_dp, 1.0_dp])
        est = [fit%model%v0, fit%model%kappa, fit%model%theta, fit%model%epsilon, fit%model%rho]
        tru = [t32%v0, t32%kappa, t32%theta, t32%epsilon, t32%rho]
        if (fit%status /= qf_ok .or. fit%rank /= 5) error stop '3/2 joint fit status'
        if (maxval(abs(est/tru - 1)) > 1.0e-4_dp) error stop '3/2 joint recovery'
    end subroutine three_halves_recovery
end program test_vix_joint

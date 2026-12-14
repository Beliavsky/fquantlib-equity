program test_vix_joint
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid
    use qf_heston, only: heston_parameters, heston_result, heston_price_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option
    use qf_vix_options, only: vix_option_black76
    use qf_vix_joint, only: vix_option_slice, vix_joint_fit_result, fit_heston_spx_vix, heston_spx_vix_residuals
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
end program test_vix_joint

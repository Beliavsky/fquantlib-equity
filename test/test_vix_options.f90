program test_vix_options
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, iv_result
    use qf_heston, only: heston_parameters, heston_result, heston_cos_price
    use qf_heston_calibration, only: heston_fit_result
    use qf_sabr, only: sabr_parameters
    use qf_sabr_smile, only: sabr_fit_result
    use qf_vix_options, only: vix_option_black76, vix_option_implied_vol, vix_option_heston, &
        fit_vix_option_heston, vix_option_sabr_vol, vix_option_sabr, fit_vix_option_sabr
    implicit none
    real(dp), parameter :: f = 18, t = 30.0_dp/365, r = 0.04_dp
    real(dp) :: k(13), p(13), vol(13), vh(13), vl(13), c1, c2
    integer :: side(13), i
    type(iv_result) :: iv(13)
    type(heston_result) :: hp(13), hq
    type(heston_parameters) :: truth
    type(heston_fit_result) :: hfit
    type(sabr_fit_result) :: sfit
    type(sabr_parameters) :: sm

    k = [12, 14, 15, 16, 17, 18, 19, 20, 22, 25, 30, 40, 54]
    side = qf_call
    where (k < f) side = qf_put

    ! Black-76: parity on the future and an implied-volatility round trip.
    c1 = vix_option_black76(qf_call, f, 20.0_dp, t, r, 0.9_dp)
    c2 = vix_option_black76(qf_put, f, 20.0_dp, t, r, 0.9_dp)
    if (abs(c1 - c2 - exp(-r*t)*(f - 20)) > 1.0e-12_dp) error stop 'Black-76 parity'
    p = vix_option_black76(side, f, k, t, r, 0.9_dp)
    iv = vix_option_implied_vol(side, f, k, t, r, p)
    if (any(iv%status /= qf_ok) .or. maxval(abs(iv%vol - 0.9_dp)) > 1.0e-9_dp) error stop 'implied vol round trip'
    if (.not. ieee_is_nan(vix_option_black76(qf_call, -1.0_dp, 20.0_dp, t, r, 0.9_dp))) error stop 'bad futures'

    ! Heston on the future: rho > 0 makes the smile rise with strike, rho < 0 fall.
    truth = heston_parameters(0.8_dp, 6.0_dp, 0.6_dp, 4.0_dp, 0.6_dp)
    hp = vix_option_heston(side, f, k, t, r, truth)
    if (any(hp%status /= qf_ok)) error stop 'Heston status'
    iv = vix_option_implied_vol(side, f, k, t, r, hp%price)
    vh = iv%vol
    if (any(iv%status /= qf_ok)) error stop 'Heston implied vols'
    if (.not. (vh(12) > vh(6) .and. vh(6) > vh(2))) error stop 'rho > 0 slopes upward'
    hp = vix_option_heston(side, f, k, t, r, heston_parameters(0.8_dp, 6.0_dp, 0.6_dp, 4.0_dp, -0.6_dp))
    iv = vix_option_implied_vol(side, f, k, t, r, hp%price)
    vl = iv%vol
    if (.not. (vl(12) < vl(6) .and. vl(6) < vl(2))) error stop 'rho < 0 slopes downward'
    ! No vol of variance and v0 = theta: Black-76 at sqrt(v0).
    hq = vix_option_heston(qf_call, f, 22.0_dp, t, r, heston_parameters(0.64_dp, 3.0_dp, 0.64_dp, 1.0e-8_dp, 0.5_dp))
    if (abs(hq%price - vix_option_black76(qf_call, f, 22.0_dp, t, r, 0.8_dp)) > 1.0e-8_dp) error stop 'Black limit'
    ! Deep call wing with rho > 0 and large vol of vol (moment explosion):
    ! Fourier and COS agree, and prices decrease and are convex in strike.
    do i = 9, 13
        hq = heston_cos_price(qf_call, f, k(i), t, r, r, truth)
        hp(i) = vix_option_heston(qf_call, f, k(i), t, r, truth)
        if (hq%status /= qf_ok .or. abs(hq%price - hp(i)%price) > 1.0e-7_dp) error stop 'Fourier vs COS in the call wing'
    end do
    hp = vix_option_heston(qf_call, f, [30.0_dp, 36.0_dp, 42.0_dp, 48.0_dp, 54.0_dp, 60.0_dp, 66.0_dp, 72.0_dp, &
        78.0_dp, 84.0_dp, 90.0_dp, 96.0_dp, 102.0_dp], t, r, truth)
    if (any(hp(2:)%price >= hp(:12)%price) .or. any(hp(3:)%price - 2*hp(2:12)%price + hp(:11)%price < 0)) &
        error stop 'wing monotone and convex'

    ! Calibration recovers the generating parameters from exact premiums.
    hp = vix_option_heston(side, f, k, t, r, truth)
    hfit = fit_vix_option_heston(f, t, r, side, k, hp%price, &
        start=heston_parameters(0.5_dp, 3.0_dp, 0.9_dp, 2.0_dp, 0.2_dp), &
        lower=heston_parameters(0.01_dp, 0.01_dp, 0.01_dp, 0.05_dp, -0.95_dp), &
        upper=heston_parameters(20.0_dp, 50.0_dp, 20.0_dp, 30.0_dp, 0.95_dp), max_iterations=300)
    if (hfit%status /= qf_ok) error stop 'Heston fit status'
    hp = vix_option_heston(side, f, k, t, r, hfit%model)
    iv = vix_option_implied_vol(side, f, k, t, r, hp%price)
    if (maxval(abs(iv%vol - vh)) > 1.0e-4_dp) error stop 'Heston fit reprices the smile'
    if (hfit%model%rho <= 0) error stop 'Heston fit keeps rho > 0'

    ! SABR (beta = 1) round trip on the future.
    sm = sabr_parameters(0.85_dp, 1.0_dp, 2.5_dp, 0.45_dp)
    vol = vix_option_sabr_vol(f, k, t, sm)
    if (.not. (vol(12) > vol(6))) error stop 'SABR rho > 0 slopes upward'
    sfit = fit_vix_option_sabr(f, t, k, vol)
    if (sfit%status /= qf_ok .or. sfit%rms > 1.0e-8_dp) error stop 'SABR fit'
    if (abs(sfit%model%nu - 2.5_dp) > 1.0e-5_dp .or. abs(sfit%model%rho - 0.45_dp) > 1.0e-5_dp) error stop 'SABR params'
    if (abs(vix_option_sabr(qf_call, f, 25.0_dp, t, r, sm) - &
        vix_option_black76(qf_call, f, 25.0_dp, t, r, vix_option_sabr_vol(f, 25.0_dp, t, sm))) > 0) &
        error stop 'SABR price'
end program test_vix_options

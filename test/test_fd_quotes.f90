program test_fd_quotes
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_outside_bounds,qf_ill_conditioned, &
        bsm_price_greeks,bsm_result
    use qf_fd, only: fd_result,finite_difference_price,cash_dividends,make_cash_dividends
    use qf_fd_iv, only: fd_iv_flat,fd_iv_result,fd_implied_vol,fd_implied_vol_batch
    use qf_fd_quotes, only: fd_bid_ask_result,fd_bid_ask_iv,fd_quote_iv_triplet,bid_ask_ok,bid_ask_partial, &
        bid_ask_unavailable,bid_ask_trial,bid_ask_invalid
    implicit none
    type(fd_bid_ask_result) :: band,locked,trial,invalid,expire,rows(2)
    type(bsm_result) :: european(2)
    type(fd_result) :: cash(2)
    type(fd_iv_result) :: midpoint,mid_ref,ref_bid,ref_ask,cached(3),separate(3),empty(0)
    type(cash_dividends) :: schedule
    real(dp) :: mid,half,nan
    integer :: status,triplet_count

    ! Wide spread on an OTM call: even with exact prices the local vega
    ! approximation does not recover the two endpoint vols.
    european = bsm_price_greeks(qf_call,70._dp,100._dp,1._dp,.02_dp,0._dp,[.25_dp,.55_dp])
    band = fd_bid_ask_iv(qf_call,70._dp,100._dp,1._dp,.02_dp,0._dp, &
        european(1)%price,european(2)%price,480,720,american=.false.)
    if (band%status /= bid_ask_ok) error stop 'European band'
    if (abs(band%bid%vol-.25_dp) > .00015_dp .or. abs(band%ask%vol-.55_dp) > .00015_dp) &
        error stop 'European endpoint IVs'
    half = (european(2)%price-european(1)%price)/2
    mid = european(1)%price+half
    midpoint = fd_implied_vol(qf_call,70._dp,100._dp,1._dp,.02_dp,0._dp,mid,480,720, &
        american=.false.,quote_tol=half)
    if (abs((midpoint%vol-band%bid%vol) - (band%ask%vol-midpoint%vol)) < .01_dp) error stop 'test lacks asymmetry'
    if (abs(band%width-(band%ask%vol-band%bid%vol)) > 1.e-15_dp) error stop 'band width'

    ! Cash jump + American exercise with a strictly increasing price curve.
    call make_cash_dividends([.2_dp,.7_dp],[1.25_dp,1.5_dp],schedule,status)
    if (status /= qf_ok) error stop 'cash schedule'
    cash = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,[.23_dp,.31_dp], &
        160,240,dividends=schedule)
    if (any(cash%status /= qf_ok)) error stop 'cash prices'
    rows = fd_bid_ask_iv(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp, &
        cash(1)%price,cash%price,160,240,dividends=schedule)
    locked = rows(1)
    band = rows(2)
    if (band%status /= bid_ask_ok) error stop 'American cash band'
    if (abs(band%bid%vol-.23_dp) > 1.e-8_dp .or. abs(band%ask%vol-.31_dp) > 1.e-8_dp) &
        error stop 'cash endpoint IVs'
    if (max(abs(band%bid%price_error),abs(band%ask%price_error)) > 1.e-8_dp) error stop 'endpoint repricing'
    if (locked%status /= bid_ask_ok .or. locked%width /= 0) error stop 'locked width'
    if (locked%evaluations /= locked%bid%evaluations .or. locked%bid%vol /= locked%ask%vol) &
        error stop 'locked quote should solve once'
    trial = fd_bid_ask_iv(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(1)%price,cash(2)%price, &
        160,240,dividends=schedule,quote_tol=1._dp)
    if (trial%status /= bid_ask_trial .or. trial%bid%status /= qf_ill_conditioned) error stop 'trial classification'
    if (.not. ieee_is_nan(trial%width) .or. ieee_is_nan(trial%ask%vol)) error stop 'trial width/endpoint'

    band = fd_bid_ask_iv(qf_put,50._dp,100._dp,1._dp,.04_dp,0._dp,50._dp,50.2_dp,160,240)
    if (band%status /= bid_ask_partial .or. band%bid%status /= fd_iv_flat .or. band%ask%status /= qf_ok) &
        error stop 'intrinsic plateau should leave only ask IV'
    if (.not. ieee_is_nan(band%bid%vol) .or. .not. ieee_is_nan(band%width)) error stop 'plateau bounds'

    band = fd_bid_ask_iv(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,7._dp,100.1_dp,96,128,american=.false.)
    if (band%status /= bid_ask_partial .or. band%bid%status /= qf_ok .or. band%ask%status /= qf_outside_bounds) &
        error stop 'bounds should leave only bid IV'

    expire = fd_bid_ask_iv(qf_put,50._dp,100._dp,0._dp,.04_dp,0._dp,50._dp,50._dp,160,240)
    if (expire%status /= bid_ask_unavailable .or. expire%bid%status /= qf_expired) error stop 'expired'
    invalid = fd_bid_ask_iv(qf_put,50._dp,100._dp,1._dp,.04_dp,0._dp,50._dp,49._dp,160,240)
    if (invalid%status /= bid_ask_invalid .or. invalid%evaluations /= 0) error stop 'crossed'
    nan = ieee_value(0._dp,ieee_quiet_nan)
    invalid = fd_bid_ask_iv(qf_put,50._dp,100._dp,1._dp,.04_dp,0._dp,nan,49._dp,160,240)
    if (invalid%status /= bid_ask_invalid .or. invalid%evaluations /= 0) error stop 'nonfinite'
    ! Verify that memoization changes only counts, including a no-root
    ! quote between two valid ones and a repeated quote with a different tolerance.
    half = (cash(2)%price-cash(1)%price)/2
    mid = cash(1)%price+half
    mid_ref = fd_implied_vol(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,mid,160,240,dividends=schedule,quote_tol=half)
    ref_bid = fd_implied_vol(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(1)%price,160,240,dividends=schedule)
    ref_ask = fd_implied_vol(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(2)%price,160,240,dividends=schedule)
    call fd_quote_iv_triplet(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(1)%price,cash(2)%price,160,240, &
        midpoint,band,dividends=schedule)
    call same_fit(midpoint,mid_ref)
    call same_fit(band%bid,ref_bid)
    call same_fit(band%ask,ref_ask)
    if (midpoint%evaluations /= mid_ref%evaluations) error stop 'midpoint count changed'
    triplet_count = midpoint%evaluations+band%evaluations
    if (ref_bid%evaluations+ref_ask%evaluations-band%evaluations < 20) error stop 'common probes not reused'

    call fd_quote_iv_triplet(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(1)%price,cash(1)%price,160,240, &
        midpoint,band,dividends=schedule)
    call same_fit(band%bid,ref_bid)
    call same_fit(band%ask,ref_bid)
    if (band%evaluations /= 0 .or. band%width /= 0) error stop 'locked reuse'

    call fd_implied_vol_batch(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp, &
        [cash(1)%price,0._dp,cash(1)%price],160,240,cached,dividends=schedule,quote_tols=[0._dp,0._dp,1._dp])
    separate = fd_implied_vol(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp, &
        [cash(1)%price,0._dp,cash(1)%price],160,240,dividends=schedule,quote_tol=[0._dp,0._dp,1._dp])
    do status = 1,3
        call same_fit(cached(status),separate(status))
    end do
    if (cached(2)%status /= qf_outside_bounds .or. cached(3)%status /= qf_ill_conditioned) &
        error stop 'memoized prices must not memoize status'
    if (any(cached(2:3)%evaluations /= 0)) error stop 'zero price and repeated quote should be cached'
    call fd_implied_vol_batch(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,[real(dp)::],160,240,empty)
    print '(a,i0,a,i0)', 'FD quote triplet PDE solves with and without reuse: ', &
        triplet_count, ' vs ', &
        mid_ref%evaluations+ref_bid%evaluations+ref_ask%evaluations
    print '(a)', 'FD bid/ask: analytic asymmetry, American cash, locked, and one-sided quotes passed.'
contains
    pure subroutine same_fit(a,b)
        type(fd_iv_result), intent(in) :: a,b
        if (a%status /= b%status) error stop 'cached quote status differs'
        call same_real(a%vol,b%vol)
        call same_real(a%price_error,b%price_error)
        call same_real(a%vega,b%vega)
        call same_real(a%vol_uncertainty,b%vol_uncertainty)
        call same_real(a%zero_vol_price,b%zero_vol_price)
        call same_real(a%cap_price,b%cap_price)
    end subroutine same_fit

    pure subroutine same_real(a,b)
        real(dp), intent(in) :: a,b
        if (ieee_is_nan(a) .or. ieee_is_nan(b)) then
            if (.not. (ieee_is_nan(a) .and. ieee_is_nan(b))) error stop 'cached quote missing field differs'
        else
            if (a /= b) error stop 'cached quote numerical field differs'
        end if
    end subroutine same_real
end program test_fd_quotes

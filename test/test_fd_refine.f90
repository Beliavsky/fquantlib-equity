program test_fd_refine
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,bsm_price_greeks,bsm_result
    use qf_fd, only: fd_result,finite_difference_price,cash_dividends,make_cash_dividends
    use qf_fd_iv, only: fd_iv_result,fd_implied_vol,fd_iv_flat,fd_iv_unbracketed
    use qf_fd_refine, only: fd_iv_grid_result,fd_iv_grid_check,grid_compared,grid_both_unavailable, &
        grid_invalid_pair,grid_coarse_unavailable
    implicit none
    type(fd_iv_grid_result) :: report(2), wide_spread, missing, bad
    type(fd_iv_result) :: direct
    type(fd_result) :: mark, fixed_fine, fixed_coarse
    type(cash_dividends) :: schedule
    type(bsm_result) :: analytic
    integer :: status

    ! Analytic no-dividend European mark, plus a second strike to exercise
    ! the elemental array interface with one common spot and maturity.
    analytic = bsm_price_greeks(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,.2_dp)
    report = fd_iv_grid_check(qf_call,100._dp,[100._dp,101._dp],1._dp,0._dp,0._dp, &
        analytic%price,48,64,american=.false.,quote_tol=.01_dp)
    if (any(report%status /= grid_compared)) error stop 'European comparison failed'
    if (abs(report(1)%fine%vol-.2_dp) >= abs(report(1)%coarse%vol-.2_dp)) error stop 'fine IV not closer'
    if (abs(report(1)%fine%vol-.2_dp) > .002_dp) error stop 'fine IV not near analytic'
    if (abs(report(1)%iv_shift) < 1.e-7_dp) error stop 'did not report an observable shift'
    wide_spread = fd_iv_grid_check(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp, &
        analytic%price,48,64,american=.false.,quote_tol=1._dp)
    if (wide_spread%status /= grid_compared) error stop 'trial IV should still be comparable'
    if (wide_spread%iv_shift /= report(1)%iv_shift) error stop 'bid/ask changed grid shift'
    if (abs(wide_spread%coarse%vol_uncertainty/report(1)%coarse%vol_uncertainty-100._dp) > 1.e-10_dp) &
        error stop 'grid shift and spread uncertainty are distinct'

    call make_cash_dividends([.2_dp,.7_dp],[1.25_dp,1.5_dp],schedule,status)
    if (status /= qf_ok) error stop 'cash schedule'
    mark = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,.28_dp,160,200,dividends=schedule)
    report(1) = fd_iv_grid_check(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,mark%price,80,100,dividends=schedule)
    if (report(1)%status /= grid_compared) error stop 'cash comparison failed'
    if (abs(report(1)%fine%vol-.28_dp) > 1.e-8_dp) error stop 'fine grid round trip'
    direct = fd_implied_vol(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,mark%price,80,100,dividends=schedule)
    if (direct%vol /= report(1)%coarse%vol) error stop 'base IV changed'
    fixed_coarse = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp, &
        direct%vol,80,100,dividends=schedule)
    fixed_fine = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp, &
        direct%vol,160,200,dividends=schedule)
    if (abs(report(1)%price_shift-(fixed_fine%price-fixed_coarse%price)) > 1.e-12_dp) error stop 'fixed-vol shift'
    if (report(1)%price_shift_evaluations /= 1) error stop 'fixed-vol evaluation count'
    if (abs(report(1)%iv_shift-(report(1)%fine%vol-report(1)%coarse%vol)) > 1.e-15_dp) error stop 'IV shift'

    missing = fd_iv_grid_check(qf_put,50._dp,100._dp,1._dp,.04_dp,0._dp,50._dp,48,64)
    if (missing%status /= grid_both_unavailable .or. missing%fine%status /= fd_iv_flat) error stop 'plateau'
    if (.not. ieee_is_nan(missing%iv_shift) .or. .not. ieee_is_nan(missing%price_shift)) error stop 'plateau shifts'
    missing = fd_iv_grid_check(qf_put,50._dp,100._dp,0._dp,.04_dp,0._dp,50._dp,48,64)
    if (missing%status /= grid_both_unavailable .or. missing%coarse%status /= qf_expired) error stop 'expiry'

    ! The same volatility cap can bracket the quote on the fine grid
    ! but not on a coarse grid with a lower price at that cap.
    fixed_coarse = finite_difference_price(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,.25_dp,48,64,american=.false.)
    fixed_fine = finite_difference_price(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,.25_dp,96,128,american=.false.)
    if (fixed_coarse%status /= qf_ok .or. fixed_fine%status /= qf_ok) error stop 'cap prices'
    missing = fd_iv_grid_check(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp, &
        (fixed_coarse%price+fixed_fine%price)/2,48,64,american=.false.,max_vol=.25_dp)
    if (missing%status /= grid_coarse_unavailable .or. missing%coarse%status /= fd_iv_unbracketed) &
        error stop 'only fine IV'
    if (missing%fine%status /= qf_ok .or. .not. ieee_is_nan(missing%iv_shift)) error stop 'only fine diagnostics'

    bad = fd_iv_grid_check(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,analytic%price,48,huge(1))
    if (bad%status /= grid_invalid_pair .or. bad%coarse%evaluations /= 0) error stop 'huge step count'
    bad = fd_iv_grid_check(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,analytic%price,49,64)
    if (bad%status /= grid_invalid_pair .or. bad%fine%evaluations /= 0) error stop 'odd base grid'
    print '(a)', 'FD refinement: analytic, cash, spread separation, and unavailable-fit checks passed.'
end program test_fd_refine

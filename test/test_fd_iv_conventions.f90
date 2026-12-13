program test_fd_iv_conventions
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_put,qf_call,qf_ok,qf_ill_conditioned,qf_outside_bounds,black_price
    use qf_fd, only: fd_result,finite_difference_price,cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_variance_clock, only: variance_path
    use qf_fd_iv, only: fd_iv_result,fd_implied_vol,fd_iv_flat,fd_iv_below_zero,fd_iv_unbracketed
    use qf_fd_quotes, only: fd_bid_ask_result,fd_bid_ask_iv,fd_quote_iv_triplet,bid_ask_ok,bid_ask_partial,bid_ask_trial
    use qf_fd_refine, only: fd_iv_grid_result,fd_iv_grid_check,grid_compared
    use qf_discount, only: forward_path
    implicit none
    ! Independent Euro model, with one low-diffusion interval and one
    ! high-carry interval. Discount and forward use the calendar clock.
    real(dp), parameter :: t=.10_dp,r=.05_dp,q=.02_dp,s=99._dp,k=100._dp
    real(dp), parameter :: t_short=5/365._dp
    type(variance_path) :: clock
    type(forward_path) :: rpath
    type(exercise_schedule) :: dates
    type(cash_dividends) :: cash
    type(fd_bid_ask_result) :: band,legacy,other
    type(fd_iv_result) :: fit,check,mid
    type(fd_iv_grid_result) :: finer
    real(dp) :: bid,ask,root_time,df,fwd,z,err
    integer :: rc

    clock%ends=[.04_dp,t]; clock%weights=[.25_dp,1._dp]
    root_time=sqrt(.04_dp*.25_dp+.06_dp)
    rpath%ends=[.03_dp,t]; rpath%rates=[.03_dp,.06_dp]
    z=.03_dp*.03_dp+.07_dp*.06_dp
    df=exp(-z); fwd=s*exp(z-q*t)
    bid=black_price(qf_put,fwd,k,df,.24_dp*root_time)
    ask=black_price(qf_put,fwd,k,df,.28_dp*root_time)
    band=fd_bid_ask_iv(qf_put,s,k,t,r,q,bid,ask,640,960,american=.false.,concentrated=.true., &
        rate_path=rpath,variance_clock=clock)
    if (band%status/=bid_ask_ok) error stop 'weighted-clock independent IV band unavailable'
    err=max(abs(band%bid%vol-.24_dp),abs(band%ask%vol-.28_dp))
    print '(a,es13.5)', 'Variance-clock IV against analytical endpoints: ',err
    if (err>2.e-4_dp) error stop 'weighted-clock implied volatility disagrees with analytical price'
    check=fd_implied_vol(qf_put,s,k,t,r,q,bid,640,960,american=.false.,concentrated=.true., &
        rate_path=rpath,variance_clock=clock)
    if (band%bid%vol/=check%vol) error stop 'batch changed weighted-clock bid'
    legacy=fd_bid_ask_iv(qf_put,s,k,t,r,q,bid,ask,640,960,american=.false.,concentrated=.true.,rate_path=rpath)
    if (legacy%status/=bid_ask_ok .or. legacy%bid%vol>=band%bid%vol .or. legacy%ask%vol>=band%ask%vol) &
        error stop 'same terminal variance should need higher vol on slower clock'
    band=fd_bid_ask_iv(qf_put,s,k,t,r,q,bid,ask,640,960,american=.false.,concentrated=.true., &
        rate_path=rpath,variance_clock=clock,quote_tol=.2_dp)
    if (band%status/=bid_ask_trial .or. band%bid%status/=qf_ill_conditioned .or. &
        .not. ieee_is_nan(band%width)) error stop 'ill-conditioned band should not publish a width'

    ! The numerical quote is from independent conditional Gaussian
    ! integration (one-date cash fixture: exercise is post-jump).
    call make_exercise_schedule([.1_dp],dates,rc)
    call make_cash_dividends([.1_dp],[3.5_dp],cash,rc)
    fit=fd_implied_vol(qf_call,95._dp,100._dp,.25_dp,.06_dp,.01_dp,2.0274803710554528_dp,1024,2048, &
        dividends=cash,concentrated=.true.,exercise=dates)
    print '(a,es13.5)', 'Bermudan cash IV error vs quadrature quote: ',abs(fit%vol-.25_dp)
    if (fit%status/=qf_ok .or. abs(fit%vol-.25_dp)>3.e-4_dp) error stop 'cash Bermudan inversion mismatch'
    finer=fd_iv_grid_check(qf_call,95._dp,100._dp,.25_dp,.06_dp,.01_dp,2.0274803710554528_dp,512,1024, &
        dividends=cash,concentrated=.true.,exercise=dates)
    if (finer%status/=grid_compared .or. finer%fine%vol/=fit%vol) error stop 'refinement lost exercise schedule'

    ! No exercise at valuation, so today's intrinsic is not the floor.
    call make_exercise_schedule([4/365._dp],dates,rc)
    call fd_quote_iv_triplet(qf_put,90._dp,100._dp,t_short,.05_dp,0._dp,9.93_dp,9.98_dp,384,768, &
        mid,other,exercise=dates,concentrated=.true.)
    if (other%bid%status/=fd_iv_below_zero .or. other%ask%status/=qf_ok .or. &
        other%status/=bid_ask_partial .or. .not. ieee_is_nan(other%width)) error stop 'Bermudan domain handling'
    fit=fd_implied_vol(qf_put,90._dp,100._dp,t_short,.05_dp,0._dp,9.98_dp,384,768, &
        american=.true.,exercise=dates,concentrated=.true.)
    if (fit%status/=qf_outside_bounds) error stop 'explicit continuous exercise changed'
    call make_exercise_schedule([0._dp,4/365._dp],dates,rc)
    fit=fd_implied_vol(qf_put,90._dp,100._dp,t_short,.05_dp,0._dp,10._dp,384,768,exercise=dates,concentrated=.true.)
    if (fit%status/=fd_iv_flat .or. .not. ieee_is_nan(fit%vol)) error stop 'deterministic plateau not identified'
    fit=fd_implied_vol(qf_put,99._dp,100._dp,t_short,.05_dp,0._dp,30._dp,384,768,exercise=dates,concentrated=.true.)
    if (fit%status/=fd_iv_unbracketed) error stop 'unavailable IV above requested cap'

    print '(a)', 'IV conventions: identical quote book, price floor, cap, flat value and trial status checks passed.'
end program test_fd_iv_conventions

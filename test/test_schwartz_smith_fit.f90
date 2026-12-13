program test_schwartz_smith_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, black_price
    use qf_futures_spread, only: futures_spread_market, futures_premium_style
    use qf_schwartz_smith, only: schwartz_smith_model
    use qf_schwartz_smith_fit
    implicit none
    integer, parameter :: today = 739500, expiry = today+91
    integer, parameter :: d(4) = today+[122,243,365,486]
    real(dp), parameter :: f(4) = [78.0_dp,76.0_dp,75.0_dp,73.0_dp], df=0.99_dp
    type(schwartz_smith_model), parameter :: truth = schwartz_smith_model(1.2_dp,0.38_dp,0.21_dp,-0.33_dp)
    type(ss_outright_quote) :: vols(4)
    type(ss_spread_quote) :: quotes(3), holdout
    type(ss_fit_result) :: fit
    integer :: i
    real(dp) :: v, p

    do i=1,size(vols)
        vols(i) = ss_outright_quote(today,expiry,d(i),0.0_dp,0.005_dp)
        vols(i)%volatility = ss_outright_vol(truth,vols(i))
    end do
    do i=1,size(quotes)
        quotes(i) = ss_spread_quote(futures_spread_market(today,expiry,d(i),d(i+1),futures_premium_style, &
            f(i),f(i+1),df),qf_call,0.0_dp,0.0_dp,0.03_dp)
        quotes(i)%price = ss_spread_price(truth,quotes(i))
    end do
    fit = fit_schwartz_smith(vols,quotes)
    if (fit%status /= qf_ok .or. fit%local_rank /= 4 .or. fit%at_bound) error stop 'full-rank fit'
    if (fit%rms > 1.0e-8_dp) error stop 'exact residual'
    if (abs(fit%model%mean_reversion-truth%mean_reversion) > 1.0e-7_dp) error stop 'recover mean reversion'
    holdout = ss_spread_quote(futures_spread_market(today,expiry,d(1),d(4),futures_premium_style,f(1),f(4),df), &
        qf_put,-5.0_dp,0.0_dp,0.03_dp)
    v = ss_spread_price(truth,holdout)
    p = ss_spread_price(fit%model,holdout)
    if (abs(p-v) > 1.0e-8_dp) error stop 'out-of-sample delivery pair'
    fit = fit_schwartz_smith(vols(:1),quotes(:1))
    if (fit%local_rank >= 4) error stop 'lack of information not detected'
    quotes(1)%market%first_price = ieee_value(0.0_dp,ieee_quiet_nan)
    fit = fit_schwartz_smith(vols,quotes)
    if (fit%status /= qf_invalid) error stop 'nonfinite input'
    if (.not. ieee_is_nan(ss_spread_price(truth,quotes(1)))) error stop 'bad spread prediction'
    ! A positive-definite equicorrelated covariance is not necessarily Schwartz--Smith:
    ! its three pairwise exchange widths are all identical, violating additivity.
    p = black_price(qf_call,75.0_dp,75.0_dp,df,0.20_dp*sqrt(0.50_dp*(expiry-today)/365))
    vols%volatility = 0.20_dp
    quotes(1) = equal_pair(d(1),d(2),p)
    quotes(2) = equal_pair(d(2),d(3),p)
    quotes(3) = equal_pair(d(1),d(3),p)
    fit = fit_schwartz_smith(vols(:3),quotes)
    if (.not. (fit%rms > 1.0_dp .and. fit%rms < 100.0_dp)) error stop 'structural model miss'
contains
    pure function equal_pair(d1,d2,p) result(q)
        integer, intent(in) :: d1,d2
        real(dp), intent(in) :: p
        type(ss_spread_quote) :: q
        q = ss_spread_quote(futures_spread_market(today,expiry,d1,d2,futures_premium_style, &
            75.0_dp,75.0_dp,df),qf_call,0.0_dp,p,0.03_dp)
    end function equal_pair
end program test_schwartz_smith_fit

program test_brent_spread
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,qf_at_lower,qf_outside_bounds,qf_expired
    use qf_dates, only: iso_day
    use qf_bachelier
    use qf_brent_spread
    implicit none
    real(dp), parameter :: f=-.35_dp,t=.25_dp,df=.989_dp,vol=1.8_dp
    integer, parameter :: side(6)=[qf_call,qf_put,qf_call,qf_put,qf_call,qf_put]
    real(dp) :: k(6),bid(6),ask(6),a(6),b(6),nan
    type(normal_result) :: c(6),g,h
    type(normal_iv_result) :: iv
    type(normal_iv_band) :: bands(6),band
    type(normal_band_fit) :: fit
    type(brm_market) :: market
    integer :: i
    k=[-.35_dp,-.35_dp,-1._dp,-1._dp,.1_dp,.1_dp]
    c=normal_price(side,f,k,t,df,vol)
    if (any(c%status/=qf_ok)) error stop 'signed market'
    if (abs(c(1)%price-df*.9_dp/sqrt(2*acos(-1._dp)))>1.e-15_dp) error stop 'ATM price'
    if (maxval(abs(c(1:6:2)%price-c(2:6:2)%price-df*(f-k(1:6:2))))>2.e-15_dp) error stop 'parity'
    if (maxval(abs(c(1:6:2)%delta-c(2:6:2)%delta-df))>2.e-15_dp) error stop 'delta parity'
    do i=1,6
        iv=normal_iv(side(i),f,k(i),t,df,c(i)%price)
        if (iv%status/=qf_ok .or. abs(iv%vol-vol)>1.e-13_dp) error stop 'IV round trip'
    end do
    iv=normal_iv(qf_call,f,f,t,df,0._dp)
    if (iv%status/=qf_at_lower .or. iv%vol/=0) error stop 'zero premium'
    g=normal_price(qf_call,f,12.5_dp,1._dp,.99_dp,1._dp)
    if (g%price<=0 .or. g%price>=1.e-30_dp) error stop 'OTM tail'
    iv=normal_iv(qf_call,f,12.5_dp,1._dp,.99_dp,g%price)
    if (iv%status/=qf_ok .or. abs(iv%vol-1)>2.e-13_dp) error stop 'tail round trip'
    h=normal_price(qf_call,f,f,0._dp,df,vol)
    if (h%status/=qf_expired .or. h%price/=0) error stop 'expired at the money'
    band=normal_quote_band(qf_call,-.35_dp,-1._dp,t,df,0._dp,1._dp)
    if (band%status/=qf_ok .or. band%lo/=0) error stop 'bid below intrinsic'
    a=c%price
    bid=max(0._dp,a-.005_dp)
    ask=a+.005_dp
    call fit_normal_quote_strip(side,f,k,t,df,bid,ask,fit,bands)
    if (fit%status/=qf_ok .or. fit%lo>vol .or. fit%hi<vol .or. fit%widening/=0) error stop 'common vol band'
    c=normal_price(side,f,k,t,df,fit%vol)
    if (maxval(max(c%price-ask,bid-c%price))>1.e-14_dp) error stop 'reprice inside quotes'
    bid(1)=.51_dp
    ask(1)=.52_dp
    bid(2)=.35_dp
    ask(2)=.37_dp
    call fit_normal_quote_strip(side(:2),f,k(:2),t,df,bid(:2),ask(:2),fit,bands(:2))
    if (fit%status/=qf_outside_bounds .or. abs(fit%widening-.07_dp)>2.e-15_dp) error stop 'minimax widening'
    if (.not. ieee_is_nan(fit%lo) .or. .not. ieee_is_nan(fit%hi)) error stop 'conflict has no original band'
    g=normal_price(qf_call,f,f,t,df,fit%vol)
    if (abs(g%price-.44_dp)>2.e-15_dp) error stop 'minimax price'
    b=ask
    b(3)=.05_dp ! This ask and bid are deliberately below intrinsic.
    bid(3)=.01_dp
    call fit_normal_quote_strip(side(3:3),f,k(3:3),t,df,bid(3:3),b(3:3),fit,bands(3:3))
    if (fit%status/=qf_outside_bounds .or. fit%vol/=0 .or. fit%valid_rows/=1) error stop 'bad ask retained'
    if (abs(fit%widening-(df*.65_dp-.05_dp))>2.e-15_dp) error stop 'intrinsic widening'
    nan=ieee_value(0._dp,ieee_quiet_nan)
    b(1)=nan
    call fit_normal_quote_strip(side,f,k,t,df,bid,b,fit,bands)
    if (bands(1)%status/=qf_invalid .or. fit%valid_rows/=5) error stop 'invalid row isolated'

    market=brm_market_from_dates(iso_day('2026-12-09'),iso_day('2026-12-29'),iso_day('2026-12-10'), &
        iso_day('2026-12-31'),'2027-02','2027-03',72.30_dp,72.65_dp,.04_dp)
    if (market%status/=qf_ok .or. abs(market%spread-f)>2.e-14_dp) error stop 'BRM market'
    if (abs(market%t-20._dp/365)>1.e-15_dp .or. abs(market%quote_df-exp(-.04_dp*21/365))>3.e-15_dp) &
        error stop 'separate option/payment clocks'
    market=brm_market_from_dates(iso_day('2026-12-09'),iso_day('2026-12-29'),iso_day('2026-12-10'), &
        iso_day('2026-12-31'),'2027-02','2027-04',72.30_dp,72.65_dp,.04_dp)
    if (market%status/=qf_invalid) error stop 'non-adjacent contracts rejected'
    market=brm_market_from_dates(iso_day('2026-09-24'),iso_day('2026-10-29'),iso_day('2026-09-25'), &
        iso_day('2026-11-02'),'2026-12','2027-01',72.30_dp,72.65_dp,.04_dp)
    if (market%status/=qf_ok) error stop 'cross-year months'
    print *, 'Bachelier: signed strikes, parity, tail IV, quote conflicts, contract dates and cash clocks passed.'
end program

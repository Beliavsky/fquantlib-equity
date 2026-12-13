program schwartz_smith
    use iso_fortran_env, only: input_unit, output_unit
    use qf_dates, only: iso_day, actual_365_fixed, valid_day
    use qf_equity, only: dp
    use qf_futures_black76, only: futures_option_market, black76_result
    use qf_futures_spread, only: futures_spread_market, kirk_spread_result
    use qf_schwartz_smith, only: schwartz_smith_model, schwartz_smith_pair_result, schwartz_smith_pair, &
        schwartz_smith_futures_option, schwartz_smith_spread_strip
    implicit none
    type(schwartz_smith_model) :: model
    type(schwartz_smith_pair_result) :: pair
    type(futures_spread_market) :: market
    type(futures_option_market) :: leg1, leg2
    type(black76_result), allocatable :: outright1(:), outright2(:)
    type(kirk_spread_result), allocatable :: spread(:)
    integer, allocatable :: side(:)
    real(dp), allocatable :: k1(:), k2(:), ks(:)
    real(dp) :: t, d1, d2
    character(40) :: today, expiry, first_date, second_date
    integer :: count, n, i, j, ios

    read(input_unit, *, iostat=ios) count
    if (ios /= 0) error stop 'expected case count'
    if (count < 1 .or. count > 100000) error stop 'invalid case count'
    write(output_unit, '(a)') 'case,leg,side,k1,k2,ks,cov_status,first_stddev,second_stddev,covariance,correlation,' // &
        'status1,outright1,status2,outright2,spread_status,kirk'
    do i = 1, count
        read(input_unit, *, iostat=ios) today, expiry, first_date, second_date, market%first_price, market%second_price, &
            market%expiry_discount, market%margining, model%mean_reversion, model%short_volatility, model%long_volatility, &
            model%factor_correlation, n
        if (ios /= 0) error stop 'expected dates, quotes, discount, margining, model, leg count'
        if (n < 1 .or. n > 100000) error stop 'invalid leg count'
        market%valuation_day = iso_day(today)
        market%option_expiry_day = iso_day(expiry)
        market%first_maturity_day = iso_day(first_date)
        market%second_maturity_day = iso_day(second_date)
        if (.not. all(valid_day([market%valuation_day, market%option_expiry_day, market%first_maturity_day, &
            market%second_maturity_day]))) error stop 'invalid calendar date'
        t = actual_365_fixed(market%valuation_day, market%option_expiry_day)
        d1 = actual_365_fixed(market%valuation_day, market%first_maturity_day)
        d2 = actual_365_fixed(market%valuation_day, market%second_maturity_day)
        pair = schwartz_smith_pair(model, t, d1, d2)
        leg1 = futures_option_market(market%valuation_day, market%option_expiry_day, market%first_maturity_day, &
            market%margining, market%first_price, market%expiry_discount)
        leg2 = futures_option_market(market%valuation_day, market%option_expiry_day, market%second_maturity_day, &
            market%margining, market%second_price, market%expiry_discount)
        allocate(side(n), k1(n), k2(n), ks(n), outright1(n), outright2(n), spread(n))
        do j = 1, n
            read(input_unit, *, iostat=ios) side(j), k1(j), k2(j), ks(j)
            if (ios /= 0) error stop 'expected side, first strike, second strike, spread strike'
        end do
        outright1 = schwartz_smith_futures_option(model, leg1, side, k1)
        outright2 = schwartz_smith_futures_option(model, leg2, side, k2)
        call schwartz_smith_spread_strip(model, market, side, ks, spread)
        do j = 1, n
            write(output_unit, '(i0,2(",",i0),3(",",es24.16e3),",",i0,4(",",es24.16e3),3(",",i0,",",es24.16e3))') &
                i, j, side(j), k1(j), k2(j), ks(j), pair%status, pair%first_stddev, pair%second_stddev, &
                pair%log_covariance, pair%log_correlation, outright1(j)%status, outright1(j)%price, &
                outright2(j)%status, outright2(j)%price, spread(j)%status, spread(j)%price
        end do
        deallocate(side, k1, k2, ks, outright1, outright2, spread)
    end do
end program schwartz_smith

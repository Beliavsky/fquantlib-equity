program futures_spread_compare
    use iso_fortran_env, only: input_unit, output_unit
    use qf_dates, only: iso_day
    use qf_equity, only: dp
    use qf_futures_spread, only: futures_spread_market, kirk_spread_result, kirk_futures_spread_strip, &
        bjerksund_spread_result, bjerksund_stensland_futures_spread_strip
    implicit none
    type(futures_spread_market) :: market
    type(kirk_spread_result), allocatable :: row(:)
    type(bjerksund_spread_result), allocatable :: second(:)
    character(40) :: valuation, expiry, first_delivery, second_delivery
    integer, allocatable :: side(:)
    real(dp), allocatable :: strike(:)
    real(dp) :: vol1, vol2, correlation
    integer :: cases, n, i, j, ios

    read(input_unit, *, iostat=ios) cases
    if (ios /= 0) error stop 'expected case count'
    if (cases < 1 .or. cases > 100000) error stop 'invalid case count'
    write(output_unit, '(a)') &
        'case,leg,side,strike,kirk_status,kirk,bs_status,bs_price,bs_raw,bs_stddev,bs_floor'
    do i = 1, cases
        read(input_unit, *, iostat=ios) valuation, expiry, first_delivery, second_delivery, market%first_price, &
            market%second_price, market%expiry_discount, market%margining, vol1, vol2, correlation, n
        if (ios /= 0) error stop 'expected dates, futures, discount, margining, vols, correlation, n'
        if (n < 1 .or. n > 100000) error stop 'invalid strip length'
        market%valuation_day = iso_day(valuation)
        market%option_expiry_day = iso_day(expiry)
        market%first_maturity_day = iso_day(first_delivery)
        market%second_maturity_day = iso_day(second_delivery)
        allocate(side(n), strike(n), row(n), second(n))
        do j = 1, n
            read(input_unit, *, iostat=ios) side(j), strike(j)
            if (ios /= 0) error stop 'expected side and spread strike'
        end do
        call kirk_futures_spread_strip(market, vol1, vol2, correlation, side, strike, row)
        call bjerksund_stensland_futures_spread_strip(market, vol1, vol2, correlation, side, strike, second)
        do j = 1, n
            write(output_unit, '(i0,2(",",i0),",",es24.16e3,2(",",i0,",",es24.16e3),2(",",es24.16e3),",",i0)') &
                i, j, side(j), strike(j), row(j)%status, row(j)%price, second(j)%status, second(j)%price, &
                second(j)%raw_price, second(j)%effective_stddev, merge(1,0,second(j)%used_intrinsic_floor)
        end do
        deallocate(side, strike, row, second)
    end do
end program futures_spread_compare

program futures_bachelier
    use iso_fortran_env, only: input_unit, output_unit
    use qf_dates, only: iso_day
    use qf_equity, only: dp
    use qf_futures_bachelier, only: futures_option_market, normal_result, bachelier_futures_strip
    implicit none
    type(futures_option_market) :: market
    type(normal_result), allocatable :: row(:)
    character(40) :: valuation, expiry, maturity
    integer, allocatable :: side(:)
    real(dp), allocatable :: strike(:), vol(:)
    integer :: cases, n, i, j, ios

    read(input_unit, *, iostat=ios) cases
    if (ios /= 0) error stop 'expected case count'
    if (cases < 1 .or. cases > 100000) error stop 'invalid case count'
    write(output_unit,'(a)') 'case,leg,side,strike,vol,status,price,delta,gamma,vega'
    do i = 1, cases
        read(input_unit, *, iostat=ios) valuation, expiry, maturity, market%futures_price, &
            market%expiry_discount, market%margining, n
        if (ios /= 0) error stop 'expected date, expiry, futures maturity, futures price, discount, margining, n'
        if (n < 1 .or. n > 100000) error stop 'invalid strip length'
        market%valuation_day = iso_day(valuation)
        market%option_expiry_day = iso_day(expiry)
        market%futures_maturity_day = iso_day(maturity)
        allocate(side(n), strike(n), vol(n), row(n))
        do j = 1, n
            read(input_unit, *, iostat=ios) side(j), strike(j), vol(j)
            if (ios /= 0) error stop 'expected side, strike, volatility'
        end do
        call bachelier_futures_strip(market, side, strike, vol, row)
        do j = 1, n
            write(output_unit,'(i0,2(",",i0),2(",",es24.16e3),",",i0,4(",",es24.16e3))') &
                i,j,side(j),strike(j),vol(j),row(j)%status,row(j)%price,row(j)%delta,row(j)%gamma,row(j)%vega
        end do
        deallocate(side, strike, vol, row)
    end do
end program futures_bachelier

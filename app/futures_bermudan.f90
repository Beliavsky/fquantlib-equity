program futures_bermudan
    use iso_fortran_env, only: input_unit, output_unit
    use qf_dates, only: iso_day
    use qf_exercise, only: max_exercise_dates
    use qf_equity, only: dp
    use qf_futures_american, only: futures_option_market, american_futures_result, american_futures_strip
    implicit none
    type(futures_option_market) :: market
    type(american_futures_result), allocatable :: row(:)
    character(40) :: valuation, expiry, maturity
    integer, allocatable :: side(:), exercise_days(:)
    real(dp), allocatable :: strike(:), vol(:)
    integer :: cases, n, i, j, ios, nx, nt, nd

    read(input_unit, *, iostat=ios) cases
    if (ios /= 0) error stop 'expected case count'
    if (cases < 1 .or. cases > 100000) error stop 'invalid case count'
    write(output_unit,'(a)') 'case,leg,side,strike,vol,status,price,european_price,early_exercise_premium,delta,gamma'
    do i = 1, cases
        read(input_unit, *, iostat=ios) valuation, expiry, maturity, market%futures_price, &
            market%expiry_discount, market%margining, n, nx, nt, nd
        if (ios /= 0) error stop 'expected date, expiry, futures maturity, futures price, discount, margining, n, nx, nt, nd'
        if (n < 1 .or. n > 100000) error stop 'invalid strip length'
        market%valuation_day = iso_day(valuation)
        market%option_expiry_day = iso_day(expiry)
        market%futures_maturity_day = iso_day(maturity)
        if (nd < 0 .or. nd > max_exercise_dates+1) error stop 'invalid exercise date count'
        allocate(side(n), strike(n), vol(n), row(n), exercise_days(nd))
        do j = 1, nd
            read(input_unit, *, iostat=ios) expiry
            if (ios /= 0) error stop 'expected exercise date'
            exercise_days(j) = iso_day(expiry)
        end do
        do j = 1, n
            read(input_unit, *, iostat=ios) side(j), strike(j), vol(j)
            if (ios /= 0) error stop 'expected side, strike, volatility'
        end do
        call american_futures_strip(market, side, strike, vol, nx, nt, row, exercise_days)
        do j = 1, n
            write(output_unit,'(i0,2(",",i0),2(",",es24.16e3),",",i0,5(",",es24.16e3))') &
                i,j,side(j),strike(j),vol(j),row(j)%status,row(j)%price, &
                row(j)%european_price,row(j)%early_exercise_premium,row(j)%delta,row(j)%gamma
        end do
        deallocate(side, strike, vol, row, exercise_days)
    end do
end program futures_bermudan

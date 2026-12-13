program futures_spread_quadrature
    use iso_fortran_env, only: input_unit, output_unit
    use qf_dates, only: iso_day
    use qf_equity, only: dp
    use qf_futures_spread, only: futures_spread_market, quadrature_spread_result, quadrature_futures_spread_strip
    implicit none
    type(futures_spread_market) :: market
    type(quadrature_spread_result), allocatable :: row(:)
    character(40) :: valuation, expiry, first_delivery, second_delivery
    integer, allocatable :: side(:)
    real(dp), allocatable :: strike(:)
    real(dp) :: vol1, vol2, correlation, tol
    character(64) :: arg
    integer :: cases, n, i, j, ios

    tol = 0.0_dp
    if (command_argument_count() > 1) error stop 'optional argument: absolute price tolerance'
    if (command_argument_count() == 1) then
        call get_command_argument(1,arg)
        read(arg,*,iostat=ios) tol
        if (ios /= 0) error stop 'expected numeric tolerance'
        if (tol <= 0.0_dp) error stop 'tolerance must be positive'
    end if
    read(input_unit, *, iostat=ios) cases
    if (ios /= 0) error stop 'expected case count'
    if (cases < 1 .or. cases > 100000) error stop 'invalid case count'
    write(output_unit, '(a)') 'case,leg,side,strike,status,price,quadrature_error,omitted_tail_bound,evaluations'
    do i = 1, cases
        read(input_unit, *, iostat=ios) valuation, expiry, first_delivery, second_delivery, market%first_price, &
            market%second_price, market%expiry_discount, market%margining, vol1, vol2, correlation, n
        if (ios /= 0) error stop 'expected dates, futures, discount, margining, vols, correlation, n'
        if (n < 1 .or. n > 100000) error stop 'invalid strip length'
        market%valuation_day = iso_day(valuation)
        market%option_expiry_day = iso_day(expiry)
        market%first_maturity_day = iso_day(first_delivery)
        market%second_maturity_day = iso_day(second_delivery)
        allocate(side(n), strike(n), row(n))
        do j = 1, n
            read(input_unit, *, iostat=ios) side(j), strike(j)
            if (ios /= 0) error stop 'expected side and spread strike'
        end do
        if (tol > 0.0_dp) then
            call quadrature_futures_spread_strip(market, vol1, vol2, correlation, side, strike, row, tol)
        else
            call quadrature_futures_spread_strip(market, vol1, vol2, correlation, side, strike, row)
        end if
        do j = 1, n
            write(output_unit, '(i0,2(",",i0),",",es24.16e3,",",i0,3(",",es24.16e3),",",i0)') &
                i, j, side(j), strike(j), row(j)%status, row(j)%price, &
                row(j)%quadrature_error, row(j)%omitted_tail_bound, row(j)%evaluations
        end do
        deallocate(side, strike, row)
    end do
end program futures_spread_quadrature

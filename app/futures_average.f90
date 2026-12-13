program futures_average
    use, intrinsic :: iso_fortran_env, only: int64, input_unit
    use qf_equity, only: dp
    use qf_futures_average
    implicit none
    type(futures_option_market) :: market
    type(futures_average_result), allocatable :: result(:)
    real(dp) :: volatility, running_sum
    real(dp), allocatable :: strike(:)
    integer, allocatable :: dates(:), side(:)
    integer :: fixings, past, pairs, n, i, ios
    integer(int64) :: seed
    logical :: control
    read(input_unit,*,iostat=ios) market%valuation_day,market%option_expiry_day,market%futures_maturity_day, &
        market%margining,market%futures_price,market%expiry_discount,volatility
    if (ios /= 0) error stop 'invalid market row'
    read(input_unit,*,iostat=ios) past,running_sum,fixings,pairs,seed,control,n
    if (ios /= 0) error stop 'invalid request row'
    if (fixings < 0 .or. fixings > 1024 .or. n < 1 .or. n > 4096) error stop 'invalid row counts'
    allocate(dates(fixings),side(n),strike(n),result(n))
    if (fixings > 0) then
        read(input_unit,*,iostat=ios) dates
        if (ios /= 0) error stop 'invalid fixing days'
    end if
    do i = 1, n
        read(input_unit,*,iostat=ios) side(i),strike(i)
        if (ios /= 0) error stop 'invalid strike row'
    end do
    call futures_average_strip(market,volatility,dates,running_sum,past,side,strike,pairs,seed,control,result)
    print '(a)', 'side,strike,price,standard_error,status,analytic'
    do i=1,n
        print '(i0,3(a,es24.16),a,i0,a,l1)', side(i),',',strike(i),',',result(i)%price,',',result(i)%standard_error, &
            ',',result(i)%status,',',result(i)%analytic
    end do
end program futures_average

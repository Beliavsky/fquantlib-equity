program heston_european
    use, intrinsic :: iso_fortran_env, only: input_unit, iostat_end
    use qf_equity, only: dp
    use qf_heston, only: heston_parameters, heston_result, heston_price
    implicit none
    type(heston_parameters) :: model
    type(heston_result) :: answer
    real(dp) :: spot, strike, maturity, rate, dividend_yield
    integer :: side, ios
    character(1024) :: line

    print '(a)', 'price,estimated_error,status,evaluations'
    do
        read(input_unit,'(a)',iostat=ios) line
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'Could not read Heston inputs.'
        if (len_trim(line) == 0) cycle
        if (line(1:1) == '#') cycle
        ! Parse one complete row, not across physical input records.
        spot = -1
        strike = -1
        maturity = -1
        rate = 101
        dividend_yield = 101
        model = heston_parameters(-1.0_dp,-1.0_dp,-1.0_dp,-1.0_dp,2.0_dp)
        side = 0
        read(line,*,iostat=ios) side,spot,strike,maturity,rate,dividend_yield, &
            model%v0,model%kappa,model%theta,model%sigma,model%rho
        if (ios /= 0) error stop 'Expected side spot strike maturity r q v0 kappa theta sigma rho.'
        answer = heston_price(side,spot,strike,maturity,rate,dividend_yield,model)
        print '(es25.16e3,a,es25.16e3,a,i0,a,i0)', answer%price,',',answer%estimated_error,',', &
            answer%status,',',answer%evaluations
    end do
end program heston_european

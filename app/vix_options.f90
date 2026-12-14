program vix_options
    use iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp, iv_result
    use qf_heston, only: heston_parameters, heston_result
    use qf_heston_calibration, only: heston_fit_result
    use qf_sabr_smile, only: sabr_fit_result
    use qf_vix_options, only: vix_option_implied_vol, vix_option_heston, fit_vix_option_heston, &
        vix_option_sabr_vol, fit_vix_option_sabr
    implicit none
    real(dp) :: futures, maturity, rate
    real(dp), allocatable :: k(:), price(:), market_vol(:), heston_vol(:), sabr_vol(:)
    integer, allocatable :: side(:)
    type(iv_result), allocatable :: iv(:)
    type(heston_result), allocatable :: hp(:)
    type(heston_fit_result) :: hfit
    type(sabr_fit_result) :: sfit
    integer :: n, i, io

    read(input_unit, *, iostat=io) futures, maturity, rate, n
    if (io /= 0) error stop 'expected futures maturity rate nquotes'
    if (n < 3 .or. n > 256) error stop 'invalid quote count'
    allocate(k(n), price(n), side(n), heston_vol(n), sabr_vol(n))
    do i = 1, n
        read(input_unit, *, iostat=io) side(i), k(i), price(i)
        if (io /= 0) error stop 'expected side (1 call, -1 put) strike premium'
    end do

    iv = vix_option_implied_vol(side, futures, k, maturity, rate, price)
    market_vol = iv%vol
    if (any(iv%status /= 0)) error stop 'a premium has no Black-76 implied volatility'

    ! Heston on the future: wide bounds suit VIX vol-of-vol; rho may be positive.
    hfit = fit_vix_option_heston(futures, maturity, rate, side, k, price, &
        start=heston_parameters(0.6_dp, 5.0_dp, 0.6_dp, 3.0_dp, 0.3_dp), &
        lower=heston_parameters(0.01_dp, 0.01_dp, 0.01_dp, 0.05_dp, -0.95_dp), &
        upper=heston_parameters(20.0_dp, 50.0_dp, 20.0_dp, 30.0_dp, 0.95_dp), max_iterations=200)
    hp = vix_option_heston(side, futures, k, maturity, rate, hfit%model)
    iv = vix_option_implied_vol(side, futures, k, maturity, rate, hp%price)
    heston_vol = iv%vol
    sfit = fit_vix_option_sabr(futures, maturity, k, market_vol)
    sabr_vol = vix_option_sabr_vol(futures, k, maturity, sfit%model)

    write(output_unit, '(a,i0,a,l1,a,es12.4,5(a,f0.6))') 'heston status=', hfit%status, &
        ' at_bound=', hfit%at_bound, ' rmse=', hfit%rmse, &
        ' v0=', hfit%model%v0, ' kappa=', hfit%model%kappa, ' theta=', hfit%model%theta, &
        ' sigma=', hfit%model%sigma, ' rho=', hfit%model%rho
    write(output_unit, '(a,i0,a,l1,a,es12.4,4(a,f0.6))') 'sabr status=', sfit%status, &
        ' at_bound=', sfit%at_bound, ' rms_vol=', sfit%rms, &
        ' alpha=', sfit%model%alpha, ' beta=', sfit%model%beta, ' nu=', sfit%model%nu, ' rho=', sfit%model%rho
    write(output_unit, '(a)') 'side,strike,premium,market_vol,heston_vol,sabr_vol'
    do i = 1, n
        write(output_unit, '(i0,",",f0.4,4(",",es24.16e3))') side(i), k(i), price(i), market_vol(i), &
            heston_vol(i), sabr_vol(i)
    end do
end program vix_options

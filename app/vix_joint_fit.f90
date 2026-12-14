! Joint SPX + VIX Heston calibration diagnostic. Input:
!   spx n           then per slice: spot maturity rate dividend_yield nstrikes,
!                   rows: side(1 call, -1 put) strike premium
!   vix_futures n   then n rows: maturity price
!   vix_options n   then per slice: maturity rate futures nstrikes,
!                   rows: side strike premium
!   start v0 kappa theta sigma rho
!   lower v0 kappa theta sigma rho
!   upper v0 kappa theta sigma rho
!   weights spx futures options
! Fits SPX alone (weights 1 0 0) and with the given weights, then prints both
! fits and every instrument's market and model values.
program vix_joint_fit
    use iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp, iv_result
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_vix_options, only: vix_option_implied_vol
    use qf_vix_joint, only: vix_option_slice, vix_joint_fit_result, fit_heston_spx_vix
    implicit none
    type(heston_price_slice), allocatable :: spx(:)
    type(vix_option_slice), allocatable :: vix(:)
    real(dp), allocatable :: fut_t(:), fut_p(:)
    type(heston_parameters) :: start, lower, upper
    type(vix_joint_fit_result) :: fits(2)
    real(dp) :: weights(3)
    character(len=16) :: word
    integer :: n, m, i, j, io

    call header('spx', n)
    allocate(spx(n))
    do i = 1, n
        read(input_unit, *, iostat=io) spx(i)%spot, spx(i)%maturity, spx(i)%rate, spx(i)%dividend_yield, m
        if (io /= 0 .or. m < 1 .or. m > 100000) error stop 'expected: spot maturity rate dividend_yield nstrikes'
        allocate(spx(i)%side(m), spx(i)%strike(m), spx(i)%price(m))
        do j = 1, m
            read(input_unit, *, iostat=io) spx(i)%side(j), spx(i)%strike(j), spx(i)%price(j)
            if (io /= 0) error stop 'expected: side strike premium'
        end do
    end do
    call header('vix_futures', n)
    allocate(fut_t(n), fut_p(n))
    do i = 1, n
        read(input_unit, *, iostat=io) fut_t(i), fut_p(i)
        if (io /= 0) error stop 'expected: maturity price'
    end do
    call header('vix_options', n)
    allocate(vix(n))
    do i = 1, n
        read(input_unit, *, iostat=io) vix(i)%maturity, vix(i)%rate, vix(i)%futures, m
        if (io /= 0 .or. m < 1 .or. m > 100000) error stop 'expected: maturity rate futures nstrikes'
        allocate(vix(i)%side(m), vix(i)%strike(m), vix(i)%price(m))
        do j = 1, m
            read(input_unit, *, iostat=io) vix(i)%side(j), vix(i)%strike(j), vix(i)%price(j)
            if (io /= 0) error stop 'expected: side strike premium'
        end do
    end do
    call model_line('start', start)
    call model_line('lower', lower)
    call model_line('upper', upper)
    read(input_unit, *, iostat=io) word, weights
    if (io /= 0 .or. word /= 'weights') error stop 'expected: weights spx futures options'

    fits(1) = fit_heston_spx_vix(spx, fut_t, fut_p, vix, start, lower, upper, [1.0_dp, 0.0_dp, 0.0_dp])
    fits(2) = fit_heston_spx_vix(spx, fut_t, fut_p, vix, start, lower, upper, weights)

    write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,sigma,rho,spx_rmse,futures_rmse,options_rmse'
    call summary('spx_only', fits(1))
    call summary('joint', fits(2))
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'market,maturity,side,strike,quote,spx_only,joint,quote_iv,spx_only_iv,joint_iv'
    call instruments()
contains
    subroutine header(name, count)
        character(*), intent(in) :: name
        integer, intent(out) :: count

        read(input_unit, *, iostat=io) word, count
        if (io /= 0 .or. word /= name .or. count < 0 .or. count > 10000) error stop 'expected a section header'
    end subroutine header

    subroutine model_line(name, p)
        character(*), intent(in) :: name
        type(heston_parameters), intent(out) :: p

        read(input_unit, *, iostat=io) word, p%v0, p%kappa, p%theta, p%sigma, p%rho
        if (io /= 0 .or. word /= name) error stop 'expected: start/lower/upper v0 kappa theta sigma rho'
    end subroutine model_line

    subroutine summary(name, f)
        character(*), intent(in) :: name
        type(vix_joint_fit_result), intent(in) :: f

        write(output_unit, '(a,",",i0,",",i0,",",l1,8(",",es15.7e3))') name, f%status, f%iterations, f%at_bound, &
            f%model%v0, f%model%kappa, f%model%theta, f%model%sigma, f%model%rho, f%spx_rmse, f%futures_rmse, &
            f%options_rmse
    end subroutine summary

    subroutine instruments()
        type(heston_result) :: h(2)
        type(heston_vix_future_result) :: hf(2)
        type(heston_vix_option_result), allocatable :: ho(:,:)
        type(iv_result) :: iv(3)
        integer :: k

        do i = 1, size(spx)
            do j = 1, size(spx(i)%strike)
                do k = 1, 2
                    h(k) = heston_price(spx(i)%side(j), spx(i)%spot, spx(i)%strike(j), spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, fits(k)%model)
                end do
                write(output_unit, '(a,",",es15.7e3,",",i0,4(",",es15.7e3),",,,")') 'spx', spx(i)%maturity, &
                    spx(i)%side(j), spx(i)%strike(j), spx(i)%price(j), h%price
            end do
        end do
        do i = 1, size(fut_t)
            do k = 1, 2
                hf(k) = heston_vix_future(fits(k)%model, fut_t(i))
            end do
            write(output_unit, '(a,",",es15.7e3,",,,",es15.7e3,2(",",es15.7e3),",,,")') 'vix_future', fut_t(i), fut_p(i), &
                hf%price
        end do
        do i = 1, size(vix)
            allocate(ho(size(vix(i)%strike), 2))
            do k = 1, 2
                call heston_vix_option_strip(vix(i)%side, fits(k)%model, vix(i)%strike, vix(i)%maturity, &
                    vix(i)%rate, ho(:,k))
            end do
            do j = 1, size(vix(i)%strike)
                ! Implied vols on the quoted future for the quote, on each model's own future otherwise.
                iv(1) = vix_option_implied_vol(vix(i)%side(j), vix(i)%futures, vix(i)%strike(j), vix(i)%maturity, &
                    vix(i)%rate, vix(i)%price(j))
                do k = 1, 2
                    iv(k+1) = vix_option_implied_vol(vix(i)%side(j), ho(j,k)%futures, vix(i)%strike(j), &
                        vix(i)%maturity, vix(i)%rate, ho(j,k)%price)
                end do
                write(output_unit, '(a,",",es15.7e3,",",i0,7(",",es15.7e3))') 'vix_option', vix(i)%maturity, &
                    vix(i)%side(j), vix(i)%strike(j), vix(i)%price(j), ho(j,:)%price, iv%vol
            end do
            deallocate(ho)
        end do
    end subroutine instruments
end program vix_joint_fit

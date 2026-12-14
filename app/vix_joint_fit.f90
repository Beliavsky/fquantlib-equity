! Joint SPX + VIX calibration diagnostic, Heston (default) or 3/2
! (argument three_halves). Input:
!   spx n           then per slice: spot maturity rate dividend_yield nstrikes,
!                   rows: side(1 call, -1 put) strike premium
!   vix_futures n   then n rows: maturity price
!   vix_options n   then per slice: maturity rate futures nstrikes,
!                   rows: side strike premium
!   start v0 kappa theta sigma rho      (3/2: epsilon in place of sigma)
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
    use qf_three_halves, only: three_halves_parameters, three_halves_result, three_halves_price_strip, &
        three_halves_vix_future_result, three_halves_vix_future, three_halves_vix_option_result, &
        three_halves_vix_option_strip
    use qf_vix_joint, only: vix_option_slice, vix_joint_fit_result, fit_heston_spx_vix, &
        three_halves_joint_fit_result, fit_three_halves_spx_vix
    implicit none
    type(heston_price_slice), allocatable :: spx(:)
    type(vix_option_slice), allocatable :: vix(:)
    real(dp), allocatable :: fut_t(:), fut_p(:)
    real(dp) :: start(5), lower(5), upper(5), fitted(5,2), blocks(3,2)
    type(vix_joint_fit_result) :: hfit
    type(three_halves_joint_fit_result) :: tfit
    integer :: fit_status(2), fit_iterations(2)
    logical :: fit_bound(2), three_halves
    real(dp) :: weights(3)
    character(len=16) :: word, mode
    integer :: n, m, i, j, io, k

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
    mode = 'heston'
    if (command_argument_count() >= 1) call get_command_argument(1, mode)
    if (mode /= 'heston' .and. mode /= 'three_halves') error stop 'usage: vix_joint_fit [heston|three_halves] < input'
    three_halves = mode == 'three_halves'
    call model_line('start', start)
    call model_line('lower', lower)
    call model_line('upper', upper)
    read(input_unit, *, iostat=io) word, weights
    if (io /= 0 .or. word /= 'weights') error stop 'expected: weights spx futures options'

    do k = 1, 2
        if (three_halves) then
            tfit = fit_three_halves_spx_vix(spx, fut_t, fut_p, vix, th(start), th(lower), th(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1))
            fitted(:,k) = [tfit%model%v0, tfit%model%kappa, tfit%model%theta, tfit%model%epsilon, tfit%model%rho]
            blocks(:,k) = [tfit%spx_rmse, tfit%futures_rmse, tfit%options_rmse]
            fit_status(k) = tfit%status
            fit_iterations(k) = tfit%iterations
            fit_bound(k) = tfit%at_bound
        else
            hfit = fit_heston_spx_vix(spx, fut_t, fut_p, vix, hp(start), hp(lower), hp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1))
            fitted(:,k) = [hfit%model%v0, hfit%model%kappa, hfit%model%theta, hfit%model%sigma, hfit%model%rho]
            blocks(:,k) = [hfit%spx_rmse, hfit%futures_rmse, hfit%options_rmse]
            fit_status(k) = hfit%status
            fit_iterations(k) = hfit%iterations
            fit_bound(k) = hfit%at_bound
        end if
    end do

    if (three_halves) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,epsilon,rho,spx_rmse,futures_rmse,' &
            //'options_rmse'
    else
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,sigma,rho,spx_rmse,futures_rmse,' &
            //'options_rmse'
    end if
    call summary('spx_only', 1)
    call summary('joint', 2)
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
        real(dp), intent(out) :: p(5)

        read(input_unit, *, iostat=io) word, p
        if (io /= 0 .or. word /= name) error stop 'expected: start/lower/upper v0 kappa theta sigma rho'
    end subroutine model_line

    pure type(heston_parameters) function hp(x)
        real(dp), intent(in) :: x(5)

        hp = heston_parameters(x(1), x(2), x(3), x(4), x(5))
    end function hp

    pure type(three_halves_parameters) function th(x)
        real(dp), intent(in) :: x(5)

        th = three_halves_parameters(x(1), x(2), x(3), x(4), x(5))
    end function th

    subroutine summary(name, kk)
        character(*), intent(in) :: name
        integer, intent(in) :: kk

        write(output_unit, '(a,",",i0,",",i0,",",l1,8(",",es15.7e3))') name, fit_status(kk), fit_iterations(kk), &
            fit_bound(kk), fitted(:,kk), blocks(:,kk)
    end subroutine summary

    subroutine instruments()
        type(heston_result), allocatable :: h(:)
        type(three_halves_result), allocatable :: t(:)
        type(heston_vix_future_result) :: hf
        type(three_halves_vix_future_result) :: tf
        type(heston_vix_option_result), allocatable :: ho(:)
        type(three_halves_vix_option_result), allocatable :: to(:)
        real(dp), allocatable :: price(:,:), futures(:,:)
        real(dp) :: fprice(2)
        type(iv_result) :: iv(3)
        integer :: kk, calls

        do i = 1, size(spx)
            m = size(spx(i)%strike)
            allocate(price(m, 2), h(m), t(m))
            do kk = 1, 2
                if (three_halves) then
                    call three_halves_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, th(fitted(:,kk)), t, calls)
                    price(:,kk) = t%price
                else
                    h = heston_price(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, spx(i)%rate, &
                        spx(i)%dividend_yield, hp(fitted(:,kk)))
                    price(:,kk) = h%price
                end if
            end do
            do j = 1, m
                write(output_unit, '(a,",",es15.7e3,",",i0,4(",",es15.7e3),",,,")') 'spx', spx(i)%maturity, &
                    spx(i)%side(j), spx(i)%strike(j), spx(i)%price(j), price(j,:)
            end do
            deallocate(price, h, t)
        end do
        do i = 1, size(fut_t)
            do kk = 1, 2
                if (three_halves) then
                    tf = three_halves_vix_future(th(fitted(:,kk)), fut_t(i))
                    fprice(kk) = tf%price
                else
                    hf = heston_vix_future(hp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = hf%price
                end if
            end do
            write(output_unit, '(a,",",es15.7e3,",,,",es15.7e3,2(",",es15.7e3),",,,")') 'vix_future', fut_t(i), &
                fut_p(i), fprice
        end do
        do i = 1, size(vix)
            m = size(vix(i)%strike)
            allocate(price(m, 2), futures(m, 2), ho(m), to(m))
            do kk = 1, 2
                if (three_halves) then
                    call three_halves_vix_option_strip(vix(i)%side, th(fitted(:,kk)), vix(i)%strike, &
                        vix(i)%maturity, vix(i)%rate, to)
                    price(:,kk) = to%price
                    futures(:,kk) = to%futures
                else
                    call heston_vix_option_strip(vix(i)%side, hp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, ho)
                    price(:,kk) = ho%price
                    futures(:,kk) = ho%futures
                end if
            end do
            do j = 1, m
                ! Implied vols on the quoted future for the quote, on each model's own future otherwise.
                iv(1) = vix_option_implied_vol(vix(i)%side(j), vix(i)%futures, vix(i)%strike(j), vix(i)%maturity, &
                    vix(i)%rate, vix(i)%price(j))
                do kk = 1, 2
                    iv(kk+1) = vix_option_implied_vol(vix(i)%side(j), futures(j,kk), vix(i)%strike(j), &
                        vix(i)%maturity, vix(i)%rate, price(j,kk))
                end do
                write(output_unit, '(a,",",es15.7e3,",",i0,7(",",es15.7e3))') 'vix_option', vix(i)%maturity, &
                    vix(i)%side(j), vix(i)%strike(j), vix(i)%price(j), price(j,:), iv%vol
            end do
            deallocate(price, futures, ho, to)
        end do
    end subroutine instruments
end program vix_joint_fit

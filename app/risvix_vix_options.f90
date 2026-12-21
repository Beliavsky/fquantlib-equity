! RISVIX step 2: fit (sigma_V, sigma_theta, lambda, mu) of the rough
! instantaneous squared VIX model (qf_risvix) to one date's VIX options, with
! alpha and kappa from risvix_term_fit and the date's states either given or
! fitted to that date's VIX indices.
!
!   risvix_vix_options [terms [steps_per_year]] < input
!
! Input (free format, one item per line):
!   alpha kappa
!   state V0 theta0                     (decimal variance), or
!   indices VIX9D VIX VIX3M VIX6M       (index points; states fitted at alpha, kappa)
!   start sigma_V sigma_theta lambda mu
!   lower ...
!   upper ...                           (lower = upper holds a parameter)
!   vix_options n
!   maturity rate nstrikes              (n times, maturity in years)
!   side strike price                   (nstrikes times; side 1 call, -1 put; points)
! If every parameter is held, the options are only priced.
! Prints the fit, then per option the quote, the model price, the error, and
! Black implied vols of both on the model future, with the model future per expiry.
program risvix_vix_options
    use, intrinsic :: iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp, iv_result
    use qf_risvix, only: risvix_parameters, risvix_option_slice, risvix_option_fit_result, risvix_option_fit, &
        risvix_vix_option_strip, risvix_vix_result, risvix_state_fit, risvix_weight, risvix_vix
    use qf_vix_options, only: vix_option_implied_vol
    implicit none
    real(dp), parameter :: tau(4) = [9.0_dp, 30.0_dp, 93.0_dp, 183.0_dp]/365
    type(risvix_option_slice), allocatable :: sl(:)
    type(risvix_parameters) :: start, lo, hi
    type(risvix_option_fit_result) :: fit
    type(risvix_vix_result), allocatable :: o(:)
    type(iv_result) :: ivq, ivm
    real(dp) :: alpha, kappa, v0, theta0, x(4), idx(4), sse
    character(len=16) :: word
    integer :: io, n, i, j, m, terms, spy

    terms = 256
    spy = 365
    if (command_argument_count() >= 1) then
        call get_command_argument(1, word)
        read(word, *, iostat=io) terms
        if (io /= 0 .or. terms < 16) error stop 'terms: an integer, at least 16'
    end if
    if (command_argument_count() >= 2) then
        call get_command_argument(2, word)
        read(word, *, iostat=io) spy
        if (io /= 0 .or. spy < 12) error stop 'steps_per_year: an integer, at least 12'
    end if
    read(input_unit, *, iostat=io) alpha, kappa
    if (io /= 0) error stop 'expected: alpha kappa'
    read(input_unit, '(a)', iostat=io) word
    backspace(input_unit)
    if (word(1:5) == 'state') then
        read(input_unit, *, iostat=io) word, v0, theta0
        if (io /= 0) error stop 'expected: state V0 theta0'
    else
        read(input_unit, *, iostat=io) word, idx
        if (io /= 0 .or. word /= 'indices') error stop 'expected: state V0 theta0, or indices VIX9D VIX VIX3M VIX6M'
        call risvix_state_fit(risvix_weight(alpha, kappa, tau), idx, v0, theta0, sse)
        write(output_unit, '(a,4f8.3,a,4f8.3,a,es10.2)') 'indices', idx, ' fitted', &
            risvix_vix(alpha, kappa, v0, theta0, tau), ', sse', sse
    end if
    call model_line('start', start)
    call model_line('lower', lo)
    call model_line('upper', hi)
    read(input_unit, *, iostat=io) word, n
    if (io /= 0 .or. word /= 'vix_options' .or. n < 1) error stop 'expected: vix_options n'
    allocate(sl(n))
    do i = 1, n
        read(input_unit, *, iostat=io) sl(i)%maturity, sl(i)%rate, m
        if (io /= 0 .or. m < 1) error stop 'expected: maturity rate nstrikes'
        allocate(sl(i)%side(m), sl(i)%strike(m), sl(i)%price(m))
        do j = 1, m
            read(input_unit, *, iostat=io) sl(i)%side(j), sl(i)%strike(j), sl(i)%price(j)
            if (io /= 0) error stop 'expected: side strike price'
        end do
    end do
    write(output_unit, '(a,f8.5,a,f9.5,a,2f9.3)') 'alpha', alpha, ', kappa', kappa, &
        '; states as volatilities (points) V0, theta0:', 100*sqrt(v0), 100*sqrt(theta0)
    fit = risvix_option_fit(sl, v0, theta0, start, lo, hi, terms=terms, steps_per_year=spy)
    write(output_unit, '(a)') 'status,evaluations,sigma_v,sigma_theta,lambda,mu,rmse'
    write(output_unit, '(i0,",",i0,5(",",es13.6))') fit%status, fit%evaluations, fit%model%sigma_v, &
        fit%model%sigma_theta, fit%model%lambda, fit%model%mu, fit%rmse
    write(output_unit, '(/,a)') 'maturity,side,strike,quote,model,error,model_future,quote_iv,model_iv'
    do i = 1, n
        allocate(o(size(sl(i)%strike)))
        call risvix_vix_option_strip(sl(i)%side, fit%model, v0, theta0, sl(i)%strike, sl(i)%maturity, sl(i)%rate, o, &
            terms, spy)
        do j = 1, size(o)
            ivq = vix_option_implied_vol(sl(i)%side(j), o(j)%future, sl(i)%strike(j), sl(i)%maturity, sl(i)%rate, &
                sl(i)%price(j))
            ivm = vix_option_implied_vol(sl(i)%side(j), o(j)%future, sl(i)%strike(j), sl(i)%maturity, sl(i)%rate, &
                o(j)%price)
            write(output_unit, '(f8.5,",",i0,7(",",f10.5))') sl(i)%maturity, sl(i)%side(j), sl(i)%strike(j), &
                sl(i)%price(j), o(j)%price, o(j)%price - sl(i)%price(j), o(j)%future, ivq%vol, ivm%vol
        end do
        deallocate(o)
    end do
contains
    subroutine model_line(name, p)
        character(*), intent(in) :: name
        type(risvix_parameters), intent(out) :: p

        read(input_unit, *, iostat=io) word, x
        if (io /= 0 .or. word /= name) error stop 'expected: start/lower/upper sigma_V sigma_theta lambda mu'
        p = risvix_parameters(alpha, kappa, x(1), x(2), x(3), x(4))
    end subroutine model_line
end program risvix_vix_options

program vix_futures
    use iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp
    use qf_heston, only: heston_parameters
    use qf_vix_futures, only: vix_futures_result, heston_vix_future_result, vix_futures_replication, &
        heston_vix_future
    implicit none
    character(len=16) :: mode
    type(heston_parameters) :: model
    type(heston_vix_future_result) :: h
    type(vix_futures_result) :: r
    real(dp) :: fv, maturity, rate
    real(dp), allocatable :: t(:), k(:), c(:), p(:)
    integer :: n, i, io

    do
        read(input_unit, *, iostat=io) mode
        if (io /= 0) exit
        select case (trim(mode))
        case ('heston')
            read(input_unit, *, iostat=io) model%v0, model%kappa, model%theta, model%sigma
            if (io /= 0) error stop 'expected v0 kappa theta sigma'
            model%rho = 0
            read(input_unit, *, iostat=io) n
            if (io /= 0 .or. n < 1 .or. n > 100000) error stop 'expected maturity count'
            allocate(t(n))
            read(input_unit, *, iostat=io) t
            if (io /= 0) error stop 'expected maturities in years'
            write(output_unit, '(a)') 'maturity,status,price,expected_square,upper_bound,vix_variance,estimated_error'
            do i = 1, n
                h = heston_vix_future(model, t(i))
                write(output_unit, '(es24.16e3,",",i0,5(",",es24.16e3))') t(i), h%status, h%price, &
                    h%expected_square, sqrt(h%expected_square), h%vix_variance, h%estimated_error
            end do
            deallocate(t)
        case ('replicate')
            read(input_unit, *, iostat=io) fv, maturity, rate, n
            if (io /= 0) error stop 'expected forward_variance maturity rate nstrikes'
            if (n < 2 .or. n > 100000) error stop 'invalid strike count'
            allocate(k(n), c(n), p(n))
            do i = 1, n
                read(input_unit, *, iostat=io) k(i), c(i), p(i)
                if (io /= 0) error stop 'expected strike call put'
            end do
            r = vix_futures_replication(fv, maturity, rate, k, c, p)
            write(output_unit, '(a)') 'status,price,upper_bound,vix_variance,parity_forward,split_strike,strip_sum'
            write(output_unit, '(i0,6(",",es24.16e3))') r%status, r%price, r%upper_bound, r%vix_variance, &
                r%parity_forward, r%split_strike, r%strip_sum
            deallocate(k, c, p)
        case default
            error stop 'expected mode heston or replicate'
        end select
    end do
end program vix_futures

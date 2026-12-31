! Options on futures and forwards with stochastic rates (Miltersen and
! Schwartz 1998, qf_ms_options) under a fitted Casassus-Collin-Dufresne
! model, or under Schwartz's (1997) copper estimates.
!
! usage: commodity_ms_options [--ccd FILE] [--rate R] [--lag Y]
!
! FILE is a commodity_ccd output; the first parameter column (the first of
! --models, 'full' by default) is used. Without --ccd the model is
! Schwartz's copper model 3 of their numerical example. For option expiries
! t of 0.25 to 2 years on futures maturing at t + lag (default 1/8 year) and
! t + 1, it prints the variance of ln G(t, T), the volatility it implies,
! the corrections alpha (futures) and beta (forwards), the forward/futures
! ratio H(0, T), and at-the-money calls on G = 100 with P(0, t) = e^{-R t}:
! eq. 16, eq. 16 without alpha (Black with the model's variance), and Black
! with the spot volatility (their M1).
program commodity_ms_options
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use qf_equity, only: dp, qf_call, black_price
    use qf_ms_options
    use qf_ccd, only: ccd_ncore, ccd_core_names, ccd_sx
    implicit none
    character(len=512) :: arg, path
    real(dp) :: rate, lag, p(ccd_ncore), ex(5), mat, v, a, b, h, p0t, c1, c2, c3, c4, sspot
    integer :: k, i, j, nargs
    logical :: use_ccd
    type(ms_s97) :: m

    path = ''
    rate = 0.05_dp
    lag = 0.125_dp
    nargs = command_argument_count()
    k = 1
    do while (k <= nargs)
        call get_command_argument(k, arg)
        select case (trim(arg))
        case ('--ccd')
            k = k + 1
            call get_command_argument(k, path)
        case ('--rate')
            k = k + 1
            call get_command_argument(k, arg)
            read(arg, *) rate
        case ('--lag')
            k = k + 1
            call get_command_argument(k, arg)
            read(arg, *) lag
        case default
            write(error_unit, '(a)') 'usage: commodity_ms_options [--ccd FILE] [--rate R] [--lag Y]'
            stop 1
        end select
        k = k + 1
    end do
    use_ccd = len_trim(path) > 0
    if (use_ccd) then
        call read_ccd(trim(path), p)
        sspot = p(ccd_sx)
        write(output_unit, '(a)') 'Casassus-Collin-Dufresne parameters from '//trim(path)
        write(output_unit, '(5(a6,f9.4))') (ccd_core_names(i), p(i), i = 1, ccd_ncore)
    else
        m = ms_s97()
        sspot = m%ss
        write(output_unit, '(a)') 'Schwartz (1997) model 3, copper (Table 10), as in Miltersen and Schwartz Section VI'
    end if
    write(output_unit, '(a,f6.3,a)') 'P(0, t) = exp(-', rate, ' t); at-the-money calls on G(0, T) = 100'
    ex = [0.25_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp]
    write(output_unit, '(a)') '     t      T   vol(G)    alpha     beta   H(0,T)   eq.16  no alpha  forward  M1 (spot vol)'
    do j = 1, 2
        do i = 1, size(ex)
            mat = merge(ex(i) + lag, ex(i) + 1, j == 1)
            if (use_ccd) then
                call ms_ccd_moments(p, ex(i), mat, v, a, b, h)
            else
                call ms_s97_moments(m, ex(i), mat, v, a, b, h)
            end if
            p0t = exp(-rate*ex(i))
            c1 = ms_futures_option(qf_call, 100.0_dp, 100.0_dp, p0t, v, a)
            c2 = ms_futures_option(qf_call, 100.0_dp, 100.0_dp, p0t, v, 0.0_dp)
            c3 = ms_forward_option(qf_call, 100.0_dp, 100.0_dp, p0t, v, b)
            c4 = black_price(qf_call, 100.0_dp, 100.0_dp, p0t, sspot*sqrt(ex(i)))
            write(output_unit, '(2f7.3,f9.4,2f9.5,f9.5,4f9.3)') ex(i), mat, sqrt(v/ex(i)), a, b, exp(h), c1, c2, c3, c4
        end do
    end do

contains

    ! the first value after each core parameter name in a commodity_ccd output
    subroutine read_ccd(path, p)
        character(len=*), intent(in) :: path
        real(dp), intent(out) :: p(ccd_ncore)
        character(len=1024) :: line
        character(len=16) :: name
        logical :: got(ccd_ncore)
        integer :: u, io, i

        open(newunit=u, file=path, status='old', action='read', iostat=io)
        if (io /= 0) then
            write(error_unit, '(a)') 'cannot read '//path
            stop 1
        end if
        got = .false.
        p = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            read(line, *, iostat=io) name
            if (io /= 0) cycle
            do i = 1, ccd_ncore
                if (got(i) .or. trim(name) /= trim(ccd_core_names(i))) cycle
                read(line, *, iostat=io) name, p(i)
                if (io == 0) got(i) = .true.
            end do
        end do
        close(u)
        if (.not. all(got)) then
            write(error_unit, '(a)') 'parameter table not found in '//path
            stop 1
        end if
    end subroutine read_ccd

end program commodity_ms_options

! Fit Heston, double Heston, NIG, CGMY, Meixner, Kou, displaced diffusion,
! displaced Merton and generalized hyperbolic to a European option chain
! and compare their implied volatilities.
!
!   cf_calibrate chain.txt [family ...]
!
! family: heston, double_heston, nig, cgmy, meixner, kou, displaced,
! displaced_merton, gh (default: all). The displacement d is in price units.
! chain.txt, one item a line ('#' starts a comment):
!   spot S
!   rate r                   continuously compounded
!   yield q                  continuous dividend yield
!   option T C|P K price     maturity in years, present value
!
! Output: per family the parameters and the RMS implied-volatility error,
! then per option the market and model Black-Scholes volatilities.
program cf_calibrate_app
    use, intrinsic :: iso_fortran_env, only: output_unit
    use qf_equity, only: dp, qf_ok, qf_call, qf_put
    use qf_cf_models
    implicit none
    character(len=*), parameter :: names(9) = [character(len=16) :: 'heston', 'double_heston', 'nig', 'cgmy', &
        'meixner', 'kou', 'displaced', 'displaced_merton', 'gh']
    character(len=1024) :: file, arg, line
    type(cfm_slice), allocatable :: sl(:)
    type(cfm_fit_result) :: fit(9)
    logical :: use(9)
    real(dp), allocatable :: mv(:), pv(:, :)
    integer :: i, j, q, n, fam
    real(dp) :: spot

    if (command_argument_count() < 1) error stop 'usage: cf_calibrate chain.txt [family ...]'
    call get_command_argument(1, file)
    use = command_argument_count() == 1
    do i = 2, command_argument_count()
        call get_command_argument(i, arg)
        j = findloc(names, trim(arg), 1)
        if (j == 0) error stop 'family must be heston, double_heston, nig, cgmy, meixner, kou, displaced, displaced_merton or gh'
        use(j) = .true.
    end do
    call read_chain(trim(file), sl)
    n = sum([(size(sl(q)%strike), q = 1, size(sl))])
    write(output_unit, '(i0,a,i0,a)') n, ' options, ', size(sl), ' maturities'
    write(output_unit, '(a)') 'family,rmse_vol,iterations,parameters'
    do i = 1, 9
        if (.not. use(i)) cycle
        fit(i) = run(i)
        fam = fit(i)%model%family
        if (fit(i)%status /= qf_ok) then
            write(output_unit, '(a,a)') trim(names(i)), ',failed'
            use(i) = .false.
            cycle
        end if
        line = trim(names(i)) // ',' // num(fit(i)%rmse_vol) // ','
        write(line(len_trim(line)+1:), '(i0)') fit(i)%iterations
        do j = 1, merge(5, cfm_count(fam), i == 1)
            line = trim(line) // ',' // num(fit(i)%model%p(j))
        end do
        write(output_unit, '(a)') trim(line)
    end do
    write(output_unit, '(a)') '# heston, double_heston: v0 kappa theta sigma rho (per factor); nig, meixner: ' // &
        'alpha beta delta; cgmy: C G M Y; kou: sigma lambda p eta1 eta2; ' // &
        'displaced: sigma d; displaced_merton: sigma d lambda muJ sigmaJ; gh: lambda alpha beta delta'
    write(output_unit, '(a)') ''
    write(output_unit, '(a)', advance='no') 'maturity,kind,strike,market_vol'
    do i = 1, 9
        if (use(i)) write(output_unit, '(a)', advance='no') ',' // trim(names(i))
    end do
    write(output_unit, '(a)') ''
    do q = 1, size(sl)
        n = size(sl(q)%strike)
        allocate(mv(n), pv(n, 9))
        do i = 1, 9
            if (use(i)) call cfm_slice_vols(fit(i)%model, sl(q), mv, pv(:, i))
        end do
        do j = 1, n
            write(output_unit, '(a,",",a,",",a,",",f0.4)', advance='no') num(sl(q)%maturity), &
                merge('C', 'P', sl(q)%side(j) == qf_call), num(sl(q)%strike(j)), mv(j)
            do i = 1, 9
                if (use(i)) write(output_unit, '(",",f0.4)', advance='no') pv(j, i)
            end do
            write(output_unit, '(a)') ''
        end do
        deallocate(mv, pv)
    end do
contains
    ! Fixed notation with 6 significant digits, trailing zeros dropped;
    ! exponent notation below 1e-3.
    function num(x) result(s)
        real(dp), intent(in) :: x
        character(len=:), allocatable :: s
        character(len=40) :: b
        integer :: e

        if (x /= 0 .and. abs(x) < 1.0e-3_dp) then
            write(b, '(es12.5)') x
            s = trim(adjustl(b))
            return
        end if
        e = max(0, 5 - floor(log10(max(abs(x), 1.0e-3_dp))))
        write(b, '(f0.' // achar(48 + min(e, 9)) // ')') x
        s = trim(adjustl(b))
        if (index(s, '.') > 0) then
            do while (s(len(s):len(s)) == '0')
                s = s(:len(s)-1)
            end do
            if (s(len(s):len(s)) == '.') s = s(:len(s)-1)
        end if
        if (s(1:1) == '.') s = '0' // s
        if (len(s) > 1) then
            if (s(1:2) == '-.') s = '-0' // s(2:)
        end if
    end function num

    ! Default starts and bounds; Heston is double Heston with the second
    ! factor held at zero.
    function run(i) result(out)
        integer, intent(in) :: i
        type(cfm_fit_result) :: out

        select case (i)
        case (1)
            out = cfm_calibrate(cfm_double_heston, sl, [0.02_dp, 2.0_dp, 0.03_dp, 0.5_dp, -0.7_dp, 0.0_dp, 1.0_dp, &
                0.0_dp, 0.5_dp, 0.0_dp], [1.0e-4_dp, 0.05_dp, 1.0e-4_dp, 0.05_dp, -0.99_dp, 0.0_dp, 1.0_dp, &
                0.0_dp, 0.5_dp, 0.0_dp], [0.5_dp, 20.0_dp, 0.5_dp, 3.0_dp, 0.99_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
                0.5_dp, 0.0_dp], 300)
        case (2)
            out = cfm_calibrate(cfm_double_heston, sl, [0.02_dp, 5.0_dp, 0.02_dp, 0.6_dp, -0.7_dp, 0.02_dp, &
                0.5_dp, 0.03_dp, 0.3_dp, -0.5_dp], [1.0e-4_dp, 1.0_dp, 1.0e-4_dp, 0.05_dp, -0.99_dp, 1.0e-4_dp, &
                0.01_dp, 1.0e-4_dp, 0.05_dp, -0.99_dp], [0.5_dp, 40.0_dp, 0.5_dp, 3.0_dp, 0.99_dp, 0.5_dp, &
                1.5_dp, 0.5_dp, 3.0_dp, 0.99_dp], 300)
        case (3)
            out = cfm_calibrate(cfm_nig, sl, [10.0_dp, -4.0_dp, 0.2_dp], [0.5_dp, -50.0_dp, 0.005_dp], &
                [100.0_dp, 50.0_dp, 5.0_dp], 300)
        case (4)
            out = cfm_calibrate(cfm_cgmy, sl, [0.5_dp, 5.0_dp, 10.0_dp, 0.5_dp], [1.0e-3_dp, 0.1_dp, 1.01_dp, &
                0.0_dp], [50.0_dp, 100.0_dp, 100.0_dp, 1.95_dp], 300)
        case (5)
            out = cfm_calibrate(cfm_meixner, sl, [0.2_dp, -0.5_dp, 1.0_dp], [0.01_dp, -3.1_dp, 0.01_dp], &
                [3.0_dp, 3.1_dp, 50.0_dp], 300)
        case (6)
            out = cfm_calibrate(cfm_kou, sl, [0.15_dp, 1.0_dp, 0.3_dp, 20.0_dp, 8.0_dp], [0.01_dp, 0.0_dp, 0.0_dp, &
                1.5_dp, 0.5_dp], [1.0_dp, 20.0_dp, 1.0_dp, 200.0_dp, 100.0_dp], 300)
        case (7)
            out = cfm_calibrate(cfm_displaced, sl, [0.1_dp, spot], [0.005_dp, -0.5_dp*spot], [2.0_dp, 5*spot], 300)
        case (8)
            out = cfm_calibrate(cfm_displaced_merton, sl, [0.1_dp, spot, 0.5_dp, -0.1_dp, 0.15_dp], &
                [0.001_dp, -0.5_dp*spot, 0.0_dp, -1.0_dp, 0.01_dp], [2.0_dp, 5*spot, 20.0_dp, 0.5_dp, 1.0_dp], 300)
        case (9)
            out = cfm_calibrate(cfm_gh, sl, [1.0_dp, 10.0_dp, -4.0_dp, 0.2_dp], [-5.0_dp, 0.5_dp, -50.0_dp, 0.005_dp], &
                [5.0_dp, 100.0_dp, 50.0_dp, 5.0_dp], 300)
        end select
    end function run

    subroutine read_chain(name, out)
        character(*), intent(in) :: name
        type(cfm_slice), allocatable, intent(out) :: out(:)
        character(len=1024) :: line
        character(len=64) :: key, kind
        real(dp) :: rate, yield, t, k, p
        real(dp), allocatable :: ts(:), kk(:), pp(:)
        integer, allocatable :: sd(:)
        integer :: u, io, i, c

        spot = -1
        rate = 0
        yield = 0
        allocate(ts(0), kk(0), pp(0), sd(0))
        open(newunit=u, file=name, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the chain file'
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            c = index(line, '#')
            if (c > 0) line = line(:c-1)
            if (len_trim(line) == 0) cycle
            read(line, *, iostat=io) key
            select case (trim(key))
            case ('spot')
                read(line, *, iostat=io) key, spot
            case ('rate')
                read(line, *, iostat=io) key, rate
            case ('yield')
                read(line, *, iostat=io) key, yield
            case ('option')
                read(line, *, iostat=io) key, t, kind, k, p
                if (io == 0 .and. t > 0 .and. k > 0 .and. (kind == 'C' .or. kind == 'P' .or. kind == 'c' .or. &
                    kind == 'p')) then
                    ts = [ts, t]
                    kk = [kk, k]
                    pp = [pp, p]
                    sd = [sd, merge(qf_call, qf_put, kind == 'C' .or. kind == 'c')]
                else
                    io = 1
                end if
            case default
                io = 1
            end select
            if (io /= 0) write(output_unit, '(a,a)') 'ignored line: ', trim(line)
        end do
        close(u)
        if (spot <= 0 .or. size(ts) == 0) error stop 'need spot and options'
        allocate(out(0))
        do i = 1, size(ts)
            if (any(ts(1:i-1) == ts(i))) cycle
            out = [out, cfm_slice(ts(i), spot*exp((rate - yield)*ts(i)), exp(-rate*ts(i)), pack(sd, ts == ts(i)), &
                pack(kk, ts == ts(i)), pack(pp, ts == ts(i)))]
        end do
    end subroutine read_chain
end program cf_calibrate_app

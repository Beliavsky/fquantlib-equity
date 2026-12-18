! Price options on VXX consistently with VIX futures and options.
!
!   vxx_options market.txt [paths]
!
! market.txt, one item a line ('#' starts a comment):
!   valuation YYYY-MM-DD
!   rate r                          continuously compounded, annual
!   vxx S                           VXX price on the valuation date
!   carry q                         investor fee plus borrow cost, annual (default 0.0089)
!   holiday YYYY-MM-DD              exchange holidays (any number)
!   previous_expiry YYYY-MM-DD      last monthly VIX expiry on or before valuation (default: the standard rule)
!   future YYYY-MM-DD F             monthly VIX futures by expiry, increasing; enough to cover the
!                                   VXX options (the index holds the next two contracts)
!   vix C|P YYYY-MM-DD K price      VIX options (expiry = a listed future's expiry), discounted
!   vxx C|P YYYY-MM-DD K [price]    VXX options (American), discounted market price optional
!   start  c kappa1 kappa2 sigma1 sigma2 alpha1 beta1 alpha2 beta2 lambda
!   lower  ten values               calibration bounds; equal bounds hold a parameter
!   upper  ten values               (defaults: all held at start)
! alpha <= 0 makes a driver Brownian.
!
! Output: the calibrated model; per VIX option the market and model Black
! volatilities; per VXX option the model American and European prices with
! standard errors, the market price, and Black-Scholes volatilities (yield
! = carry) of the model and market prices.
program vxx_options_app
    use, intrinsic :: iso_fortran_env, only: output_unit, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_call, qf_put
    use qf_vix_two_factor
    use qf_vxx
    implicit none
    character(len=1024) :: file, line, arg
    character(len=64) :: w(16)
    integer :: u, io, nw, valuation, prev, paths, i, j, k, q, nvx
    integer, allocatable :: hol(:), fexp(:), vkind(:), vexp(:), xkind(:), xexp(:)
    real(dp), allocatable :: fpx(:), vstrike(:), vprice(:), xstrike(:), xprice(:)
    real(dp) :: rate, spot, carry, start(vix2_nparam), lo(vix2_nparam), hi(vix2_nparam)
    logical :: have_lo, have_hi
    type(vix2_market) :: mk
    type(vix2_model) :: model
    type(vix2_tables) :: tb
    type(vix2_slice), allocatable :: sl(:)
    type(vix2_fit_result) :: fit
    type(vxx_schedule) :: sch
    type(vxx_paths) :: tr, pr
    type(vxx_option_result) :: o
    real(dp), allocatable :: mv(:), pv(:)

    if (command_argument_count() < 1) error stop 'usage: vxx_options market.txt [paths]'
    call get_command_argument(1, file)
    paths = 20000
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg)
        read(arg, *) paths
    end if
    valuation = -huge(1)
    prev = -huge(1)
    rate = 0
    spot = -1
    carry = 0.0089_dp
    start = [6.0_dp, 8.0_dp, 0.8_dp, 1.5_dp, 0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    have_lo = .false.
    have_hi = .false.
    allocate(hol(0), fexp(0), fpx(0), vkind(0), vexp(0), vstrike(0), vprice(0), xkind(0), xexp(0), xstrike(0), &
        xprice(0))
    open(newunit=u, file=trim(file), status='old', action='read', iostat=io)
    if (io /= 0) error stop 'cannot open the market file'
    do
        read(u, '(a)', iostat=io) line
        if (io /= 0) exit
        i = index(line, '#')
        if (i > 0) line = line(:i-1)
        call words(line, w, nw)
        if (nw == 0) cycle
        select case (trim(w(1)))
        case ('valuation')
            valuation = date(w(2))
        case ('previous_expiry')
            prev = date(w(2))
        case ('rate')
            read(w(2), *) rate
        case ('vxx')
            if (w(2) == 'C' .or. w(2) == 'P' .or. w(2) == 'c' .or. w(2) == 'p') then
                xkind = [xkind, kind_of(w(2))]
                xexp = [xexp, date(w(3))]
                xstrike = [xstrike, num(w(4))]
                if (nw >= 5) then
                    xprice = [xprice, num(w(5))]
                else
                    xprice = [xprice, ieee_value(0.0_dp, ieee_quiet_nan)]
                end if
            else
                read(w(2), *) spot
            end if
        case ('carry')
            read(w(2), *) carry
        case ('holiday')
            hol = [hol, date(w(2))]
        case ('future')
            fexp = [fexp, date(w(2))]
            fpx = [fpx, num(w(3))]
        case ('vix')
            vkind = [vkind, kind_of(w(2))]
            vexp = [vexp, date(w(3))]
            vstrike = [vstrike, num(w(4))]
            vprice = [vprice, num(w(5))]
        case ('start')
            start = [(num(w(1+j)), j = 1, vix2_nparam)]
        case ('lower')
            lo = [(num(w(1+j)), j = 1, vix2_nparam)]
            have_lo = .true.
        case ('upper')
            hi = [(num(w(1+j)), j = 1, vix2_nparam)]
            have_hi = .true.
        case default
            write(output_unit, '(a,a)') 'ignored line: ', trim(line)
        end select
    end do
    close(u)
    if (.not. have_lo) lo = start
    if (.not. have_hi) hi = start
    if (valuation == -huge(1) .or. spot <= 0 .or. size(fexp) < 3) error stop 'need valuation, vxx and futures'
    if (prev == -huge(1)) then
        mk = vix2_market_make(valuation, fexp, fpx, hol)
    else
        mk = vix2_market_make(valuation, fexp, fpx, hol, prev)
    end if
    if (mk%status /= qf_ok) error stop 'bad market: futures expiries must be increasing business days after valuation'
    write(output_unit, '(a,a,a,i0,a,i0,a)') 'valuation ', vx_iso(valuation), ', ', mk%m, ' futures, grid of ', &
        mk%n, ' business days'

    ! VIX option slices by future
    allocate(sl(0))
    do i = 1, mk%m
        k = count(vexp == fexp(i))
        if (k == 0) cycle
        sl = [sl, vix2_slice(i, pack(vkind, vexp == fexp(i)), pack(vstrike, vexp == fexp(i)), &
            pack(vprice, vexp == fexp(i)))]
    end do
    if (count([(any(fexp == vexp(i)), i = 1, size(vexp))]) /= size(vexp)) &
        write(output_unit, '(a)') 'warning: VIX options whose expiry is not a listed future were ignored'
    model = vix2_from_vector(start)
    if (size(sl) > 0 .and. any(hi > lo)) then
        fit = vix2_calibrate(mk, sl, rate, start, lo, hi, 200)
        if (fit%status /= qf_ok) error stop 'calibration failed'
        model = fit%model
        write(output_unit, '(a,i0,a,f0.5,a,i0)') 'calibration: iterations ', fit%iterations, ', rmse vol ', &
            fit%rmse_vol, ', options ', size(vstrike)
    end if
    write(output_unit, '(a)') 'model,c,kappa1,kappa2,sigma1,sigma2,alpha1,beta1,alpha2,beta2,lambda'
    write(output_unit, '(a,10(",",f0.5))') 'model', vix2_vector(model)
    tb = vix2_prepare(model, mk)
    if (tb%status /= qf_ok) error stop 'invalid model for this curve'

    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'vix_option,expiry,kind,strike,future,market_price,market_vol,model_vol'
    do q = 1, size(sl)
        allocate(mv(size(sl(q)%strike)), pv(size(sl(q)%strike)))
        call vix2_slice_vols(model, mk, tb, sl(q), rate, mv, pv)
        do j = 1, size(sl(q)%strike)
            write(output_unit, '(a,",",a,",",a,",",f0.2,",",f0.3,",",f0.4,2(",",f0.4))') 'vix_option', &
                vx_iso(mk%day(mk%expiry(sl(q)%future))), merge('C', 'P', sl(q)%kind(j) == qf_call), &
                sl(q)%strike(j), mk%future(sl(q)%future), sl(q)%price(j), mv(j), pv(j)
        end do
        deallocate(mv, pv)
    end do

    nvx = size(xstrike)
    if (nvx == 0) stop
    sch = vxx_standard_schedule(mk)
    if (sch%status /= qf_ok) error stop 'the futures do not cover a VXX roll period'
    ! the latest VXX expiry, as a grid day
    k = 0
    do i = 1, nvx
        k = max(k, grid_day(xexp(i)))
    end do
    if (k > sch%last) error stop 'VXX options expire beyond the listed futures (add later futures)'
    if (k < 1) error stop 'VXX options must expire after valuation'
    tr = vxx_simulate(model, mk, tb, sch, spot, rate, carry, k, paths, 101_int64)
    pr = vxx_simulate(model, mk, tb, sch, spot, rate, carry, k, paths, 202_int64)
    write(output_unit, '(a)') ''
    write(output_unit, '(a,f0.2,a,f0.4,a,i0,a)') 'vxx ', spot, ', carry ', carry, ', ', paths, &
        ' paths (training and pricing)'
    write(output_unit, '(a)') 'vxx_option,expiry,kind,strike,american,se,european,se_european,market,' // &
        'model_vol,market_vol'
    do i = 1, nvx
        j = grid_day(xexp(i))
        o = vxx_american(tr, pr, mk, xkind(i), xstrike(i), j, rate)
        write(output_unit, '(a,",",a,",",a,",",f0.2,4(",",f0.4),",",a,2(",",a))') 'vxx_option', vx_iso(mk%day(j)), &
            merge('C', 'P', xkind(i) == qf_call), xstrike(i), o%price, o%standard_error, o%european, &
            o%european_se, fmt(xprice(i)), fmt(vxx_black_vol(xkind(i), o%price, spot, xstrike(i), rate, carry, &
            mk%t(j))), fmt(vxx_black_vol(xkind(i), xprice(i), spot, xstrike(i), rate, carry, mk%t(j)))
    end do
contains
    ! The grid day on or before a date.
    integer function grid_day(d)
        integer, intent(in) :: d
        integer :: g

        grid_day = -1
        do g = 0, mk%n
            if (mk%day(g) <= d) grid_day = g
        end do
    end function grid_day

    function fmt(x) result(s)
        real(dp), intent(in) :: x
        character(len=:), allocatable :: s
        character(len=32) :: b

        if (ieee_is_finite(x)) then
            write(b, '(f0.4)') x
            s = trim(b)
        else
            s = ''
        end if
    end function fmt

    integer function date(s)
        character(*), intent(in) :: s

        date = vx_parse_date(s)
        if (date == -huge(1)) error stop 'bad date (want YYYY-MM-DD)'
    end function date

    real(dp) function num(s)
        character(*), intent(in) :: s
        integer :: e

        read(s, *, iostat=e) num
        if (e /= 0) error stop 'bad number'
    end function num

    integer function kind_of(s)
        character(*), intent(in) :: s

        select case (s(1:1))
        case ('C', 'c')
            kind_of = qf_call
        case ('P', 'p')
            kind_of = qf_put
        case default
            error stop 'option kind must be C or P'
        end select
    end function kind_of

    subroutine words(s, out, n)
        character(*), intent(in) :: s
        character(len=64), intent(out) :: out(:)
        integer, intent(out) :: n
        integer :: i, b

        n = 0
        i = 1
        do while (i <= len_trim(s))
            do while (i <= len_trim(s))
                if (s(i:i) /= ' ' .and. s(i:i) /= char(9) .and. s(i:i) /= char(13)) exit
                i = i + 1
            end do
            if (i > len_trim(s)) exit
            b = i
            do while (i <= len_trim(s))
                if (s(i:i) == ' ' .or. s(i:i) == char(9) .or. s(i:i) == char(13)) exit
                i = i + 1
            end do
            if (n < size(out)) then
                n = n + 1
                out(n) = s(b:i-1)
            end if
        end do
    end subroutine words
end program vxx_options_app

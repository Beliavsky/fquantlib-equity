! Joint SPX/VIX calibration by a martingale Schrodinger problem (Guyon 2020),
! qf_vix_schrodinger. Reads the vix_joint_fit / vix_consistency input format
! (spx, vix_futures and vix_options sections), then optional lines:
!   grid n1 nv n2                 grid sizes (default 81 61 241)
!   strikes spx_max vix_max       quotes used per slice (default 30 20)
!   tolerance spx_vol vix_vol     pricing tolerance in implied-volatility units
!                                 (default 0 0: exact fit)
!   solver tolerance max_iterations
!                                 scaled-gradient tolerance and Newton cap
!                                 (default 1e-8 60)
!   reference rho [rho ...]       reference correlations of ln X1 and ln V
!                                 (default -0.7); several give a model-risk table
! For each VIX option expiry T with SPX slices at T and T + 30 days: SPX
! out-of-the-money quotes with Black vega at least 1% of the largest (and
! price at least 1e-6 of the forward), and VIX out-of-the-money quotes between
! 0.5 F and 3 F likewise, evenly subsampled; the VIX future is held exactly.
! SPX strikes are reported as K/F. Output, per reference:
!   fit      status, iterations, seconds, largest implied-volatility error of
!            each block, entropy
!   option   quote and model implied volatilities (first reference only)
!   exotic   forward-start implied volatilities (T to T + 30 days) at
!            k = 0.9, 0.95, 1, 1.05, 1.1; E[VIX | X1] at X1 = 0.95, 1, 1.05;
!            correlation of ln X1 and VIX; P(X1 <= 0.95 and VIX >= 1.25 F)
program vix_schrodinger_app
    use iso_fortran_env, only: input_unit, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, bsm_implied_vol, iv_result
    use qf_vix, only: vix_term_30d
    use qf_vix_schrodinger
    implicit none
    type :: slice
        real(dp) :: spot = 0, maturity = 0, rate = 0, dividend_yield = 0, futures = 0
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)
    end type slice
    type(slice), allocatable :: spx(:), vix(:)
    real(dp), allocatable :: fut_t(:), fut_p(:), rhos(:)
    integer :: n1 = 81, nv = 61, n2 = 241, max_spx = 30, max_vix = 20
    real(dp) :: tol_spx = 0, tol_vix = 0, gtol = 1.0e-8_dp
    integer :: maxit = 60
    character(len=2000) :: line
    character(len=16) :: word
    real(dp) :: values(20)
    integer :: n, i, io, e

    call read_section('spx', spx, .true.)
    call header('vix_futures', n)
    allocate(fut_t(n), fut_p(n))
    do i = 1, n
        read(input_unit, *, iostat=io) fut_t(i), fut_p(i)
        if (io /= 0) error stop 'expected: maturity price'
    end do
    call read_section('vix_options', vix, .false.)
    rhos = [-0.7_dp]
    do
        read(input_unit, '(a)', iostat=io) line
        if (io /= 0) exit
        read(line, *, iostat=io) word
        if (io /= 0) cycle
        select case (word)
        case ('grid')
            read(line, *, iostat=io) word, n1, nv, n2
            if (io /= 0 .or. n1 < 5 .or. nv < 5 .or. n2 < 2*n1 - 1) error stop 'grid: n1 nv n2, n2 >= 2 n1 - 1'
        case ('strikes')
            read(line, *, iostat=io) word, max_spx, max_vix
            if (io /= 0 .or. max_spx < 2 .or. max_vix < 1) error stop 'strikes: spx_max vix_max'
        case ('tolerance')
            read(line, *, iostat=io) word, tol_spx, tol_vix
            if (io /= 0 .or. .not. (tol_spx >= 0 .and. tol_vix >= 0)) error stop 'tolerance: spx_vol vix_vol'
        case ('solver')
            read(line, *, iostat=io) word, gtol, maxit
            if (io /= 0 .or. .not. gtol > 0 .or. maxit < 1) error stop 'solver: tolerance max_iterations'
        case ('reference')
            values = ieee_value(0.0_dp, ieee_quiet_nan)
            read(line, *, iostat=io) word, values
            n = count(ieee_is_finite(values))
            if (n < 1) error stop 'reference: rho [rho ...]'
            rhos = values(:n)
            if (any(.not. abs(rhos) < 1)) error stop 'reference: |rho| < 1'
        end select
    end do

    write(output_unit, '(a)') 'fit,maturity,rho,status,iterations,seconds,spx_t1_iv_error,spx_t2_iv_error,' // &
        'vix_iv_error,future_error,entropy,spx_t1_quotes,spx_t2_quotes,vix_quotes'
    do e = 1, size(vix)
        call one_expiry(vix(e))
    end do
contains
    subroutine one_expiry(vs)
        type(slice), intent(in) :: vs
        type(schrodinger_quotes) :: q
        type(schrodinger_reference) :: ref
        type(schrodinger_result) :: r
        real(dp) :: t1, t2, fv, df, err1, err2, errv
        real(dp), allocatable :: vol1(:), vol2(:), volv(:)
        integer :: j1, j2, j, m
        real :: c0, c9

        t1 = vs%maturity
        j1 = 0
        j2 = 0
        do j = 1, size(spx)
            if (abs(spx(j)%maturity - t1) < 1.0e-6_dp) j1 = j
            if (abs(spx(j)%maturity - t1 - vix_term_30d) < 1.0e-6_dp) j2 = j
        end do
        if (j1 == 0 .or. j2 == 0) then
            write(output_unit, '(a,",",es15.7e3,a)') 'fit', t1, ',no SPX slices at T and T+30d'
            return
        end if
        t2 = spx(j2)%maturity
        fv = vs%futures
        do j = 1, size(fut_t)
            if (abs(fut_t(j) - t1) < 1.0e-6_dp) fv = fut_p(j)
        end do
        q%tau = vix_term_30d
        call spx_quotes(spx(j1), q%side1, q%strike1, q%price1, vol1, q%tol1, tol_spx)
        call spx_quotes(spx(j2), q%side2, q%strike2, q%price2, vol2, q%tol2, tol_spx)
        df = exp(-vs%rate*t1)
        q%future = fv
        call vix_quotes(vs, fv, df, q%side_v, q%strike_v, q%price_v, volv, q%tol_v, tol_vix)

        do m = 1, size(rhos)
            ref%rho = rhos(m)
            call cpu_time(c0)
            call schrodinger_fit(q, ref, r, n1=n1, nv=nv, n2=n2, tolerance=gtol, max_iterations=maxit)
            call cpu_time(c9)
            if (.not. allocated(r%p)) then
                write(output_unit, '(a,2(",",f0.4),",",i0,a)') 'fit', t1, rhos(m), r%status, ',,,,,,,invalid input'
                cycle
            end if
            err1 = iv_error(q%side1, q%strike1, r%model1, 1.0_dp, t1, vol1)
            err2 = iv_error(q%side2, q%strike2, r%model2, 1.0_dp, t2, vol2)
            errv = iv_error(q%side_v, q%strike_v, r%model_v, fv, t1, volv)
            write(output_unit, '(a,2(",",f0.4),",",i0,",",i0,",",f0.2,5(",",es11.3),3(",",i0))') 'fit', t1, &
                rhos(m), r%status, r%iterations, c9 - c0, err1, err2, errv, r%model_future - fv, r%entropy, &
                size(q%strike1), size(q%strike2), size(q%strike_v)
            if (m == 1) then
                write(output_unit, '(a)') 'option,maturity,market,strike,quote_iv,model_iv'
                call option_lines(t1, 'spx_t1', q%side1, q%strike1, r%model1, 1.0_dp, t1, vol1)
                call option_lines(t1, 'spx_t2', q%side2, q%strike2, r%model2, 1.0_dp, t2, vol2)
                call option_lines(t1, 'vix', q%side_v, q%strike_v, r%model_v, fv, t1, volv)
                write(output_unit, '(a)') 'exotic,maturity,rho,fwd_iv_90,fwd_iv_95,fwd_iv_100,fwd_iv_105,' // &
                    'fwd_iv_110,vix_given_x1_95,vix_given_x1_100,vix_given_x1_105,corr_lnx1_vix,p_down5_vixup25'
            end if
            call exotic_line(t1, rhos(m), r, fv)
        end do
    end subroutine one_expiry

    ! Out-of-the-money SPX quotes of a slice, normalized: strikes K/F, prices
    ! undiscounted / F; with their implied volatilities and tolerances.
    subroutine spx_quotes(s, side, k, p, vol, tol, tol_vol)
        type(slice), intent(in) :: s
        integer, allocatable, intent(out) :: side(:)
        real(dp), allocatable, intent(out) :: k(:), p(:), vol(:), tol(:)
        real(dp), intent(in) :: tol_vol
        real(dp), allocatable :: kk(:), cc(:), pp(:), kn(:), pn(:), vega(:), iv(:)
        integer, allocatable :: sd(:)
        real(dp) :: fwd, df
        integer :: j

        fwd = s%spot*exp((s%rate - s%dividend_yield)*s%maturity)
        df = exp(-s%rate*s%maturity)
        call both_sides(s, fwd, df, kk, cc, pp)
        kn = kk/fwd
        sd = merge(qf_call, qf_put, kn >= 1)
        pn = merge(cc, pp, kn >= 1)/(df*fwd)
        allocate(vega(size(kn)), iv(size(kn)))
        do j = 1, size(kn)
            call black_vega(sd(j), 1.0_dp, kn(j), s%maturity, pn(j), iv(j), vega(j))
        end do
        call choose(sd, kn, pn, iv, vega, max_spx, 0.0_dp, huge(1.0_dp), side, k, p, vol, tol, tol_vol)
    end subroutine spx_quotes

    subroutine vix_quotes(s, fv, df, side, k, p, vol, tol, tol_vol)
        type(slice), intent(in) :: s
        real(dp), intent(in) :: fv, df, tol_vol
        integer, allocatable, intent(out) :: side(:)
        real(dp), allocatable, intent(out) :: k(:), p(:), vol(:), tol(:)
        real(dp), allocatable :: kk(:), cc(:), pp(:), pn(:), vega(:), iv(:)
        integer, allocatable :: sd(:)
        integer :: j

        call both_sides(s, fv, df, kk, cc, pp)
        sd = merge(qf_call, qf_put, kk >= fv)
        pn = merge(cc, pp, kk >= fv)/df
        allocate(vega(size(kk)), iv(size(kk)))
        do j = 1, size(kk)
            call black_vega(sd(j), fv, kk(j), s%maturity, pn(j), iv(j), vega(j))
        end do
        call choose(sd, kk, pn, iv, vega, max_vix, 0.5_dp*fv, 3*fv, side, k, p, vol, tol, tol_vol)
    end subroutine vix_quotes

    ! Keep quotes in [lo, hi] with a finite implied volatility, price >= 1e-6 of
    ! the forward scale and vega >= 1% of the largest; subsample evenly to at
    ! most nmax.
    subroutine choose(sd, k, p, iv, vega, nmax, lo, hi, side, ko, po, volo, tolo, tol_vol)
        integer, intent(in) :: sd(:), nmax
        real(dp), intent(in) :: k(:), p(:), iv(:), vega(:), lo, hi, tol_vol
        integer, allocatable, intent(out) :: side(:)
        real(dp), allocatable, intent(out) :: ko(:), po(:), volo(:), tolo(:)
        logical :: keep(size(k))
        integer :: idx(size(k)), cnt, step, j

        keep = k >= lo .and. k <= hi .and. ieee_is_finite(iv) .and. ieee_is_finite(vega)
        if (count(keep) == 0) then
            allocate(side(0), ko(0), po(0), volo(0), tolo(0))
            return
        end if
        keep = keep .and. vega >= 0.01_dp*maxval(vega, mask=keep) .and. p >= 1.0e-6_dp*maxval(k, mask=keep)
        cnt = 0
        do j = 1, size(k)
            if (keep(j)) then
                cnt = cnt + 1
                idx(cnt) = j
            end if
        end do
        step = max(1, (cnt + nmax - 1)/nmax)
        idx(:(cnt + step - 1)/step) = idx(1:cnt:step)
        cnt = (cnt + step - 1)/step
        side = sd(idx(:cnt))
        ko = k(idx(:cnt))
        po = p(idx(:cnt))
        volo = iv(idx(:cnt))
        tolo = tol_vol*vega(idx(:cnt))
    end subroutine choose

    ! Black implied volatility and vega (undiscounted, forward f).
    subroutine black_vega(side, f, k, t, price, vol, vega)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, t, price
        real(dp), intent(out) :: vol, vega
        type(iv_result) :: iv
        real(dp) :: s, d1

        vol = ieee_value(0.0_dp, ieee_quiet_nan)
        vega = vol
        iv = bsm_implied_vol(side, f, k, t, 0.0_dp, 0.0_dp, price)
        if (iv%status /= qf_ok) return
        vol = iv%vol
        s = vol*sqrt(t)
        d1 = log(f/k)/s + s/2
        vega = f*sqrt(t)*exp(-d1**2/2)/sqrt(8*atan(1.0_dp))
    end subroutine black_vega

    real(dp) function ivol(side, f, k, t, price) result(vol)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, t, price
        type(iv_result) :: iv

        iv = bsm_implied_vol(side, f, k, t, 0.0_dp, 0.0_dp, price)
        vol = ieee_value(0.0_dp, ieee_quiet_nan)
        if (iv%status == qf_ok) vol = iv%vol
    end function ivol

    real(dp) function iv_error(side, k, model, f, t, vol) result(err)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: k(:), model(:), f, t, vol(:)
        integer :: j

        err = 0
        do j = 1, size(k)
            err = max(err, abs(ivol(side(j), f, k(j), t, model(j)) - vol(j)))
        end do
    end function iv_error

    subroutine option_lines(t1, market, side, k, model, f, t, vol)
        real(dp), intent(in) :: t1, k(:), model(:), f, t, vol(:)
        character(*), intent(in) :: market
        integer, intent(in) :: side(:)
        integer :: j

        do j = 1, size(k)
            write(output_unit, '(a,",",f0.4,",",a,3(",",es14.6))') 'option', t1, market, k(j), vol(j), &
                ivol(side(j), f, k(j), t, model(j))
        end do
    end subroutine option_lines

    subroutine exotic_line(t1, rho, r, fv)
        real(dp), intent(in) :: t1, rho, fv
        type(schrodinger_result), intent(in) :: r
        real(dp) :: fw(5), ks(5), c, ev(size(r%x1)), cond(3), mx, mv, sxx, svv, sxv, w, dig
        integer :: j, i, kk

        ks = [0.9_dp, 0.95_dp, 1.0_dp, 1.05_dp, 1.1_dp]
        do j = 1, 5
            c = schrodinger_forward_call(r, ks(j))
            if (ks(j) < 1) then
                fw(j) = ivol(qf_put, 1.0_dp, ks(j), vix_term_30d, c - (1 - ks(j)))
            else
                fw(j) = ivol(qf_call, 1.0_dp, ks(j), vix_term_30d, c)
            end if
        end do
        ev = schrodinger_vix_given_x1(r)
        do j = 1, 3
            cond(j) = interp(r%x1, ev, ks(j + 1))
        end do
        mx = 0
        mv = 0
        sxx = 0
        svv = 0
        sxv = 0
        dig = 0
        do kk = 1, size(r%v)
            do i = 1, size(r%x1)
                w = sum(r%p(:, i, kk))
                mx = mx + w*log(r%x1(i))
                mv = mv + w*r%v(kk)
                sxx = sxx + w*log(r%x1(i))**2
                svv = svv + w*r%v(kk)**2
                sxv = sxv + w*log(r%x1(i))*r%v(kk)
                if (r%x1(i) <= 0.95_dp .and. r%v(kk) >= 1.25_dp*fv) dig = dig + w
            end do
        end do
        write(output_unit, '(a,2(",",f0.4),10(",",es12.4))') 'exotic', t1, rho, fw, cond, &
            (sxv - mx*mv)/sqrt((sxx - mx**2)*(svv - mv**2)), dig
    end subroutine exotic_line

    ! Linear interpolation on an increasing grid (NaN values skipped).
    real(dp) function interp(x, y, xq) result(v)
        real(dp), intent(in) :: x(:), y(:), xq
        integer :: j

        v = ieee_value(0.0_dp, ieee_quiet_nan)
        do j = 1, size(x) - 1
            if (x(j) <= xq .and. xq <= x(j+1)) then
                v = y(j) + (y(j+1) - y(j))*(xq - x(j))/(x(j+1) - x(j))
                return
            end if
        end do
    end function interp

    subroutine header(name, count)
        character(*), intent(in) :: name
        integer, intent(out) :: count

        read(input_unit, *, iostat=io) word, count
        if (io /= 0 .or. word /= name .or. count < 0 .or. count > 10000) error stop 'expected a section header'
    end subroutine header

    subroutine read_section(name, s, is_spx)
        character(*), intent(in) :: name
        type(slice), allocatable, intent(out) :: s(:)
        logical, intent(in) :: is_spx
        integer :: m, j, cnt

        call header(name, cnt)
        allocate(s(cnt))
        do i = 1, cnt
            if (is_spx) then
                read(input_unit, *, iostat=io) s(i)%spot, s(i)%maturity, s(i)%rate, s(i)%dividend_yield, m
            else
                read(input_unit, *, iostat=io) s(i)%maturity, s(i)%rate, s(i)%futures, m
            end if
            if (io /= 0 .or. m < 1 .or. m > 100000) error stop 'expected a slice header'
            allocate(s(i)%side(m), s(i)%strike(m), s(i)%price(m))
            do j = 1, m
                read(input_unit, *, iostat=io) s(i)%side(j), s(i)%strike(j), s(i)%price(j)
                if (io /= 0) error stop 'expected: side strike premium'
            end do
        end do
    end subroutine read_section

    ! Calls and puts on the distinct strikes of a slice: quoted sides as given,
    ! the other side by parity with forward fwd and discount factor df.
    subroutine both_sides(s, fwd, df, k, c, p)
        type(slice), intent(in) :: s
        real(dp), intent(in) :: fwd, df
        real(dp), allocatable, intent(out) :: k(:), c(:), p(:)
        real(dp), allocatable :: ks(:)
        integer :: j, m, nk, idx
        logical, allocatable :: hc(:), hp(:)

        m = size(s%strike)
        allocate(ks(m))
        nk = 0
        do j = 1, m
            if (nk > 0) then
                if (any(ks(1:nk) == s%strike(j))) cycle
            end if
            nk = nk + 1
            ks(nk) = s%strike(j)
        end do
        k = sort(ks(1:nk))
        allocate(c(nk), p(nk), hc(nk), hp(nk))
        hc = .false.
        hp = .false.
        do j = 1, m
            idx = findloc(k, s%strike(j), 1)
            if (s%side(j) == qf_call) then
                c(idx) = s%price(j)
                hc(idx) = .true.
            else
                p(idx) = s%price(j)
                hp(idx) = .true.
            end if
        end do
        where (.not. hc) c = p + df*(fwd - k)
        where (.not. hp) p = c - df*(fwd - k)
        c = max(c, 0.0_dp)
        p = max(p, 0.0_dp)
    end subroutine both_sides

    pure function sort(a) result(b)
        real(dp), intent(in) :: a(:)
        real(dp) :: b(size(a)), t
        integer :: i2, j2

        b = a
        do i2 = 2, size(b)
            t = b(i2)
            j2 = i2 - 1
            do while (j2 >= 1)
                if (b(j2) <= t) exit
                b(j2+1) = b(j2)
                j2 = j2 - 1
            end do
            b(j2+1) = t
        end do
    end function sort
end program vix_schrodinger_app

! Two-step DCC-GARCH for SPY and VXX (qf_vx_garch marginals, qf_dcc
! correlation), with an out-of-sample hedging test.
!
!   spy_vxx_dcc indices.csv [start=756] [refit=21]
!
! indices.csv: Date and SPY, VXX, VIX, VIX3M, VVIX columns (spy_vxx_vix.csv);
! missing index values are carried forward. Daily log returns on the days
! VXX trades, from its first price change.
!
! Marginals (Student t NAGARCH, volatility scaled by exp(gx'x) with x at the
! previous close):
!   SPY  log(VIX/20)
!   VXX  log(VVIX/100), log(VIX/20), log(VIX/VIX3M)
! Correlation of the standardized shocks (bivariate t; bad news = SPY down,
! VXX up), with x1 = log(VIX/VIX3M) and x2 = log(VVIX/100) for the target:
!   constant; constant with covariates; DCC; asymmetric DCC (ADCC); ADCC
!   with covariates.
! Then the correlation by regime, and an expanding-window test: refit
! everything on days 1..t every `refit` days from day `start` and hedge SPY
! with VXX over the next days with beta = Cov/Var(VXX) from the forecasts of
! each model, from an OLS beta on the window, and from a 60-day rolling OLS
! beta; the variance of the hedged returns is compared, with Diebold-Mariano
! statistics (Newey-West, 10 lags) against the rolling beta.
program spy_vxx_dcc
    use iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_dates, only: iso_day
    use qf_vx_garch
    use qf_dcc
    implicit none
    character(len=1024) :: arg
    character(len=10), allocatable :: dtext(:)
    integer, allocatable :: dnum(:)
    real(dp), allocatable :: vxx(:), vix(:), vix3m(:), vvix(:), spy(:)
    integer :: n, start, refit, i, k
    integer, allocatable :: rdate(:), one(:)
    real(dp), allocatable :: rs(:), rv(:), xs(:, :), xv(:, :), xc(:, :), tau(:)
    real(dp), allocatable :: zs(:), zv(:), sgs(:), sgv(:), e(:, :), rho(:, :)
    logical, allocatable :: all_days(:)
    type(dcc_result) :: dres(5)
    character(len=*), parameter :: dname(5) = [character(len=26) :: 'constant', 'constant + covariates', 'DCC', &
        'ADCC', 'ADCC + covariates']

    if (command_argument_count() < 1) error stop 'usage: spy_vxx_dcc indices.csv [start=756] [refit=21]'
    call get_command_argument(1, arg)
    call read_indices(trim(arg))
    start = 756
    refit = 21
    do i = 2, command_argument_count()
        call get_command_argument(i, arg)
        k = index(arg, '=')
        select case (arg(:k - 1))
        case ('start')
            read(arg(k + 1:), *) start
        case ('refit')
            read(arg(k + 1:), *) refit
        case default
            error stop 'unknown argument'
        end select
    end do
    call make_returns()
    write(output_unit, '(a,a,a,a,a,i0,a,f0.3)') 'SPY and VXX ', dtext(findloc(dnum, rdate(1), 1)), ' to ', &
        dtext(findloc(dnum, rdate(n), 1)), ': ', n, ' daily returns; correlation ', corr(rs, rv)

    allocate(all_days(n), zs(n), zv(n), sgs(n), sgv(n), e(2, n), rho(n, 5))
    all_days = .true.
    call marginals(all_days, .true.)
    e(1, :) = zs
    e(2, :) = zv
    write(output_unit, '(a,f0.3,a,f0.3)') 'standardized shocks: correlation ', corr(zs, zv), &
        '; on days with SPY down and VXX up ', corr(pack(zs, zs < 0 .and. zv > 0), pack(zv, zs < 0 .and. zv > 0))

    write(output_unit, '(/,a)') 'correlation models: model,loglik,free parameters,converged'
    do k = 1, 5
        call fit_dcc(k, all_days, dres(k))
        write(output_unit, '(a,",",f0.1,",",i0,",",l1)') trim(dname(k)), dres(k)%loglik, count(dres(k)%free), &
            dres(k)%converged
    end do
    write(output_unit, '(a,f0.1,a,f0.1,a,f0.1,a,f0.1)') 'LR: DCC against constant ', &
        2*(dres(3)%loglik - dres(1)%loglik), '; ADCC against DCC ', 2*(dres(4)%loglik - dres(3)%loglik), &
        '; covariates in the target, ADCC ', 2*(dres(5)%loglik - dres(4)%loglik), '; static ', &
        2*(dres(2)%loglik - dres(1)%loglik)
    do k = 1, 5
        call show(dres(k), dname(k))
    end do
    call regimes()
    call hedge_test()
contains
    ! NAGARCH t marginals on the days in use; standardized shocks and
    ! one-step volatility forecasts on all days
    subroutine marginals(use, verbose)
        logical, intent(in) :: use(:), verbose
        type(vx_garch_result) :: ms, mv

        call fit_one(rs, xs, 1, 1.0_dp, use, ms, zs, sgs)
        call fit_one(rv, xv, 3, -0.5_dp, use, mv, zv, sgv)
        if (.not. (ms%loglik > -1.0e30_dp .and. mv%loglik > -1.0e30_dp)) error stop 'a marginal fit failed'
        if (verbose) then
            write(output_unit, '(/,a)') 'marginals: series,loglik,alpha,theta,beta,nu,gx (robust se)'
            write(output_unit, '(a,",",f0.1,4(",",f0.3),",",f0.3," (",f0.3,")")') 'SPY', ms%loglik, &
                ms%value(vxg_alpha), ms%value(vxg_theta), ms%value(vxg_beta), ms%value(vxg_nu), ms%value(vxg_gx), &
                ms%se_cluster(vxg_gx)
            write(output_unit, '(a,",",f0.1,4(",",f0.3),3(",",f0.3," (",f0.3,")"))') 'VXX', mv%loglik, &
                mv%value(vxg_alpha), mv%value(vxg_theta), mv%value(vxg_beta), mv%value(vxg_nu), &
                (mv%value(vxg_gx + i), mv%se_cluster(vxg_gx + i), i = 0, 2)
        end if
    end subroutine marginals

    subroutine fit_one(r, x, ncov, theta0, use, res, z, sig)
        real(dp), intent(in) :: r(:), x(:, :), theta0
        integer, intent(in) :: ncov
        logical, intent(in) :: use(:)
        type(vx_garch_result), intent(out) :: res
        real(dp), intent(out) :: z(:), sig(:)
        type(vx_garch_data) :: d
        type(vx_garch_params) :: p
        logical :: free(vxg_np)
        real(dp) :: xx(vxg_ncov, n), h(n), ll(n)
        integer :: j

        xx = 0
        xx(:ncov, :) = x(:ncov, :)
        call vx_garch_set_data(rdate, one, tau, r, 0.0_dp, 1000.0_dp, d, x=xx, use=use)
        p%kind = vxg_nagarch
        p%nu = 6
        p%k1 = 1
        p%k2 = 10
        p%b = 1
        p%rho = 1
        p%alpha = 0.1_dp
        p%theta = theta0
        ! start at persistence 0.95 whatever theta (omega > 0)
        p%beta = 0.95_dp - p%alpha*(1 + theta0**2)
        p%omega = sum(r**2, mask=use)/count(use)*(1 - vx_garch_persistence(p))
        free = .false.
        free([vxg_mu, vxg_omega, vxg_nu, vxg_alpha, vxg_theta, vxg_beta]) = .true.
        free(vxg_gx:vxg_gx + ncov - 1) = .true.
        call vx_garch_fit(d, p, free, res)
        call vx_garch_filter(res%p, d, h, z, ll)
        do j = 1, n
            sig(j) = sqrt(h(j))*exp(dot_product(res%p%gx, xx(:, j)))
        end do
    end subroutine fit_one

    subroutine fit_dcc(model, use, res)
        integer, intent(in) :: model
        logical, intent(in) :: use(:)
        type(dcc_result), intent(out) :: res
        type(dcc_params) :: p
        logical :: free(dcc_np)

        p%sgn = [1, -1]
        p%nu = 8
        p%c = [atanh(max(-0.95_dp, min(0.95_dp, corr(pack(e(1, :), use), pack(e(2, :), use))))), 0.0_dp, 0.0_dp]
        free = .false.
        free([dcc_nu, dcc_c0]) = .true.
        select case (model)
        case (1, 2)
            p%a = 0
            p%b = 0
            p%g = 0
        case (3)
            p%a = 0.03_dp
            p%b = 0.9_dp
            p%g = 0
            free([dcc_a, dcc_b]) = .true.
        case (4, 5)
            p%a = 0.03_dp
            p%b = 0.9_dp
            p%g = 0.02_dp
            free([dcc_a, dcc_b, dcc_g]) = .true.
        end select
        if (model == 2 .or. model == 5) free([dcc_c1, dcc_c2]) = .true.
        call dcc_fit(e, xc, use, p, free, res)
    end subroutine fit_dcc

    subroutine show(res, title)
        type(dcc_result), intent(in) :: res
        character(*), intent(in) :: title
        integer :: j

        write(output_unit, '(/,a,a)') trim(title), ': parameter,value,se_naive,se_robust'
        do j = 1, dcc_np
            if (res%free(j)) write(output_unit, '(a,3(",",es12.5))') trim(dcc_names(j)), res%value(j), &
                res%se_naive(j), res%se(j)
        end do
    end subroutine show

    ! correlation by regime: model (ADCC + covariates) against the sample
    ! correlation of the standardized shocks
    subroutine regimes()
        real(dp) :: r(n), ll(n), v(n), lo, hi
        logical :: ok
        integer :: a, b

        call dcc_filter(dres(5)%p, e, xc, all_days, r, ll, ok)
        write(output_unit, '(/,a)') 'correlation of SPY and VXX shocks by regime (ADCC + covariates): '// &
            'regime,days,mean model rho,sample corr of shocks'
        call row('all', all_days, r)
        call row('index curve inverted', xc(1, :) > 0, r)
        call row('index curve in contango', xc(1, :) <= 0, r)
        v = xc(2, :)
        call sort_copy(v, lo, hi)
        call row('VVIX lowest third', xc(2, :) <= lo, r)
        call row('VVIX middle third', xc(2, :) > lo .and. xc(2, :) <= hi, r)
        call row('VVIX highest third', xc(2, :) > hi, r)
        call row('SPY down 2 sd or more (that day)', rs <= -2*sgs, r)
        a = minloc(r, 1)
        b = maxloc(r, 1)
        write(output_unit, '(a,f0.3,a,a,a,f0.3,a,a)') 'model rho: most negative ', r(a), ' on ', &
            dtext(findloc(dnum, rdate(a), 1)), ', least negative ', r(b), ' on ', dtext(findloc(dnum, rdate(b), 1))
    end subroutine regimes

    subroutine row(name, mask, r)
        character(*), intent(in) :: name
        logical, intent(in) :: mask(:)
        real(dp), intent(in) :: r(:)

        if (count(mask) < 3) return
        write(output_unit, '(a,",",i0,2(",",f0.3))') name, count(mask), sum(r, mask=mask)/count(mask), &
            corr(pack(e(1, :), mask), pack(e(2, :), mask))
    end subroutine row

    ! terciles of x
    subroutine sort_copy(x, lo, hi)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(out) :: lo, hi
        real(dp) :: t
        integer :: j, l

        do j = 2, size(x)
            t = x(j)
            l = j - 1
            do while (l >= 1)
                if (x(l) <= t) exit
                x(l + 1) = x(l)
                l = l - 1
            end do
            x(l + 1) = t
        end do
        lo = x(size(x)/3)
        hi = x((2*size(x))/3)
    end subroutine sort_copy

    ! expanding-window hedging of SPY with VXX
    subroutine hedge_test()
        integer, parameter :: nh = 7, roll = 60
        character(len=*), parameter :: hname(nh) = [character(len=28) :: 'unhedged', 'OLS beta on the window', &
            '60-day rolling OLS beta', 'GARCH vols, constant corr', 'DCC', 'ADCC', 'ADCC + covariates']
        real(dp) :: hr(nh, n), beta, r(n), ll(n), v(nh), dm
        logical :: use(n), ok
        integer :: t0, t1, j, m, cnt
        type(dcc_result) :: dr

        hr = 0
        cnt = 0
        t0 = start
        do while (t0 < n)
            t1 = min(n, t0 + refit)
            use = [(j <= t0, j = 1, n)]
            call marginals(use, .false.)
            e(1, :) = zs
            e(2, :) = zv
            ! OLS on the window
            beta = cov_(rs(:t0), rv(:t0))/cov_(rv(:t0), rv(:t0))
            do j = t0 + 1, t1
                hr(1, j) = rs(j)
                hr(2, j) = rs(j) - beta*rv(j)
                hr(3, j) = rs(j) - cov_(rs(j - roll:j - 1), rv(j - roll:j - 1))/cov_(rv(j - roll:j - 1), &
                    rv(j - roll:j - 1))*rv(j)
            end do
            do m = 1, 4
                select case (m)
                case (1)
                    call fit_dcc(1, use, dr)
                case (2)
                    call fit_dcc(3, use, dr)
                case (3)
                    call fit_dcc(4, use, dr)
                case (4)
                    call fit_dcc(5, use, dr)
                end select
                call dcc_filter(dr%p, e, xc, use, r, ll, ok)
                do j = t0 + 1, t1
                    hr(3 + m, j) = rs(j) - r(j)*sgs(j)/sgv(j)*rv(j)
                end do
            end do
            cnt = cnt + 1
            t0 = t1
        end do
        m = n - start
        write(output_unit, '(/,a,i0,a,a,a,i0,a)') 'hedging SPY with VXX out of sample: ', m, ' days from ', &
            dtext(findloc(dnum, rdate(start + 1), 1)), ', ', cnt, ' refits'
        write(output_unit, '(a)') 'hedge,annualized vol of hedged SPY,variance reduction vs unhedged,'// &
            'DM statistic vs rolling beta (> 0: better than rolling)'
        do j = 1, nh
            v(j) = sum(hr(j, start + 1:)**2)/m
        end do
        do j = 1, nh
            dm = dm_stat(hr(3, start + 1:)**2 - hr(j, start + 1:)**2)
            write(output_unit, '(a,",",f0.4,",",f0.3,",",f0.2)') trim(hname(j)), sqrt(252*v(j)), 1 - v(j)/v(1), dm
        end do
    end subroutine hedge_test

    ! mean of d over its Newey-West (10 lags) standard error
    real(dp) function dm_stat(d) result(s)
        real(dp), intent(in) :: d(:)
        real(dp) :: m, g0, gl, w
        integer :: l, nn

        nn = size(d)
        m = sum(d)/nn
        g0 = sum((d - m)**2)/nn
        w = g0
        do l = 1, 10
            gl = sum((d(l + 1:) - m)*(d(:nn - l) - m))/nn
            w = w + 2*(1 - l/11.0_dp)*gl
        end do
        if (w <= 0) then
            s = 0
        else
            s = m/sqrt(w/nn)
        end if
    end function dm_stat

    pure real(dp) function cov_(x, y) result(c)
        real(dp), intent(in) :: x(:), y(:)

        c = sum((x - sum(x)/size(x))*(y - sum(y)/size(y)))/size(x)
    end function cov_

    pure real(dp) function corr(x, y) result(c)
        real(dp), intent(in) :: x(:), y(:)

        c = cov_(x, y)/sqrt(cov_(x, x)*cov_(y, y))
    end function corr

    subroutine make_returns()
        integer, allocatable :: iv(:)
        integer :: j, first

        iv = pack([(j, j = 1, size(dnum))], vxx > 0 .and. spy > 0)
        first = 2
        do while (first <= size(iv))
            if (vxx(iv(first)) /= vxx(iv(first - 1))) exit
            first = first + 1
        end do
        n = size(iv) - first + 1
        allocate(rdate(n), one(n), rs(n), rv(n), xs(1, n), xv(3, n), xc(2, n), tau(n))
        one = 1
        tau = 30
        do j = 1, n
            associate(a => iv(first + j - 2), b => iv(first + j - 1))
                rdate(j) = dnum(a)
                rs(j) = log(spy(b)/spy(a))
                rv(j) = log(vxx(b)/vxx(a))
                xs(1, j) = log(vix(a)/20)
                xv(:, j) = [log(vvix(a)/100), log(vix(a)/20), log(vix(a)/vix3m(a))]
                xc(:, j) = [log(vix(a)/vix3m(a)), log(vvix(a)/100)]
            end associate
        end do
    end subroutine make_returns

    subroutine read_indices(file)
        character(*), intent(in) :: file
        character(len=4096) :: line
        character(len=64) :: f(32)
        integer :: u, io, nf, j, cap, m, ix(6)
        character(len=5), parameter :: want(6) = [character(len=5) :: 'Date', 'VXX', 'VIX', 'VIX3M', 'VVIX', 'SPY']
        real(dp) :: lastv(6), v

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the indices file'
        read(u, '(a)') line
        call split(line, f, nf)
        do j = 1, 6
            ix(j) = 0
            do m = 1, nf
                if (trim(f(m)) == trim(want(j))) ix(j) = m
            end do
            if (ix(j) == 0) error stop 'indices file needs Date, SPY, VXX, VIX, VIX3M and VVIX columns'
        end do
        cap = 16384
        allocate(dtext(cap), dnum(cap), vxx(cap), vix(cap), vix3m(cap), vvix(cap), spy(cap))
        lastv = 0
        m = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, f, nf)
            m = m + 1
            if (m > cap) error stop 'too many rows'
            dtext(m) = f(ix(1))(1:10)
            dnum(m) = iso_day(dtext(m))
            vxx(m) = 0
            spy(m) = 0
            do j = 2, 6
                if (len_trim(f(ix(j))) > 0) then
                    read(f(ix(j)), *) v
                    lastv(j) = v
                    if (j == 2) vxx(m) = v
                    if (j == 6) spy(m) = v
                end if
            end do
            vix(m) = lastv(3)
            vix3m(m) = lastv(4)
            vvix(m) = lastv(5)
        end do
        close(u)
        dtext = dtext(:m)
        dnum = dnum(:m)
        vxx = vxx(:m)
        vix = vix(:m)
        vix3m = vix3m(:m)
        vvix = vvix(:m)
        spy = spy(:m)
    end subroutine read_indices

    subroutine split(line, f, nf)
        character(*), intent(in) :: line
        character(len=64), intent(out) :: f(:)
        integer, intent(out) :: nf
        integer :: a, b

        nf = 0
        a = 1
        f = ''
        do
            b = index(line(a:), ',')
            nf = nf + 1
            if (b == 0) then
                f(nf) = adjustl(line(a:len_trim(line)))
                exit
            end if
            f(nf) = adjustl(line(a:a + b - 2))
            a = a + b
            if (nf == size(f)) exit
        end do
    end subroutine split
end program spy_vxx_dcc

! Fit the 'maximal' convenience-yield model of Casassus and Collin-Dufresne
! (qf_ccd) to weekly futures prices and Treasury yields, with the nested
! models and likelihood-ratio tests.
!
! usage: commodity_ccd panel.txt [--rates data/treasury_cmt.csv]
!            [--start YYYY-MM-DD] [--end YYYY-MM-DD] [--months 1,3,6,12,18]
!            [--models full,const,noalpha,s97] [--max-iter N]
!
! panel.txt is a daily futures_panel.py file with many tenors (the *_cy
! panels). Weekly data: the day of each week closest to Wednesday. Series
! m = 1 is the nearest contract; series m > 1 is the contract whose time to
! expiry is closest to (m - 0.5)/12 years, within 1.5 months (the paper's
! F3, F6, F12 and F18 average 2.5, 5.5, 11.5 and 17.5 months), and no
! contract is used twice on a date. Yields: the
! 3-month, 6-month, 1-year and 5-year constant-maturity rates of the same
! day (or up to 5 days earlier), converted to continuous compounding as
! 2 ln(1 + y/2).
! Models: full (all 20 parameters), const (constant risk premia,
! lam1 = 0), noalpha (alx = alr = 0, so delta does not depend on X or r),
! s97 (both: Schwartz 1997 model 3 with a Vasicek rate).
program commodity_ccd
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_dates, only: iso_day
    use qf_ccd
    implicit none

    character(len=512) :: arg, panel_path, rates_path, models
    character(len=10) :: first, last
    real(dp), allocatable :: months(:), ymat(:), starts(:, :), pfull(:), lls(:)
    integer :: nargs, k, max_iter, nmod, im, np, nser
    type(s97_panel) :: pn
    type(ccd_data) :: dat
    type(ccd_result), allocatable :: res(:)
    character(len=8), allocatable :: mnames(:)
    logical :: ok
    logical, allocatable :: free(:)
    real(dp) :: xbar, rbar

    nargs = command_argument_count()
    panel_path = ''
    rates_path = 'data/treasury_cmt.csv'
    first = '0000-00-00'
    last = '9999-99-99'
    months = [1.0_dp, 3.0_dp, 6.0_dp, 12.0_dp, 18.0_dp]
    models = 'full,const,noalpha,s97'
    max_iter = 3000
    k = 1
    do while (k <= nargs)
        call get_command_argument(k, arg)
        select case (trim(arg))
        case ('--rates')
            k = k + 1
            call get_command_argument(k, rates_path)
        case ('--start')
            k = k + 1
            call get_command_argument(k, first)
        case ('--end')
            k = k + 1
            call get_command_argument(k, last)
        case ('--months')
            k = k + 1
            call get_command_argument(k, arg)
            months = parse_list(trim(arg))
        case ('--models')
            k = k + 1
            call get_command_argument(k, models)
        case ('--max-iter')
            k = k + 1
            call get_command_argument(k, arg)
            read(arg, *) max_iter
        case default
            if (arg(1:2) == '--') then
                write(error_unit, '(a)') 'unknown option '//trim(arg)
                stop 1
            end if
            panel_path = arg
        end select
        k = k + 1
    end do
    if (len_trim(panel_path) == 0) then
        write(error_unit, '(a)') 'usage: commodity_ccd panel.txt [--rates F] [--start D] [--end D] '// &
            '[--months 1,3,6,12,18] [--models full,const,noalpha,s97] [--max-iter N]'
        stop 1
    end if
    call s97_read_panel(trim(panel_path), pn, ok, first, last)
    if (.not. ok) then
        write(error_unit, '(a)') 'cannot read '//trim(panel_path)
        stop 1
    end if
    ymat = [0.25_dp, 0.5_dp, 1.0_dp, 5.0_dp]
    call build_data(pn, months, trim(rates_path), ymat, dat)
    nser = dat%nf + dat%ny
    np = ccd_ncore + nser

    write(output_unit, '(a)') 'Maximal convenience-yield model (Casassus and Collin-Dufresne), '//trim(panel_path)
    write(output_unit, '(a,i0,a,a,a,a)') 'weekly dates: ', dat%n, '  ', dat%date(1), ' to ', dat%date(dat%n)
    call describe_data(dat, months)

    xbar = mean_valid(dat%lf(:, 1))
    rbar = mean_valid(dat%y(:, 1))
    mnames = split_names(trim(models))
    nmod = size(mnames)
    allocate(res(nmod), lls(nmod))
    allocate(pfull(0))
    do im = 1, nmod
        allocate(free(np))
        free = .true.
        select case (trim(mnames(im)))
        case ('const')
            free(ccd_lrr:ccd_lxx) = .false.
        case ('noalpha')
            free([ccd_alr, ccd_alx]) = .false.
        case ('s97')
            free([ccd_alr, ccd_alx]) = .false.
            free(ccd_lrr:ccd_lxx) = .false.
        case ('full')
        case default
            write(error_unit, '(a)') 'unknown model '//trim(mnames(im))
            stop 1
        end select
        starts = make_starts(trim(mnames(im)), np, dat%nf, xbar, rbar, pfull)
        call ccd_fit(dat, starts, free, res(im), max_iter)
        if (trim(mnames(im)) == 'full') pfull = res(im)%p
        lls(im) = res(im)%loglik
        write(output_unit, '(a,a8,a,f14.2,a,i0,a,i0,a,l1)') 'fitted ', mnames(im), ' loglik ', res(im)%loglik, &
            '  free ', count(free), '  iterations ', res(im)%iterations, '  converged ', res(im)%converged
        flush(output_unit)
        deallocate(free)
    end do
    call repair_nesting(dat, res, mnames, max_iter)

    call report(dat, res, mnames)

contains

    ! A model nested in another (its free set a subset of the other's) cannot
    ! have a higher maximum. When one does, the larger fit stopped at a local
    ! optimum: refit it from the nested estimate, until no such pair is left.
    subroutine repair_nesting(dat, res, mnames, max_iter)
        type(ccd_data), intent(in) :: dat
        type(ccd_result), intent(inout) :: res(:)
        character(len=8), intent(in) :: mnames(:)
        integer, intent(in) :: max_iter
        type(ccd_result) :: trial
        real(dp), allocatable :: st(:, :)
        integer :: pass, a, b
        logical :: changed

        do pass = 1, 4
            changed = .false.
            do b = 1, size(res)
                do a = 1, size(res)
                    if (a == b) cycle
                    if (any(res(a)%free .and. .not. res(b)%free)) cycle
                    if (res(a)%loglik <= res(b)%loglik + 0.01_dp) cycle
                    allocate(st(size(res(b)%p), 1))
                    st(:, 1) = res(a)%p
                    call ccd_fit(dat, st, res(b)%free, trial, max_iter)
                    deallocate(st)
                    write(output_unit, '(a,a8,a,a8,a,f14.2,a,f14.2,a,i0,a,l1)') 'refit   ', mnames(b), ' from ', &
                        mnames(a), ' loglik ', res(b)%loglik, ' ->', trial%loglik, '  iterations ', trial%iterations, &
                        '  converged ', trial%converged
                    flush(output_unit)
                    if (trial%loglik > res(b)%loglik) then
                        res(b) = trial
                        changed = .true.
                    end if
                end do
            end do
            if (.not. changed) exit
        end do
    end subroutine repair_nesting

    subroutine build_data(pn, months, rates_path, ymat, dat)
        type(s97_panel), intent(in) :: pn
        real(dp), intent(in) :: months(:), ymat(:)
        character(len=*), intent(in) :: rates_path
        type(ccd_data), intent(out) :: dat
        integer, allocatable :: pick(:), rday(:), used(:)
        real(dp), allocatable :: rv(:, :)
        integer :: i, j, kk, n, wk, wk_prev, best, d0, dow, jbest, nr
        real(dp) :: target, dist, bestd

        ! weekly sample: day of each week (Monday-based) closest to Wednesday
        d0 = iso_day('2026-12-28')                        ! a Monday
        allocate(pick(0))
        wk_prev = -huge(1)
        best = 0
        do i = 1, pn%n
            wk = floor(real(iso_day(pn%date(i)) - d0, dp)/7)
            if (wk /= wk_prev) then
                if (best > 0) pick = [pick, best]
                best = i
                wk_prev = wk
            else
                dow = modulo(iso_day(pn%date(i)) - d0, 7)
                if (abs(dow - 2) < abs(modulo(iso_day(pn%date(best)) - d0, 7) - 2)) best = i
            end if
        end do
        if (best > 0) pick = [pick, best]
        call read_rates(rates_path, rday, rv, nr)
        n = size(pick)
        dat%n = n
        dat%nf = size(months)
        dat%ny = size(ymat)
        dat%ymat = ymat
        allocate(dat%date(n), dat%t(n), dat%tau(n, dat%nf), dat%lf(n, dat%nf), dat%y(n, dat%ny), used(dat%nf))
        dat%tau = ieee_value(0.0_dp, ieee_quiet_nan)
        dat%lf = ieee_value(0.0_dp, ieee_quiet_nan)
        dat%y = ieee_value(0.0_dp, ieee_quiet_nan)
        do i = 1, n
            kk = pick(i)
            dat%date(i) = pn%date(kk)
            dat%t(i) = pn%t(kk)
            do j = 1, dat%nf
                jbest = 0
                if (months(j) <= 1) then
                    do jbest = 1, pn%m
                        if (.not. ieee_is_nan(pn%y(kk, jbest)) .and. pn%tau(kk, jbest) > 0) exit
                    end do
                    if (jbest > pn%m) jbest = 0
                else
                    target = (months(j) - 0.5_dp)/12
                    bestd = 1.5_dp/12
                    do kk = 1, pn%m
                        if (ieee_is_nan(pn%y(pick(i), kk))) cycle
                        if (any(used(1:j - 1) == kk)) cycle
                        dist = abs(pn%tau(pick(i), kk) - target)
                        if (dist <= bestd) then
                            bestd = dist
                            jbest = kk
                        end if
                    end do
                    kk = pick(i)
                end if
                used(j) = jbest
                if (jbest > 0) then
                    dat%tau(i, j) = pn%tau(kk, jbest)
                    dat%lf(i, j) = pn%y(kk, jbest)
                end if
            end do
            ! yields of the same day or up to 5 days earlier
            j = locate(rday, iso_day(dat%date(i)))
            if (j > 0) then
                if (iso_day(dat%date(i)) - rday(j) <= 5) dat%y(i, :) = rv(j, :)
            end if
        end do
    end subroutine build_data

    ! last index with rday <= d (rday ascending), 0 if none
    pure integer function locate(rday, d) result(j)
        integer, intent(in) :: rday(:), d
        integer :: lo, hi, mid

        j = 0
        lo = 1
        hi = size(rday)
        do while (lo <= hi)
            mid = (lo + hi)/2
            if (rday(mid) <= d) then
                j = mid
                lo = mid + 1
            else
                hi = mid - 1
            end if
        end do
    end function locate

    subroutine read_rates(path, rday, rv, nr)
        character(len=*), intent(in) :: path
        integer, allocatable, intent(out) :: rday(:)
        real(dp), allocatable, intent(out) :: rv(:, :)
        integer, intent(out) :: nr
        character(len=256) :: line
        integer :: u, io, cap, i
        real(dp) :: v(4)
        integer, allocatable :: tmpd(:)
        real(dp), allocatable :: tmpv(:, :)

        open(newunit=u, file=path, status='old', action='read', iostat=io)
        if (io /= 0) then
            write(error_unit, '(a)') 'cannot read '//path
            stop 1
        end if
        cap = 16384
        allocate(rday(cap), rv(cap, 4))
        nr = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            if (line(1:1) == '#' .or. line(1:4) == 'date') cycle
            do i = 1, len_trim(line)
                if (line(i:i) == ',') line(i:i) = ' '
            end do
            read(line(11:), *, iostat=io) v
            if (io /= 0) cycle
            nr = nr + 1
            if (nr > cap) then
                tmpd = rday
                tmpv = rv
                deallocate(rday, rv)
                allocate(rday(2*cap), rv(2*cap, 4))
                rday(1:cap) = tmpd
                rv(1:cap, :) = tmpv
                cap = 2*cap
            end if
            rday(nr) = iso_day(line(1:10))
            rv(nr, :) = 2*log(1 + v/200)
        end do
        close(u)
        rday = rday(1:nr)
        rv = rv(1:nr, :)
    end subroutine read_rates

    subroutine describe_data(dat, months)
        type(ccd_data), intent(in) :: dat
        real(dp), intent(in) :: months(:)
        integer :: j

        write(output_unit, '(a)') 'series      obs   mean tau (yr)   mean ln F / yield'
        do j = 1, dat%nf
            write(output_unit, '(a,i0,4x,i6,f12.3,f16.4)') 'F', nint(months(j)), &
                count(.not. ieee_is_nan(dat%lf(:, j))), mean_valid(dat%tau(:, j)), mean_valid(dat%lf(:, j))
        end do
        do j = 1, dat%ny
            write(output_unit, '(a,f5.2,a,i6,12x,f16.4)') 'y', dat%ymat(j), 'y', &
                count(.not. ieee_is_nan(dat%y(:, j))), mean_valid(dat%y(:, j))
        end do
    end subroutine describe_data

    real(dp) function mean_valid(x)
        real(dp), intent(in) :: x(:)
        mean_valid = sum(x, mask=.not. ieee_is_nan(x))/max(count(.not. ieee_is_nan(x)), 1)
    end function mean_valid

    function make_starts(model, np, nf, xbar, rbar, pfull) result(s)
        character(len=*), intent(in) :: model
        integer, intent(in) :: np, nf
        real(dp), intent(in) :: xbar, rbar, pfull(:)
        real(dp), allocatable :: s(:, :)
        real(dp) :: alx0(3), p(np)
        integer :: k, ns
        logical :: restricted_alpha, restricted_lam

        restricted_alpha = model == 'noalpha' .or. model == 's97'
        restricted_lam = model == 'const' .or. model == 's97'
        alx0 = [0.3_dp, 1.0_dp, 2.0_dp]
        ns = merge(1, 3, restricted_alpha)
        if (size(pfull) > 0) ns = ns + 1
        allocate(s(np, ns))
        do k = 1, merge(1, 3, restricted_alpha)
            p = 0
            p(ccd_kr) = 0.3_dp
            p(ccd_thr) = rbar
            p(ccd_sr) = 0.012_dp
            p(ccd_kd) = 1.0_dp
            p(ccd_sd) = 0.3_dp
            p(ccd_sx) = 0.3_dp
            p(ccd_rho1) = 0.5_dp
            p(ccd_alx) = merge(0.0_dp, alx0(k), restricted_alpha)
            p(ccd_thd) = 0.03_dp - p(ccd_alx)*xbar
            p(ccd_ncore + 1:ccd_ncore + nf) = 0.01_dp
            p(ccd_ncore + nf + 1:) = 0.002_dp
            s(:, k) = p
        end do
        if (size(pfull) > 0) then
            p = pfull
            if (restricted_alpha) then
                p(ccd_thd) = p(ccd_thd) + p(ccd_alx)*xbar + p(ccd_alr)*rbar
                p(ccd_alx) = 0
                p(ccd_alr) = 0
            end if
            if (restricted_lam) p(ccd_lrr:ccd_lxx) = 0
            s(:, ns) = p
        end if
    end function make_starts

    subroutine report(dat, res, mnames)
        type(ccd_data), intent(in) :: dat
        type(ccd_result), intent(in) :: res(:)
        character(len=8), intent(in) :: mnames(:)
        integer :: im, i, j, ifull, nfree_full
        real(dp) :: ll(dat%n), st(3, dat%n), pe(dat%nf + dat%ny, dat%n), dl(dat%n), kk(3, 3), a(3), mu(3), lr
        real(dp), allocatable :: p(:)
        logical :: ok
        character(len=8) :: nm

        ifull = 0
        do im = 1, size(res)
            if (trim(mnames(im)) == 'full') ifull = im
        end do
        write(output_unit, '(a)')
        write(output_unit, '(a)', advance='no') 'parameter '
        do im = 1, size(res)
            write(output_unit, '(a24)', advance='no') trim(mnames(im))//' (se)'
        end do
        write(output_unit, '(a)')
        do i = 1, size(res(1)%p)
            if (i <= ccd_ncore) then
                nm = ccd_core_names(i)
            else if (i <= ccd_ncore + dat%nf) then
                write(nm, '(a,i0)') 'meF', i - ccd_ncore
            else
                write(nm, '(a,i0)') 'meY', i - ccd_ncore - dat%nf
            end if
            write(output_unit, '(a10)', advance='no') nm
            do im = 1, size(res)
                if (res(im)%free(i)) then
                    write(output_unit, '(f12.4," (",f8.4,")")', advance='no') res(im)%p(i), res(im)%se(i)
                else
                    write(output_unit, '(f12.4,a10)', advance='no') res(im)%p(i), '     fixed'
                end if
            end do
            write(output_unit, '(a)')
        end do
        write(output_unit, '(a10)', advance='no') 'loglik'
        do im = 1, size(res)
            write(output_unit, '(f22.2,2x)', advance='no') res(im)%loglik
        end do
        write(output_unit, '(a)')
        if (ifull > 0) then
            nfree_full = count(res(ifull)%free)
            write(output_unit, '(a)')
            write(output_unit, '(a)') 'likelihood-ratio tests against full (df, LR, chi2 1% point for df 2 / 5 / 7: '// &
                '9.21 / 15.09 / 18.48)'
            do im = 1, size(res)
                if (im == ifull) cycle
                lr = 2*(res(ifull)%loglik - res(im)%loglik)
                write(output_unit, '(2x,a8,i4,f12.1)') mnames(im), nfree_full - count(res(im)%free), lr
            end do
        end if

        do im = 1, size(res)
            p = res(im)%p
            call ccd_filter(p, dat, ll, ok, state=st, perr=pe)
            dl = st(2, :) + p(ccd_alr)*st(1, :) + p(ccd_alx)*st(3, :)
            write(output_unit, '(a)')
            write(output_unit, '(a)') trim(mnames(im))//':'
            write(output_unit, '(a,f8.3,a,f8.3,a,f8.3,a,f8.3)') '  filtered delta: mean ', sum(dl(2:))/(dat%n - 1), &
                '  sd ', sqrt(sum((dl(2:) - sum(dl(2:))/(dat%n - 1))**2)/(dat%n - 2)), '  min ', minval(dl), &
                '  max ', maxval(dl)
            write(output_unit, '(a)', advance='no') '  pricing RMSE (F series, then yields, x100): '
            do j = 1, dat%nf + dat%ny
                write(output_unit, '(f7.3)', advance='no') 100*sqrt(sum(pe(j, 2:)**2, mask=.not. ieee_is_nan(pe(j, 2:))) &
                    /max(count(.not. ieee_is_nan(pe(j, 2:))), 1))
            end do
            write(output_unit, '(a)')
            ! mean reversion under Q and P, long-run P means
            kk = 0
            kk(1, 1) = p(ccd_kr) - p(ccd_lrr)
            kk(2, 2) = p(ccd_kd) - p(ccd_ldd)
            kk(3, :) = [-(1 - p(ccd_alr)) - p(ccd_lxr), 1 - p(ccd_lxd), p(ccd_alx) - p(ccd_lxx)]
            a = [p(ccd_kr)*p(ccd_thr), p(ccd_kd)*p(ccd_thd), -0.5_dp*p(ccd_sx)**2] + p(ccd_lam0:ccd_lam0 + 2)
            write(output_unit, '(a,f8.3,a,f8.3,a,a,a)') '  spot mean reversion: kX_Q = alx = ', p(ccd_alx), &
                '  kX_P = alx - lxx = ', kk(3, 3), '   half-lives (yr): ', trim(half(p(ccd_alx))), ' / '// &
                trim(half(kk(3, 3)))
            write(output_unit, '(a,f8.3,a,f8.3,a,f8.3,a,f8.3)') '  kr_Q ', p(ccd_kr), '  kr_P ', kk(1, 1), &
                '  kd_Q ', p(ccd_kd), '  kd_P ', kk(2, 2)
            write(output_unit, '(a,2f8.3,a)') '  risk-neutral speeds of the (delta^, X) block, sorted: ', &
                min(p(ccd_kd), p(ccd_alx)), max(p(ccd_kd), p(ccd_alx)), &
                '  (kd and alx can trade places: only the pair is identified from prices)'
            if (kk(1, 1) > 0 .and. kk(2, 2) > 0 .and. abs(kk(3, 3)) > 1.0e-6_dp) then
                mu(1) = a(1)/kk(1, 1)
                mu(2) = a(2)/kk(2, 2)
                mu(3) = (a(3) - kk(3, 1)*mu(1) - kk(3, 2)*mu(2))/kk(3, 3)
                if (kk(3, 3) > 0) then
                    write(output_unit, '(a,f8.4,a,f8.4,a,f10.3)') '  long-run P means: r ', mu(1), '  delta ', &
                        mu(2) + p(ccd_alr)*mu(1) + p(ccd_alx)*mu(3), '  exp(E X) ', exp(mu(3))
                end if
            end if
        end do
    end subroutine report

    function half(k) result(s)
        real(dp), intent(in) :: k
        character(len=12) :: s

        if (k > 1.0e-6_dp) then
            write(s, '(f8.2)') log(2.0_dp)/k
        else
            s = 'none'
        end if
    end function half

    function parse_list(s) result(v)
        character(len=*), intent(in) :: s
        real(dp), allocatable :: v(:)
        integer :: a, b
        real(dp) :: x

        allocate(v(0))
        a = 1
        do while (a <= len(s))
            b = index(s(a:), ',')
            if (b == 0) then
                b = len(s) + 1
            else
                b = a + b - 1
            end if
            read(s(a:b - 1), *) x
            v = [v, x]
            a = b + 1
        end do
    end function parse_list

    function split_names(s) result(v)
        character(len=*), intent(in) :: s
        character(len=8), allocatable :: v(:)
        integer :: a, b

        allocate(v(0))
        a = 1
        do while (a <= len(s))
            b = index(s(a:), ',')
            if (b == 0) then
                b = len(s) + 1
            else
                b = a + b - 1
            end if
            v = [character(len=8) :: v, s(a:b - 1)]
            a = b + 1
        end do
    end function split_names

end program commodity_ccd

! Fit the multi-commodity feedback affine model of Casassus, Liu and Tang
! (2013; qf_mcfa) to two futures panels, with the correlated CCD and
! Gibson-Schwartz models it nests and likelihood-ratio tests (their Tables
! 1 and 2), and the correlation term structure of futures returns.
!
! usage: commodity_mcfa A.txt B.txt [--splice-a FILE DATE] [--splice-b FILE DATE]
!            [--start D] [--end D] [--months-a 1,5,9,13,17] [--months-b ...]
!            [--seasonal-a] [--seasonal-b] [--rate R] [--models gs,ccd,mcfa]
!            [--max-iter N]
!
! A.txt and B.txt are daily futures_panel.py panels (the *_cy panels).
! --splice-b FILE DATE takes commodity B's rows from FILE from DATE on (for
! example unleaded gasoline, HU, until 2006 and RBOB, XB, after). Weekly
! data: on the dates both panels have, the day of each week closest to
! Wednesday. Series m = 1 is the nearest contract; m > 1 the contract with
! time to expiry closest to (m - 0.5)/12 years, within 1.5 months, none used
! twice on a date. --months-b defaults to --months-a. --seasonal-a/b give
! that commodity's eta an annual cosine and sine (their eq. 20, L = 1).
! The constant rate defaults to the mean of panel A's rate column over the
! sample (the paper uses 4%).
program commodity_mcfa
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_dates, only: iso_day
    use qf_mcfa
    implicit none

    character(len=512) :: arg, path(2), spath(2), models
    character(len=10) :: first, last, sdate(2)
    real(dp), allocatable :: months(:, :), mlist(:)
    real(dp) :: rate, dbar0(2)
    integer :: nargs, k, max_iter, nmod, im, c
    logical :: seasonal(2), have_mb, rate_given
    type(s97_panel) :: pn(2)
    type(mcfa_data) :: dat
    type(mcfa_result), allocatable :: res(:)
    character(len=8), allocatable :: mnames(:)
    real(dp), allocatable :: mcol(:, :)
    integer, allocatable :: mcount(:)

    nargs = command_argument_count()
    path = ''
    spath = ''
    sdate = ''
    first = '0000-00-00'
    last = '9999-99-99'
    models = 'gs,ccd,mcfa'
    max_iter = 3000
    seasonal = .false.
    have_mb = .false.
    rate_given = .false.
    allocate(mcol(18, 2), mcount(2))
    mcount = 5
    mcol(1:5, 1) = [1.0_dp, 5.0_dp, 9.0_dp, 13.0_dp, 17.0_dp]
    k = 1
    c = 0
    do while (k <= nargs)
        call get_command_argument(k, arg)
        select case (trim(arg))
        case ('--splice-a', '--splice-b')
            im = merge(1, 2, trim(arg) == '--splice-a')
            call get_command_argument(k + 1, spath(im))
            call get_command_argument(k + 2, sdate(im))
            k = k + 2
        case ('--start')
            k = k + 1
            call get_command_argument(k, first)
        case ('--end')
            k = k + 1
            call get_command_argument(k, last)
        case ('--months-a', '--months-b')
            im = merge(1, 2, trim(arg) == '--months-a')
            if (im == 2) have_mb = .true.
            k = k + 1
            call get_command_argument(k, arg)
            mlist = parse_list(trim(arg))
            mcount(im) = size(mlist)
            mcol(1:size(mlist), im) = mlist
        case ('--seasonal-a')
            seasonal(1) = .true.
        case ('--seasonal-b')
            seasonal(2) = .true.
        case ('--rate')
            k = k + 1
            call get_command_argument(k, arg)
            read(arg, *) rate
            rate_given = .true.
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
            c = c + 1
            if (c <= 2) path(c) = arg
        end select
        k = k + 1
    end do
    if (c /= 2) then
        write(error_unit, '(a)') 'usage: commodity_mcfa A.txt B.txt [--splice-a F D] [--splice-b F D] [--start D] '// &
            '[--end D] [--months-a 1,5,9,13,17] [--months-b ...] [--seasonal-a] [--seasonal-b] [--rate R] '// &
            '[--models gs,ccd,mcfa] [--max-iter N]'
        stop 1
    end if
    if (.not. have_mb) then
        mcount(2) = mcount(1)
        mcol(:, 2) = mcol(:, 1)
    end if
    allocate(months(maxval(mcount), 2))
    months = 0
    do c = 1, 2
        months(1:mcount(c), c) = mcol(1:mcount(c), c)
        call read_spliced(trim(path(c)), trim(spath(c)), sdate(c), first, last, pn(c))
    end do
    call build_data(pn, months, mcount, dat, dbar0)
    if (.not. rate_given) then
        rate = mean_valid(pn(1)%r)
        if (ieee_is_nan(rate) .or. rate == 0) rate = 0.04_dp
    end if
    dat%r = rate

    write(output_unit, '(a)') 'Multi-commodity feedback affine model (Casassus, Liu and Tang 2013)'
    write(output_unit, '(a)') '  A (commodity 1): '//trim(path(1))//merge(' + '//trim(spath(1))//' from '//sdate(1), &
        repeat(' ', 540), len_trim(spath(1)) > 0)
    write(output_unit, '(a)') '  B (commodity 2): '//trim(path(2))//merge(' + '//trim(spath(2))//' from '//sdate(2), &
        repeat(' ', 540), len_trim(spath(2)) > 0)
    write(output_unit, '(a,i0,a,a,a,a,a,f7.4,a,2l2)') 'weekly dates: ', dat%n, '  ', dat%date(1), ' to ', &
        dat%date(dat%n), '   rate ', dat%r, '   seasonal A/B', seasonal
    call describe_data(dat, months, mcount)

    mnames = split_names(trim(models))
    nmod = size(mnames)
    allocate(res(nmod))
    call fit_all()
    call report()

contains

    subroutine fit_all()
        logical :: free(mc_np)
        real(dp), allocatable :: st(:, :)
        real(dp) :: p(mc_np)
        integer :: i, j, ig, ic

        ig = 0
        ic = 0
        ! fit in nesting order: gs, then ccd, then mcfa
        do j = 1, 3
            do im = 1, nmod
                if (trim(mnames(im)) /= trim(merge('gs  ', merge('ccd ', 'mcfa', j == 2), j == 1))) cycle
                free = model_free(trim(mnames(im)))
                select case (j)
                case (1)
                    st = gs_starts()
                    ig = im
                case (2)
                    if (ig > 0) then
                        st = ccd_starts(res(ig)%p)
                    else
                        st = ccd_starts(gs_starts_one())
                    end if
                    ic = im
                case (3)
                    if (ic > 0) then
                        st = mcfa_starts(res(ic)%p)
                    else if (ig > 0) then
                        st = mcfa_starts(res(ig)%p)
                    else
                        st = mcfa_starts(gs_starts_one())
                    end if
                end select
                do i = 1, size(st, 2)
                    p = st(:, i)
                    if (.not. seasonal(1)) p(mc_sc1:mc_ss1) = 0
                    if (.not. seasonal(2)) p(mc_sc2:mc_ss2) = 0
                    st(:, i) = p
                end do
                call mcfa_fit(dat, st, free, res(im), max_iter)
                write(output_unit, '(a,a8,a,f14.2,a,i0,a,i0,a,l1)') 'fitted ', mnames(im), ' loglik ', &
                    res(im)%loglik, '  free ', count(free), '  iterations ', res(im)%iterations, '  converged ', &
                    res(im)%converged
                flush(output_unit)
            end do
        end do
        call repair_nesting()
    end subroutine fit_all

    function model_free(name) result(free)
        character(len=*), intent(in) :: name
        logical :: free(mc_np)

        free = .true.
        if (.not. seasonal(1)) free(mc_sc1:mc_ss1) = .false.
        if (.not. seasonal(2)) free(mc_sc2:mc_ss2) = .false.
        select case (name)
        case ('ccd')
            free([mc_b12q, mc_b21q, mc_b12p, mc_b21p, mc_a12, mc_a21]) = .false.
        case ('gs')
            free(mc_b11q:mc_b22q) = .false.
            free(mc_b11p:mc_b22p) = .false.
            free([mc_a12, mc_a21]) = .false.
        case ('mcfa')
        case default
            write(error_unit, '(a)') 'unknown model '//name
            stop 1
        end select
    end function model_free

    ! A model nested in another (free set a subset) cannot have a higher
    ! maximum: refit the larger from the nested estimate when it does.
    subroutine repair_nesting()
        type(mcfa_result) :: trial
        integer :: pass, a, b
        logical :: changed

        do pass = 1, 4
            changed = .false.
            do b = 1, nmod
                do a = 1, nmod
                    if (a == b) cycle
                    if (any(res(a)%free .and. .not. res(b)%free)) cycle
                    if (res(a)%loglik <= res(b)%loglik + 0.01_dp) cycle
                    call mcfa_fit(dat, reshape(res(a)%p, [mc_np, 1]), res(b)%free, trial, max_iter)
                    write(output_unit, '(a,a8,a,a8,a,f14.2,a,f14.2)') 'refit   ', mnames(b), ' from ', mnames(a), &
                        ' loglik ', res(b)%loglik, ' ->', trial%loglik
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

    function gs_starts_one() result(p)
        real(dp) :: p(mc_np)

        p = 0
        p(mc_k1) = 1.0_dp
        p(mc_k2) = 1.0_dp
        p(mc_s1:mc_s1 + 3) = [0.35_dp, 0.35_dp, 0.3_dp, 0.3_dp]
        p(mc_rho12:mc_rho34) = [0.8_dp, 0.6_dp, 0.4_dp, 0.4_dp, 0.6_dp, 0.6_dp]
        if (.not. mcfa_valid_corr(p)) p(mc_rho12:mc_rho34) = [0.7_dp, 0.3_dp, 0.3_dp, 0.3_dp, 0.3_dp, 0.3_dp]
        p(mc_e) = 0.01_dp
        call mcfa_set_means(p, dat%xbar, dbar0, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp])
    end function gs_starts_one

    function gs_starts() result(st)
        real(dp), allocatable :: st(:, :)
        real(dp) :: p(mc_np)

        allocate(st(mc_np, 2))
        p = gs_starts_one()
        st(:, 1) = p
        p(mc_k1:mc_k2) = [0.4_dp, 0.4_dp]
        call mcfa_set_means(p, dat%xbar, dbar0, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp])
        st(:, 2) = p
    end function gs_starts

    ! from a fit: own-price feedbacks 0, -0.3 and -1 (same under P), mean
    ! curve kept
    function ccd_starts(p0) result(st)
        real(dp), intent(in) :: p0(mc_np)
        real(dp), allocatable :: st(:, :)
        real(dp) :: p(mc_np), db(2), ed(2), md(2), bvals(3)
        integer :: i

        bvals = [0.0_dp, -0.3_dp, -1.0_dp]
        allocate(st(mc_np, 3))
        call mcfa_get_means(p0, dat%xbar, db, ed, md)
        do i = 1, 3
            p = p0
            if (i > 1) then
                p([mc_b11q, mc_b22q, mc_b11p, mc_b22p]) = bvals(i)
                p([mc_b12q, mc_b21q, mc_b12p, mc_b21p, mc_a12, mc_a21]) = 0
            end if
            call mcfa_set_means(p, dat%xbar, db, ed, md)
            st(:, i) = p
        end do
    end function ccd_starts

    ! from a fit: no cross feedback, and each price feeding back on the
    ! other (b12 = b21 = 0.3 with the own terms lowered by as much), Q and P
    function mcfa_starts(p0) result(st)
        real(dp), intent(in) :: p0(mc_np)
        real(dp), allocatable :: st(:, :)
        real(dp) :: p(mc_np), db(2), ed(2), md(2)

        allocate(st(mc_np, 2))
        call mcfa_get_means(p0, dat%xbar, db, ed, md)
        st(:, 1) = p0
        p = p0
        p([mc_b12q, mc_b21q, mc_b12p, mc_b21p]) = p([mc_b12q, mc_b21q, mc_b12p, mc_b21p]) + 0.3_dp
        p([mc_b11q, mc_b22q, mc_b11p, mc_b22p]) = p([mc_b11q, mc_b22q, mc_b11p, mc_b22p]) - 0.3_dp
        call mcfa_set_means(p, dat%xbar, db, ed, md)
        st(:, 2) = p
    end function mcfa_starts

    logical function mcfa_valid_corr(p)
        real(dp), intent(in) :: p(mc_np)
        real(dp) :: q(mc_np)

        q = p
        q(mc_s1:mc_s1 + 3) = 0.3_dp
        q(mc_k1:mc_k2) = 1
        q(mc_e) = 0.01_dp
        mcfa_valid_corr = mcfa_valid(q)
    end function mcfa_valid_corr

    subroutine report()
        integer :: i, j, im2, ig, ic, ifu
        real(dp) :: ll(dat%n), st(4, dat%n), pe(dat%ns, dat%n), dl(2, dat%n), lr, taus(8), bq(2, 2), tr, det, dsc
        real(dp), allocatable :: p(:)
        logical :: ok
        character(len=8) :: nm

        ig = 0
        ic = 0
        ifu = 0
        do im2 = 1, nmod
            if (trim(mnames(im2)) == 'gs') ig = im2
            if (trim(mnames(im2)) == 'ccd') ic = im2
            if (trim(mnames(im2)) == 'mcfa') ifu = im2
        end do
        write(output_unit, '(a)')
        write(output_unit, '(a)', advance='no') 'parameter '
        do im2 = 1, nmod
            write(output_unit, '(a24)', advance='no') trim(mnames(im2))//' (se)'
        end do
        write(output_unit, '(a)')
        do i = 1, mc_np
            nm = mc_names(i)
            write(output_unit, '(a10)', advance='no') nm
            do im2 = 1, nmod
                if (res(im2)%free(i)) then
                    write(output_unit, '(f12.4," (",f8.4,")")', advance='no') res(im2)%p(i), res(im2)%se(i)
                else
                    write(output_unit, '(f12.4,a10)', advance='no') res(im2)%p(i), '     fixed'
                end if
            end do
            write(output_unit, '(a)')
        end do
        write(output_unit, '(a10)', advance='no') 'loglik'
        do im2 = 1, nmod
            write(output_unit, '(f22.2,2x)', advance='no') res(im2)%loglik
        end do
        write(output_unit, '(a)')
        write(output_unit, '(a)')
        write(output_unit, '(a)') 'likelihood-ratio tests (df, LR, 1% point):'
        if (ifu > 0 .and. ic > 0) then
            lr = 2*(res(ifu)%loglik - res(ic)%loglik)
            write(output_unit, '(a,i3,f12.1,a)') '  mcfa vs ccd ', 6, lr, '   16.81'
        end if
        if (ifu > 0 .and. ig > 0) then
            lr = 2*(res(ifu)%loglik - res(ig)%loglik)
            write(output_unit, '(a,i3,f12.1,a)') '  mcfa vs gs  ', 10, lr, '   23.21'
        end if
        if (ic > 0 .and. ig > 0) then
            lr = 2*(res(ic)%loglik - res(ig)%loglik)
            write(output_unit, '(a,i3,f12.1,a)') '  ccd vs gs   ', 4, lr, '   13.28'
        end if

        taus = [0.1_dp, 0.25_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 3.0_dp, 4.0_dp]
        do im2 = 1, nmod
            p = res(im2)%p
            call mcfa_filter(p, dat, ll, ok, state=st, perr=pe)
            bq = reshape([p(mc_b11q), p(mc_b21q), p(mc_b12q), p(mc_b22q)], [2, 2])
            do i = 1, dat%n
                dl(:, i) = -matmul(bq, st(1:2, i)) - matmul(reshape([-1.0_dp, p(mc_a21), p(mc_a12), -1.0_dp], &
                    [2, 2]), st(3:4, i))
            end do
            write(output_unit, '(a)')
            write(output_unit, '(a)') trim(mnames(im2))//':'
            tr = bq(1, 1) + bq(2, 2)
            det = bq(1, 1)*bq(2, 2) - bq(1, 2)*bq(2, 1)
            dsc = 0.25_dp*(bq(1, 1) - bq(2, 2))**2 + bq(1, 2)*bq(2, 1)
            if (dsc >= 0) then
                write(output_unit, '(a,2f9.3,a,2f9.3)') '  risk-neutral eigenvalues: B_Q ', tr/2 + sqrt(dsc), &
                    tr/2 - sqrt(dsc), '   -k ', -p(mc_k1), -p(mc_k2)
            else
                write(output_unit, '(a,f9.3,a,f8.3,a,2f9.3)') '  risk-neutral eigenvalues: B_Q ', tr/2, ' +- i', &
                    sqrt(-dsc), '   -k ', -p(mc_k1), -p(mc_k2)
            end if
            write(output_unit, '(a,2f9.3)') '  risk-premium feedbacks b12Q - b12P, b21Q - b21P: ', &
                p(mc_b12q) - p(mc_b12p), p(mc_b21q) - p(mc_b21p)
            do j = 1, 2
                write(output_unit, '(a,i0,a,f8.3,a,f8.3,a,f8.3,a,f8.3)') '  filtered convenience yield ', j, &
                    ': mean ', sum(dl(j, 2:))/(dat%n - 1), '  sd ', &
                    sqrt(sum((dl(j, 2:) - sum(dl(j, 2:))/(dat%n - 1))**2)/(dat%n - 2)), '  min ', minval(dl(j, 2:)), &
                    '  max ', maxval(dl(j, 2:))
            end do
            write(output_unit, '(a)', advance='no') '  pricing RMSE by series (x100): '
            do j = 1, dat%ns
                write(output_unit, '(f7.3)', advance='no') 100*sqrt(sum(pe(j, 2:)**2, mask=.not. ieee_is_nan(pe(j, 2:))) &
                    /max(count(.not. ieee_is_nan(pe(j, 2:))), 1))
            end do
            write(output_unit, '(a)')
            write(output_unit, '(a)', advance='no') '  instantaneous futures-return correlation at tau = '
            write(output_unit, '(8f6.2)') taus
            write(output_unit, '(a)', advance='no') '                                                  '
            do j = 1, size(taus)
                write(output_unit, '(f6.3)', advance='no') mcfa_futures_corr(p, dat%r, taus(j))
            end do
            write(output_unit, '(a)')
        end do
        call sample_correlations()
    end subroutine report

    ! weekly log-futures changes of matched series (the j-th of A with the
    ! j-th of B), weeks in which neither contract rolled
    subroutine sample_correlations()
        integer :: j, ja, jb, i, nn, im2
        real(dp) :: ra, rb, sa, sb, sab, ma, mb, dt, taum
        real(dp), allocatable :: xa(:), xb(:)

        write(output_unit, '(a)')
        write(output_unit, '(a)') 'sample correlation of weekly futures returns (no-roll weeks) against the models'' '// &
            'instantaneous correlation at the mean tau:'
        write(output_unit, '(a)', advance='no') '  series   weeks  mean tau  sample'
        do im2 = 1, nmod
            write(output_unit, '(a8)', advance='no') trim(mnames(im2))
        end do
        write(output_unit, '(a)')
        do j = 1, min(count(dat%com == 1), count(dat%com == 2))
            ja = j
            jb = count(dat%com == 1) + j
            allocate(xa(0), xb(0))
            taum = 0
            do i = 2, dat%n
                dt = dat%t(i) - dat%t(i - 1)
                if (any(ieee_is_nan([dat%lf(i, ja), dat%lf(i - 1, ja), dat%lf(i, jb), dat%lf(i - 1, jb)]))) cycle
                if (abs(dat%tau(i - 1, ja) - dat%tau(i, ja) - dt) > 3/365.25_dp) cycle
                if (abs(dat%tau(i - 1, jb) - dat%tau(i, jb) - dt) > 3/365.25_dp) cycle
                xa = [xa, dat%lf(i, ja) - dat%lf(i - 1, ja)]
                xb = [xb, dat%lf(i, jb) - dat%lf(i - 1, jb)]
                taum = taum + 0.5_dp*(dat%tau(i, ja) + dat%tau(i, jb))
            end do
            nn = size(xa)
            if (nn > 10) then
                ma = sum(xa)/nn
                mb = sum(xb)/nn
                sa = sum((xa - ma)**2)
                sb = sum((xb - mb)**2)
                sab = sum((xa - ma)*(xb - mb))
                taum = taum/nn
                write(output_unit, '(2x,a,i0,4x,i6,f10.3,f8.3)', advance='no') 'F', nint(months(j, 1)), nn, taum, &
                    sab/sqrt(sa*sb)
                do im2 = 1, nmod
                    write(output_unit, '(f8.3)', advance='no') mcfa_futures_corr(res(im2)%p, dat%r, taum)
                end do
                write(output_unit, '(a)')
            end if
            deallocate(xa, xb)
            ra = 0
            rb = 0
        end do
    end subroutine sample_correlations

    ! panel from path, with rows from spath from sdate on
    subroutine read_spliced(path, spath, sdate, first, last, pn)
        character(len=*), intent(in) :: path, spath, sdate, first, last
        type(s97_panel), intent(out) :: pn
        type(s97_panel) :: a, b
        logical :: ok
        integer :: na, nb, m, i

        call s97_read_panel(path, a, ok, first, last)
        if (.not. ok) then
            write(error_unit, '(a)') 'cannot read '//path
            stop 1
        end if
        if (len_trim(spath) == 0) then
            pn = a
            return
        end if
        call s97_read_panel(spath, b, ok, max(first, sdate), last)
        if (.not. ok) then
            write(error_unit, '(a)') 'cannot read '//spath
            stop 1
        end if
        na = count(a%date < sdate)
        nb = b%n
        m = max(a%m, b%m)
        pn%n = na + nb
        pn%m = m
        allocate(pn%date(pn%n), pn%t(pn%n), pn%r(pn%n), pn%tau(pn%n, m), pn%tdel(pn%n, m), pn%y(pn%n, m))
        pn%tau = ieee_value(0.0_dp, ieee_quiet_nan)
        pn%tdel = pn%tau
        pn%y = pn%tau
        i = 0
        pn%date(1:na) = a%date(1:na)
        pn%t(1:na) = a%t(1:na)
        pn%r(1:na) = a%r(1:na)
        pn%tau(1:na, 1:a%m) = a%tau(1:na, :)
        pn%tdel(1:na, 1:a%m) = a%tdel(1:na, :)
        pn%y(1:na, 1:a%m) = a%y(1:na, :)
        pn%date(na + 1:) = b%date
        pn%t(na + 1:) = b%t
        pn%r(na + 1:) = b%r
        pn%tau(na + 1:, 1:b%m) = b%tau
        pn%tdel(na + 1:, 1:b%m) = b%tdel
        pn%y(na + 1:, 1:b%m) = b%y
    end subroutine read_spliced

    subroutine build_data(pn, months, mcount, dat, dbar0)
        type(s97_panel), intent(in) :: pn(2)
        real(dp), intent(in) :: months(:, :)
        integer, intent(in) :: mcount(2)
        type(mcfa_data), intent(out) :: dat
        real(dp), intent(out) :: dbar0(2)
        integer, allocatable :: ia(:), ib(:), pick(:), used(:)
        integer :: i, j, k2, n, wk, wk_prev, best, d0, dow, jbest, c, col, ndb
        real(dp) :: target, dist, bestd, sl, near, far, tn, tf

        ! common dates (both panels ascending)
        allocate(ia(0), ib(0))
        j = 1
        do i = 1, pn(1)%n
            do while (j <= pn(2)%n)
                if (pn(2)%date(j) >= pn(1)%date(i)) exit
                j = j + 1
            end do
            if (j > pn(2)%n) exit
            if (pn(2)%date(j) == pn(1)%date(i)) then
                ia = [ia, i]
                ib = [ib, j]
            end if
        end do
        d0 = iso_day('2026-12-28')                        ! a Monday
        allocate(pick(0))
        wk_prev = -huge(1)
        best = 0
        do k2 = 1, size(ia)
            wk = floor(real(iso_day(pn(1)%date(ia(k2))) - d0, dp)/7)
            if (wk /= wk_prev) then
                if (best > 0) pick = [pick, best]
                best = k2
                wk_prev = wk
            else
                dow = modulo(iso_day(pn(1)%date(ia(k2))) - d0, 7)
                if (abs(dow - 2) < abs(modulo(iso_day(pn(1)%date(ia(best))) - d0, 7) - 2)) best = k2
            end if
        end do
        if (best > 0) pick = [pick, best]
        n = size(pick)
        dat%n = n
        dat%ns = mcount(1) + mcount(2)
        allocate(dat%date(n), dat%t(n), dat%tau(n, dat%ns), dat%lf(n, dat%ns), dat%com(dat%ns), used(maxval(mcount)))
        dat%com(1:mcount(1)) = 1
        dat%com(mcount(1) + 1:) = 2
        dat%tau = ieee_value(0.0_dp, ieee_quiet_nan)
        dat%lf = dat%tau
        dbar0 = 0
        do i = 1, n
            dat%date(i) = pn(1)%date(ia(pick(i)))
            dat%t(i) = pn(1)%t(ia(pick(i)))
            do c = 1, 2
                k2 = merge(ia(pick(i)), ib(pick(i)), c == 1)
                used = 0
                do j = 1, mcount(c)
                    col = merge(j, mcount(1) + j, c == 1)
                    jbest = 0
                    if (months(j, c) <= 1) then
                        do jbest = 1, pn(c)%m
                            if (.not. ieee_is_nan(pn(c)%y(k2, jbest)) .and. pn(c)%tau(k2, jbest) > 0) exit
                        end do
                        if (jbest > pn(c)%m) jbest = 0
                    else
                        target = (months(j, c) - 0.5_dp)/12
                        bestd = 1.5_dp/12
                        do col = 1, pn(c)%m
                            if (ieee_is_nan(pn(c)%y(k2, col))) cycle
                            if (any(used(1:j - 1) == col)) cycle
                            dist = abs(pn(c)%tau(k2, col) - target)
                            if (dist <= bestd) then
                                bestd = dist
                                jbest = col
                            end if
                        end do
                        col = merge(j, mcount(1) + j, c == 1)
                    end if
                    used(j) = jbest
                    if (jbest > 0) then
                        dat%tau(i, col) = pn(c)%tau(k2, jbest)
                        dat%lf(i, col) = pn(c)%y(k2, jbest)
                    end if
                end do
            end do
        end do
        ! centre: mean nearest log price; start convenience yields from the
        ! mean slope between the nearest and farthest series
        do c = 1, 2
            col = merge(1, mcount(1) + 1, c == 1)
            dat%xbar(c) = mean_valid(dat%lf(:, col))
            sl = 0
            ndb = 0
            do i = 1, n
                near = dat%lf(i, col)
                far = dat%lf(i, col + mcount(c) - 1)
                tn = dat%tau(i, col)
                tf = dat%tau(i, col + mcount(c) - 1)
                if (any(ieee_is_nan([near, far, tn, tf])) .or. tf - tn < 0.1_dp) cycle
                sl = sl + (far - near)/(tf - tn)
                ndb = ndb + 1
            end do
            dbar0(c) = 0.04_dp - sl/max(ndb, 1)
        end do
    end subroutine build_data

    subroutine describe_data(dat, months, mcount)
        type(mcfa_data), intent(in) :: dat
        real(dp), intent(in) :: months(:, :)
        integer, intent(in) :: mcount(2)
        integer :: j, c, col

        write(output_unit, '(a)') 'series      obs   mean tau (yr)   mean ln F'
        do c = 1, 2
            do j = 1, mcount(c)
                col = merge(j, mcount(1) + j, c == 1)
                write(output_unit, '(a,a,i0,4x,i6,f12.3,f14.4)') merge('A ', 'B ', c == 1), 'F', nint(months(j, c)), &
                    count(.not. ieee_is_nan(dat%lf(:, col))), mean_valid(dat%tau(:, col)), mean_valid(dat%lf(:, col))
            end do
        end do
        write(output_unit, '(a,2f9.4,a,2f8.3)') 'centre ln prices ', dat%xbar, '   start convenience yields ', dbar0
    end subroutine describe_data

    real(dp) function mean_valid(x)
        real(dp), intent(in) :: x(:)
        mean_valid = sum(x, mask=.not. ieee_is_nan(x))/max(count(.not. ieee_is_nan(x)), 1)
    end function mean_valid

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

end program commodity_mcfa

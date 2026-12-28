! Level-dependent volatility of commodity futures returns with the Samuelson
! (maturity) effect, with an optional RiskMetrics EWMA control for recent
! volatility instead of GARCH (qf_level_vol).
!
! usage: commodity_level_vol panel.txt [--cols 1,2,3,4,5] [--window W] [--start-years Y]
!            [--tau-min T] [--slope-col K] [--seasonal H] [--kappa K] [--gaussian]
!            [--components] [--ewma] [--ewma-lambda L] [--ewma-fit-lambda] [--nagarch] [--garch]
!            [--controls] [--calendar H] [--cross] [--ohlc FILE [--range-est K] [--range-lambda L] [--range-garch]]
!            [--seasonal-scan] [--delivery J]
!            [--boot B] [--block L] [--seed S]
!
! panel.txt is a daily panel from tools/futures_panel.py --daily. --cols
! (default all) lists the columns (tenors) whose same-contract daily returns
! enter; d is the deviation of column 1's log price from its trailing mean
! over W years (default 5; expanding until W years exist); the sample starts
! Y years (default 2) after the first date, so runs with different W can
! share it; returns with tau < T years (default 0.02, about a week) are
! dropped; the slope is the annualized basis between column 1 and column K
! (default 4). --seasonal H adds H calendar harmonics to log variance,
! --kappa fixes the Samuelson decay, --gaussian replaces Student-t errors,
! --components uses h = e^S (e^c + e^{c_S} e^{-2 kappa tau} e^{L + g slope}).
! --ewma adds phi times the centered log RiskMetrics EWMA variance of the
! same column's past returns to log variance in every model (decay L,
! default 0.94, set by --ewma-lambda), so the level effect is measured
! beyond recent volatility. --nagarch instead multiplies variance in every
! model by a unit-mean NAGARCH(1,1) component per column (spline-GARCH
! style), and prints realized volatility relative to the Samuelson + NAGARCH
! model's conditional volatility by d; --garch is the same with symmetric
! GARCH(1,1) (theta = 0). --ewma-fit-lambda (implies --ewma) also estimates
! the EWMA decay, starting from L. --controls instead fits the level model
! (2) and the full model (5) under each of four volatility controls (EWMA
! with decay L, EWMA with estimated decay, GARCH, NAGARCH) and prints their
! CLIC and the pairwise date-clustered Vuong statistics; nothing else.
! --calendar H instead studies weekend and weekday effects: the mean
! squared return of one-day returns by weekday and of returns spanning 2, 3
! (weekends) and 4+ calendar days, relative to all one-day returns, by
! season and by month with block-bootstrap intervals; then the level model
! (with the chosen control and harmonics) without calendar terms, with a
! weekend effect, with weekday effects too, and with H harmonics in the
! weekend effect, compared by CLIC, with the fitted weekend variance ratio
! by month.
! --cross instead asks whether other contract months' recent volatility
! predicts a contract's volatility beyond its own: the level model (with
! harmonics) with the own EWMA (decay L), + the mean EWMA of the other
! columns, + the shorter and the longer columns' EWMAs separately, and the
! other columns' EWMA alone, compared by CLIC, with the loadings and their
! date-clustered standard errors.
! --ohlc FILE (from tools/futures_panel.py --ohlc) instead asks whether a
! range-based EWMA (squared overnight return plus an intraday estimator from
! the open, high, low and settlement: K = 1 Parkinson, 2 Garman-Klass, the
! default, 3 Rogers-Satchell; decay L, default the EWMA decay) predicts
! close-to-close volatility better than the close-return EWMA: the level
! model (with harmonics) with the close EWMA at fixed and estimated decay,
! the range EWMA at fixed and estimated decay, and both, compared by CLIC,
! with Vuong statistics of range against close. With --range-garch it
! instead compares NAGARCH, NAGARCH-range (the day's range proxy in the
! GARCH factor), NAGARCH with the range EWMA in log variance and the close +
! range EWMA model, all with the level terms.
! --seasonal-scan instead fits the level model with H = 0, 1, 2, 3 calendar
! harmonics in log variance, with no volatility control and under the
! NAGARCH factor (under the NAGARCH-range factor instead when --ohlc is
! given), each H warm-started from H - 1; it prints CLIC, Vuong z against
! H = 0 and H - 1, the GARCH parameters, and the seasonal volatility
! multiplier exp(s(t)/2) at mid-month with its peak/trough ratio.
! --delivery J instead asks whether the calendar seasonal differs by the
! contract's delivery month, under the NAGARCH factor (NAGARCH-range with
! --ohlc), with the level terms and H = --seasonal calendar harmonics
! (default 2): the calendar seasonal alone, + J delivery-month harmonics
! (level shifts by delivery month), + their interactions with the H
! calendar harmonics (a seasonal for each delivery month), compared by CLIC
! and Vuong z; it prints the delivery-month level multipliers, the
! volatility multiplier by delivery month and calendar month, the
! observation counts and the raw annualized volatility of near contracts by
! cell. J <= (D - 1)/2 for D listed delivery months.
!
! Prints: the binned annualized volatility by d for all, short (tau < 0.25)
! and long (0.4 <= tau < 1.5) maturities with block-bootstrap 90% intervals
! and the number of distinct years in each bin; the same bins of realized
! volatility relative to the EWMA forecast, sqrt(mean r^2/v); the model comparison
! (Samuelson only, + level, + level x maturity, + slope, + both); the main
! level model's estimates with Hessian, date-clustered and block-bootstrap
! standard errors; and its fitted volatility by d at tau = 0.1 and 1 year.
! B (default 100) bootstrap replications resample circular blocks of L
! (default 126) consecutive dates.
program commodity_level_vol
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_level_vol
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none
    character(len=512) :: path, arg, colstr
    type(s97_panel) :: pn
    type(lv_data) :: dat
    type(lv_spec) :: base, sp(5)
    type(lv_fit) :: fit(5), bf
    integer, allocatable :: cols(:)
    integer :: na, i, k, kslope, nharm, nboot, blk, iseed, nmod, imain, nb
    real(dp) :: window, start_years, tau_min, kfix
    logical :: gaussian, comp, have(5), ok, use_ewma, use_garch, use_sym, fit_lam, controls
    integer :: ncal
    logical :: cross, range_garch, seas_scan
    integer :: ndel_opt
    character(len=512) :: ohlc_path
    integer :: rest
    real(dp) :: lam_r
    real(dp), allocatable :: ohlc(:, :, :)
    real(dp), allocatable :: hv(:), lobs(:)
    real(dp) :: lam_ew
    real(dp), allocatable :: w(:, :), bpar(:, :)
    real(dp), parameter :: edges(9) = [-huge(1.0_dp), -0.6_dp, -0.4_dp, -0.2_dp, 0.0_dp, 0.2_dp, 0.4_dp, 0.6_dp, &
        huge(1.0_dp)]
    real(dp), parameter :: twopi_ = 6.283185307179586_dp

    na = command_argument_count()
    if (na < 1) then
        write(error_unit, '(a)') 'usage: commodity_level_vol panel.txt [--cols 1,2,3] [--window W] [--start-years Y] ' &
            //'[--tau-min T] [--slope-col K] [--seasonal H] [--kappa K] [--gaussian] [--components] [--ewma] ' &
            //'[--ewma-lambda L] [--ewma-fit-lambda] [--nagarch] [--garch] [--controls] [--calendar H] [--cross] [--ohlc FILE] [--range-est K] [--range-lambda L] [--range-garch] [--seasonal-scan] [--delivery J] [--boot B] ' &
            //'[--block L] [--seed S]'
        error stop 1
    end if
    call get_command_argument(1, path)
    colstr = ''
    window = 5
    start_years = 2
    tau_min = 0.02_dp
    kslope = 4
    nharm = 0
    kfix = -1
    gaussian = .false.
    use_ewma = .false.
    use_garch = .false.
    use_sym = .false.
    fit_lam = .false.
    controls = .false.
    ncal = -1
    cross = .false.
    range_garch = .false.
    seas_scan = .false.
    ndel_opt = 0
    ohlc_path = ''
    rest = 2
    lam_r = -1
    lam_ew = 0.94_dp
    comp = .false.
    nboot = 100
    blk = 126
    iseed = 1
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--gaussian')
            gaussian = .true.
            i = i + 1
            cycle
        case ('--ewma')
            use_ewma = .true.
            i = i + 1
            cycle
        case ('--nagarch')
            use_garch = .true.
            i = i + 1
            cycle
        case ('--garch')
            use_garch = .true.
            use_sym = .true.
            i = i + 1
            cycle
        case ('--ewma-fit-lambda')
            use_ewma = .true.
            fit_lam = .true.
            i = i + 1
            cycle
        case ('--controls')
            controls = .true.
            i = i + 1
            cycle
        case ('--ohlc')
            call get_command_argument(i + 1, ohlc_path)
        case ('--range-est')
            call get_command_argument(i + 1, arg)
            read(arg, *) rest
        case ('--range-lambda')
            call get_command_argument(i + 1, arg)
            read(arg, *) lam_r
        case ('--cross')
            cross = .true.
            i = i + 1
            cycle
        case ('--range-garch')
            range_garch = .true.
            i = i + 1
            cycle
        case ('--seasonal-scan')
            seas_scan = .true.
            i = i + 1
            cycle
        case ('--delivery')
            call get_command_argument(i + 1, arg)
            read(arg, *) ndel_opt
        case ('--calendar')
            call get_command_argument(i + 1, arg)
            read(arg, *) ncal
        case ('--ewma-lambda')
            call get_command_argument(i + 1, arg)
            read(arg, *) lam_ew
        case ('--components')
            comp = .true.
            i = i + 1
            cycle
        case ('--cols')
            call get_command_argument(i + 1, colstr)
        case ('--window')
            call get_command_argument(i + 1, arg)
            read(arg, *) window
        case ('--start-years')
            call get_command_argument(i + 1, arg)
            read(arg, *) start_years
        case ('--tau-min')
            call get_command_argument(i + 1, arg)
            read(arg, *) tau_min
        case ('--slope-col')
            call get_command_argument(i + 1, arg)
            read(arg, *) kslope
        case ('--seasonal')
            call get_command_argument(i + 1, arg)
            read(arg, *) nharm
        case ('--kappa')
            call get_command_argument(i + 1, arg)
            read(arg, *) kfix
        case ('--boot')
            call get_command_argument(i + 1, arg)
            read(arg, *) nboot
        case ('--block')
            call get_command_argument(i + 1, arg)
            read(arg, *) blk
        case ('--seed')
            call get_command_argument(i + 1, arg)
            read(arg, *) iseed
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do

    call s97_read_panel(path, pn, ok)
    if (.not. ok) error stop 'cannot read the panel'
    if (len_trim(colstr) > 0) then
        call parse_list(colstr, cols)
    else
        cols = [(i, i = 1, pn%m)]
    end if
    if (any(cols < 1) .or. any(cols > pn%m) .or. kslope < 2 .or. kslope > pn%m) error stop 'column out of range'
    if (len_trim(ohlc_path) > 0) then
        call lv_read_ohlc(ohlc_path, pn, ohlc, ok)
        if (.not. ok) error stop 'cannot read the OHLC file, or its dates differ from the panel'
        if (lam_r <= 0) lam_r = lam_ew
        call lv_build(pn, cols, window, kslope, start_years, tau_min, dat, lam_ew, ohlc=ohlc, est=rest, lam_r=lam_r)
    else
        call lv_build(pn, cols, window, kslope, start_years, tau_min, dat, lam_ew)
    end if
    if (dat%n < 100) error stop 'too few returns'
    call seed_rng(iseed)

    write(output_unit, '(3a)') 'panel ', trim(path)
    write(output_unit, '(a,f5.1,a,f5.2,a,i0,a,f6.3)') 'window ', window, ' years, sample from ', start_years, &
        ' years after the first date, slope column ', kslope, ', tau_min ', tau_min
    write(output_unit, '(a,i0,a,i0,5a)') 'returns ', dat%n, ' on ', dat%ndates, ' dates (', dat%date_str(1), ' to ', &
        dat%date_str(dat%ndates), ')'
    call describe()
    if (use_ewma .and. use_garch) error stop 'choose one of the EWMA and GARCH controls'
    if (controls) then
        call compare_controls()
        stop
    end if
    if (cross) then
        call cross_study()
        stop
    end if
    if (seas_scan) then
        call seasonal_scan()
        stop
    end if
    if (ndel_opt > 0) then
        call delivery_study()
        stop
    end if
    if (len_trim(ohlc_path) > 0) then
        if (range_garch) then
            call range_garch_study()
        else
            call range_study()
        end if
        stop
    end if

    ! bootstrap weights, shared by the bins and the refits
    nb = max(nboot, 0)
    allocate(w(dat%ndates, max(nb, 1)))
    do k = 1, nb
        call lv_block_weights(dat%ndates, blk, w(:, k))
    end do
    if (ncal >= 0) then
        call calendar_study()
        stop
    end if
    call bins(.false.)
    call bins(.true.)

    base%student = .not. gaussian
    base%components = comp
    base%ewma = use_ewma
    base%garch = use_garch
    base%sym = use_sym
    base%ewma_fit = fit_lam
    base%nharm = nharm
    base%fix_kappa = kfix > 0
    if (kfix > 0) base%kappa = kfix
    sp = base
    sp(2)%level = .true.
    sp(3)%level = .true.
    sp(3)%inter = .true.
    sp(4)%slope = .true.
    sp(5)%level = .true.
    sp(5)%inter = .true.
    sp(5)%slope = .true.
    have = .true.
    if (comp) have(3) = .false.         ! the components form has the interaction built in
    nmod = 5
    imain = merge(2, 3, comp)
    call fit_models()
    if (use_garch) then
        allocate(hv(dat%n), lobs(dat%n))
        call lv_obs_loglik(fit(1)%spec, fit(1)%theta, dat, lobs, hv)
        call bins(.false., hv)
    end if
    call report_main()

contains

    subroutine parse_list(s0, v)
        character(len=*), intent(in) :: s0
        integer, allocatable, intent(out) :: v(:)
        character(len=len(s0)) :: s
        integer :: tmp(64), nv, io, jj

        s = s0
        do jj = 1, len_trim(s)
            if (s(jj:jj) == ',') s(jj:jj) = ' '
        end do
        nv = 0
        do jj = 1, 64
            read(s, *, iostat=io) tmp(1:jj)
            if (io /= 0) exit
            nv = jj
        end do
        v = tmp(1:nv)
    end subroutine parse_list

    subroutine seed_rng(k0)
        integer, intent(in) :: k0
        integer :: n0
        integer, allocatable :: s(:)

        call random_seed(size=n0)
        allocate(s(n0))
        s = 9973*k0 + [(37*n0, n0 = 1, size(s))]
        call random_seed(put=s)
    end subroutine seed_rng

    subroutine describe()
        real(dp) :: q(5), md, ms, sdd, ssl, c
        real(dp), allocatable :: srt(:)
        real(dp), parameter :: probs(5) = [0.05_dp, 0.25_dp, 0.5_dp, 0.75_dp, 0.95_dp]
        integer :: jj

        srt = dat%d
        call sort(srt)
        do jj = 1, 5
            q(jj) = srt(max(1, nint(probs(jj)*dat%n)))
        end do
        md = sum(dat%d)/dat%n
        ms = sum(dat%slope)/dat%n
        sdd = sqrt(sum((dat%d - md)**2)/dat%n)
        ssl = sqrt(sum((dat%slope - ms)**2)/dat%n)
        c = sum((dat%d - md)*(dat%slope - ms))/(dat%n*sdd*ssl)
        write(output_unit, '(a,5f8.3)') 'd quantiles (5, 25, 50, 75, 95%):', q
        write(output_unit, '(a,f8.3,a,f8.3,a,f7.3)') 'd s.d.', sdd, ',  slope mean', ms, ',  corr(d, slope)', c
    end subroutine describe

    pure subroutine sort(a)
        real(dp), intent(inout) :: a(:)
        integer :: ii, jj, gap
        real(dp) :: x

        gap = size(a)/2
        do while (gap > 0)
            do ii = gap + 1, size(a)
                x = a(ii)
                jj = ii
                do while (jj > gap)
                    if (a(jj - gap) <= x) exit
                    a(jj) = a(jj - gap)
                    jj = jj - gap
                end do
                a(jj) = x
            end do
            gap = gap/2
        end do
    end subroutine sort

    real(dp) function quantile(x, p) result(qv)
        real(dp), intent(in) :: x(:), p
        real(dp) :: y(size(x))
        integer :: m

        y = pack(x, .not. ieee_is_nan(x))
        m = count(.not. ieee_is_nan(x))
        qv = ieee_value(0.0_dp, ieee_quiet_nan)
        if (m == 0) return
        call sort(y(1:m))
        qv = y(max(1, min(m, nint(p*m))))
    end function quantile

    subroutine bins(rel0, hvar)
        logical, intent(in) :: rel0
        real(dp), intent(in), optional :: hvar(:)
        logical :: rel
        real(dp) :: vol, vb(max(nb, 1)), lo(3), hi(3), sc
        integer :: g, b, k2, nobs, ny, ndum, nydum
        character(len=6), parameter :: gname(3) = ['all   ', 'short ', 'long  ']

        lo = [0.0_dp, 0.0_dp, 0.4_dp]
        hi = [100.0_dp, 0.25_dp, 1.5_dp]
        rel = rel0 .or. present(hvar)
        sc = merge(1.0_dp, 100.0_dp, rel)
        if (present(hvar)) then
            write(output_unit, '(a)') 'realized / model 1 (Samuelson + NAGARCH) conditional volatility by d, with ' &
                //'block-bootstrap 90% interval (model not refit), returns and distinct years:'
        else if (rel) then
            write(output_unit, '(a,f5.3,a)') 'realized / EWMA volatility (decay ', dat%lam_ew, &
                ') by d, with block-bootstrap 90% interval, returns and distinct years:'
        else
            write(output_unit, '(a)') 'annualized volatility (%) by d, with block-bootstrap 90% interval, returns and ' &
                //'distinct years:'
        end if
        do g = 1, 3
            write(output_unit, '(3a)') 'maturities: ', trim(gname(g)), merge(' (tau < 0.25)           ', &
                merge(' (0.4 <= tau < 1.5)     ', '                        ', g == 3), g == 2)
            write(output_unit, '(a)') '          d bin      vol    5%     95%    returns  years'
            do b = 1, 8
                call lv_bin_vol(dat, edges(b), edges(b + 1), lo(g), hi(g), vol, nobs, ny, relative=rel0, hvar=hvar)
                if (nobs == 0) cycle
                do k2 = 1, nb
                    call lv_bin_vol(dat, edges(b), edges(b + 1), lo(g), hi(g), vb(k2), ndum, nydum, w(:, k2), &
                        relative=rel0, hvar=hvar)
                end do
                if (nb == 0) then
                    write(output_unit, '(2x,a14,f8.3,16x,i10,i7)') bin_label(b), sc*vol, nobs, ny
                else if (rel) then
                    write(output_unit, '(2x,a14,3f8.3,i10,i7)') bin_label(b), vol, quantile(vb(1:nb), 0.05_dp), &
                        quantile(vb(1:nb), 0.95_dp), nobs, ny
                else
                    write(output_unit, '(2x,a14,3f8.2,i10,i7)') bin_label(b), sc*vol, sc*quantile(vb(1:nb), 0.05_dp), &
                        sc*quantile(vb(1:nb), 0.95_dp), nobs, ny
                end if
            end do
        end do
    end subroutine bins

    function bin_label(b) result(s)
        integer, intent(in) :: b
        character(len=14) :: s

        if (b == 1) then
            write(s, '(a,f5.2)') '      < ', edges(2)
        else if (b == 8) then
            write(s, '(a,f5.2)') '     >= ', edges(8)
        else
            write(s, '(f5.2,a,f5.2)') edges(b), ' to ', edges(b + 1)
        end if
    end function bin_label

    subroutine fit_models()
        integer :: m, np
        character(len=40), parameter :: label(5) = [character(len=40) :: 'Samuelson only', '+ level (a d + b d^2)', &
            '+ level x maturity (lam)', '+ slope (no level)', '+ level, level x maturity, slope']

        write(output_unit, '(a)') 'model comparison (composite log-likelihood; LR against Samuelson only;'
        write(output_unit, '(a)') '  p_eff = tr(J H^-1) with J the date-clustered score outer product, CLIC = -2 loglik + 2 p_eff):'
        write(output_unit, '(a)') '  model                                     loglik     params       AIC        LR     p_eff          CLIC'
        do m = 1, nmod
            if (.not. have(m)) cycle
            call lv_fit_model(sp(m), dat, lv_start(sp(m), dat), fit(m), se=.true.)
            np = size(fit(m)%theta)
            write(output_unit, '(2x,i1,1x,a40,f12.2,i6,f14.2,f10.2,f10.2,f14.2,a)') m, label(m), &
                fit(m)%loglik, np, -2*fit(m)%loglik + 2*np, 2*(fit(m)%loglik - fit(1)%loglik), &
                fit(m)%p_eff, -2*fit(m)%loglik + 2*fit(m)%p_eff, merge('   ', ' NC', fit(m)%converged)
        end do
        do m = 1, nmod
            if (.not. have(m)) cycle
            call print_params(fit(m), m)
        end do
    end subroutine fit_models

    subroutine print_params(f, m)
        type(lv_fit), intent(in) :: f
        integer, intent(in) :: m
        integer :: jj
        real(dp) :: gom, gal, gbe, gth, gpe

        write(output_unit, '(a,i1,a,f7.3,a,f7.2,a)') 'model ', m, ' estimates (kappa ', lv_param(f%spec, f%theta, 'kappa'), &
            ', nu ', min(lv_nu(f%spec, f%theta), 999.0_dp), '):  name  estimate  se(Hessian)  se(date-clustered)'
        do jj = 1, size(f%theta)
            write(output_unit, '(4x,a8,3f12.5)') f%names(jj), f%theta(jj), f%se_hess(jj), f%se_cluster(jj)
        end do
        if (f%spec%garch) then
            call lv_garch_params(f%spec, f%theta, gom, gal, gbe, gth, gpe)
            write(output_unit, '(4x,a,4f9.4)') merge('NAGARCH', 'GARCH  ', .not. f%spec%sym) &
                //' alpha, beta, theta, persistence:', gal, gbe, gth, gpe
        end if
        if (f%spec%ewma .and. f%spec%ewma_fit) write(output_unit, '(4x,a,f9.4)') 'EWMA decay:', &
            1/(1 + exp(-lv_param(f%spec, f%theta, 'lgt_lam')))
    end subroutine print_params

    ! models 2 (level) and 5 (level, interaction, slope) under four volatility
    ! controls: CLIC table and pairwise date-clustered Vuong statistics
    subroutine compare_controls()
        integer, parameter :: nc = 4
        character(len=22), parameter :: cname(nc) = [character(len=22) :: 'EWMA, fixed decay', 'EWMA, estimated decay', &
            'GARCH (symmetric)', 'NAGARCH']
        type(lv_spec) :: s1, sc(nc)
        type(lv_fit) :: fc(nc)
        real(dp), allocatable :: lc(:, :)
        real(dp) :: clic(nc), gom, gal, gbe, gth, gpe, lam
        integer :: mm, c1, c2, mods(2)
        character(len=40) :: extra

        mods = [2, 5]
        allocate(lc(dat%n, nc))
        do mm = 1, 2
            s1 = lv_spec()
            s1%student = .not. gaussian
            s1%components = comp
            s1%nharm = nharm
            s1%fix_kappa = kfix > 0
            if (kfix > 0) s1%kappa = kfix
            s1%level = .true.
            if (mods(mm) == 5) then
                s1%inter = .true.
                s1%slope = .true.
            end if
            sc = s1
            sc(1)%ewma = .true.
            sc(2)%ewma = .true.
            sc(2)%ewma_fit = .true.
            sc(3)%garch = .true.
            sc(3)%sym = .true.
            sc(4)%garch = .true.
            do c1 = 1, nc
                call lv_fit_model(sc(c1), dat, lv_start(sc(c1), dat), fc(c1), se=.true.)
                call lv_obs_loglik(sc(c1), fc(c1)%theta, dat, lc(:, c1))
                clic(c1) = -2*fc(c1)%loglik + 2*fc(c1)%p_eff
            end do
            write(output_unit, '(a,i1,a,f5.3,a)') 'model ', mods(mm), ' under four volatility controls (fixed EWMA decay ', &
                dat%lam_ew, '); dCLIC against the best:'
            write(output_unit, '(a)') '  control                     loglik  params   p_eff          CLIC     dCLIC  ' &
                //'key parameters'
            do c1 = 1, nc
                extra = ''
                if (sc(c1)%ewma) then
                    lam = dat%lam_ew
                    if (sc(c1)%ewma_fit) lam = 1/(1 + exp(-lv_param(sc(c1), fc(c1)%theta, 'lgt_lam')))
                    write(extra, '(a,f6.3,a,f7.4)') 'phi ', lv_param(sc(c1), fc(c1)%theta, 'phi_ewma'), '  decay ', lam
                else
                    call lv_garch_params(sc(c1), fc(c1)%theta, gom, gal, gbe, gth, gpe)
                    write(extra, '(a,f7.4,a,f6.3)') 'persistence ', gpe, '  theta ', gth
                end if
                write(output_unit, '(2x,a22,f14.2,i6,f9.2,f14.2,f10.2,2x,a,a)') cname(c1), fc(c1)%loglik, &
                    size(fc(c1)%theta), fc(c1)%p_eff, clic(c1), clic(c1) - minval(clic), trim(extra), &
                    merge('    ', '  NC', fc(c1)%converged)
            end do
            write(output_unit, '(a)') '  Vuong z (row against column; CLIC-penalized, date-clustered Newey-West; ' &
                //'> 1.96 favors the row):'
            write(output_unit, '(24x,4a10)') 'EWMA', 'EWMA-fit', 'GARCH', 'NAGARCH'
            do c1 = 1, nc
                write(output_unit, '(2x,a22)', advance='no') cname(c1)
                do c2 = 1, nc
                    if (c1 == c2) then
                        write(output_unit, '(a10)', advance='no') '-'
                    else
                        write(output_unit, '(f10.2)', advance='no') lv_vuong(dat, lc(:, c1), lc(:, c2), &
                            fc(c1)%p_eff - fc(c2)%p_eff)
                    end if
                end do
                write(output_unit, '(a)') ''
            end do
        end do
    end subroutine compare_controls

    ! range-based EWMA against the close-return EWMA
    subroutine range_study()
        integer, parameter :: nc = 5
        character(len=30), parameter :: cname(nc) = [character(len=30) :: 'close EWMA, fixed decay', &
            'close EWMA, estimated decay', 'range EWMA, fixed decay', 'range EWMA, estimated decay', &
            'close + range, est. decays']
        character(len=16), parameter :: ename(3) = [character(len=16) :: 'Parkinson', 'Garman-Klass', 'Rogers-Satchell']
        type(lv_spec) :: s1, sc(nc)
        type(lv_fit) :: fc(nc)
        real(dp) :: clic(nc), lc(dat%n, nc), lam
        integer :: c1, kk

        write(output_unit, '(3a,f6.3)') 'range estimator: overnight^2 + ', trim(ename(max(1, min(3, rest)))), &
            ', range EWMA decay', dat%lam_r
        write(output_unit, '(a,f7.3,a,f7.3,a,f7.3)') 'share of proxies falling back to r^2', dat%range_fallback, &
            ';  mean proxy / mean r^2', dat%range_ratio, ';  corr(log close EWMA, log range EWMA)', &
            corr_where(dat%lew, dat%lew_r, dat%lew_r == dat%lew_r)
        s1 = lv_spec()
        s1%student = .not. gaussian
        s1%components = comp
        s1%nharm = nharm
        s1%fix_kappa = kfix > 0
        if (kfix > 0) s1%kappa = kfix
        s1%level = .true.
        sc = s1
        sc(1)%ewma = .true.
        sc(2)%ewma = .true.
        sc(2)%ewma_fit = .true.
        sc(3)%range = .true.
        sc(4)%range = .true.
        sc(4)%range_fit = .true.
        sc(5)%ewma = .true.
        sc(5)%ewma_fit = .true.
        sc(5)%range = .true.
        sc(5)%range_fit = .true.
        do c1 = 1, nc
            call lv_fit_model(sc(c1), dat, lv_start(sc(c1), dat), fc(c1), se=.true.)
            call lv_obs_loglik(sc(c1), fc(c1)%theta, dat, lc(:, c1))
            clic(c1) = -2*fc(c1)%loglik + 2*fc(c1)%p_eff
        end do
        write(output_unit, '(a)') 'level model with close and range EWMA terms; dCLIC against the best:'
        write(output_unit, '(a)') '  EWMA terms                          loglik  params   p_eff          CLIC     dCLIC  ' &
            //'loadings (se date-clustered), decays'
        do c1 = 1, nc
            write(output_unit, '(2x,a30,f14.2,i6,f9.2,f14.2,f10.2,2x)', advance='no') cname(c1), fc(c1)%loglik, &
                size(fc(c1)%theta), fc(c1)%p_eff, clic(c1), clic(c1) - minval(clic)
            do kk = 1, size(fc(c1)%theta)
                select case (fc(c1)%names(kk))
                case ('phi_ewma', 'phi_rng')
                    write(output_unit, '(a,f7.3,a,f6.3,a)', advance='no') trim(fc(c1)%names(kk))//' ', &
                        fc(c1)%theta(kk), ' (', fc(c1)%se_cluster(kk), ')  '
                case ('lgt_lam', 'lgt_lamr')
                    lam = 1/(1 + exp(-fc(c1)%theta(kk)))
                    write(output_unit, '(a,f7.4,a)', advance='no') merge('lam_c ', 'lam_r ', fc(c1)%names(kk) == 'lgt_lam'), &
                        lam, '  '
                end select
            end do
            write(output_unit, '(a)') merge('    ', '  NC', fc(c1)%converged)
        end do
        write(output_unit, '(a,2f7.2)') '  Vuong z, range against close (fixed decays; estimated decays):', &
            lv_vuong(dat, lc(:, 3), lc(:, 1), fc(3)%p_eff - fc(1)%p_eff), lv_vuong(dat, lc(:, 4), lc(:, 2), &
            fc(4)%p_eff - fc(2)%p_eff)
    end subroutine range_study

    ! NAGARCH-range against NAGARCH and the EWMA models
    subroutine range_garch_study()
        integer, parameter :: nc = 4
        character(len=30), parameter :: cname(nc) = [character(len=30) :: 'NAGARCH', 'NAGARCH-range', &
            'NAGARCH + range EWMA', 'close + range EWMA']
        character(len=16), parameter :: ename(3) = [character(len=16) :: 'Parkinson', 'Garman-Klass', 'Rogers-Satchell']
        type(lv_spec) :: s1, sc(nc)
        type(lv_fit) :: fc(nc)
        real(dp) :: clic(nc), lc(dat%n, nc), gom, gal, gbe, gth, gpe, gga
        integer :: c1, c2

        write(output_unit, '(3a,f7.3,a,f7.3)') 'range estimator: overnight^2 + ', trim(ename(max(1, min(3, rest)))), &
            ';  share of proxies falling back to r^2', dat%range_fallback, ';  mean proxy / mean r^2', dat%range_ratio
        s1 = lv_spec()
        s1%student = .not. gaussian
        s1%components = comp
        s1%nharm = nharm
        s1%fix_kappa = kfix > 0
        if (kfix > 0) s1%kappa = kfix
        s1%level = .true.
        sc = s1
        sc(1:3)%garch = .true.
        sc(2)%garch_range = .true.
        sc(3)%range = .true.
        sc(3)%range_fit = .true.
        sc(4)%ewma = .true.
        sc(4)%ewma_fit = .true.
        sc(4)%range = .true.
        sc(4)%range_fit = .true.
        do c1 = 1, nc
            call lv_fit_model(sc(c1), dat, lv_start(sc(c1), dat), fc(c1), se=.true.)
            call lv_obs_loglik(sc(c1), fc(c1)%theta, dat, lc(:, c1))
            clic(c1) = -2*fc(c1)%loglik + 2*fc(c1)%p_eff
        end do
        write(output_unit, '(a)') 'level model under NAGARCH and NAGARCH-range factors; dCLIC against the best:'
        write(output_unit, '(a)') '  model                               loglik  params   p_eff          CLIC     dCLIC  ' &
            //'a(1+t^2)   gamma    beta   theta  persist'
        do c1 = 1, nc
            write(output_unit, '(2x,a30,f14.2,i6,f9.2,f14.2,f10.2)', advance='no') cname(c1), fc(c1)%loglik, &
                size(fc(c1)%theta), fc(c1)%p_eff, clic(c1), clic(c1) - minval(clic)
            if (sc(c1)%garch) then
                call lv_garch_params(sc(c1), fc(c1)%theta, gom, gal, gbe, gth, gpe, gga)
                write(output_unit, '(2x,3f8.4,f8.3,f9.4)', advance='no') gal*(1 + gth**2), gga, gbe, gth, gpe
            end if
            if (sc(c1)%range) write(output_unit, '(a,f6.3,a,f7.4)', advance='no') '  phi_rng ', &
                lv_param(sc(c1), fc(c1)%theta, 'phi_rng'), ' lam_r ', 1/(1 + exp(-lv_param(sc(c1), fc(c1)%theta, 'lgt_lamr')))
            write(output_unit, '(a)') merge('    ', '  NC', fc(c1)%converged)
        end do
        write(output_unit, '(a)') '  Vuong z (row against column; CLIC-penalized, date-clustered Newey-West; ' &
            //'> 1.96 favors the row):'
        write(output_unit, '(24x,4a12)') 'NAGARCH', 'NAG-range', 'NAG+rEWMA', 'EWMA c+r'
        do c1 = 1, nc
            write(output_unit, '(2x,a22)', advance='no') cname(c1)
            do c2 = 1, nc
                if (c1 == c2) then
                    write(output_unit, '(a12)', advance='no') '-'
                else
                    write(output_unit, '(f12.2)', advance='no') lv_vuong(dat, lc(:, c1), lc(:, c2), &
                        fc(c1)%p_eff - fc(c2)%p_eff)
                end if
            end do
            write(output_unit, '(a)') ''
        end do
    end subroutine range_garch_study

    ! calendar harmonics H = 0..3 with no control and under a NAGARCH factor
    subroutine seasonal_scan()
        integer, parameter :: hmax = 3
        character(len=13), parameter :: fname(2) = [character(len=13) :: 'no control', 'NAGARCH']
        type(lv_spec) :: s1, sh
        type(lv_fit) :: fh(0:hmax), fw
        real(dp) :: clic(0:hmax), lc(dat%n, 0:hmax), gom, gal, gbe, gth, gpe, gga, sm(12), tm
        real(dp), allocatable :: th0(:)
        character(len=8), allocatable :: nm0(:)
        integer :: ifam, h, jj, kk, mo
        character(len=16) :: fam

        s1 = lv_spec()
        s1%student = .not. gaussian
        s1%components = comp
        s1%fix_kappa = kfix > 0
        if (kfix > 0) s1%kappa = kfix
        s1%level = .true.
        if (len_trim(ohlc_path) > 0) write(output_unit, '(a,f7.3,a,f7.3)') 'range proxy: overnight^2 + estimator; ' &
            //'fallback share', dat%range_fallback, ';  mean proxy / mean r^2', dat%range_ratio
        do ifam = 1, 2
            fam = fname(ifam)
            if (ifam == 2 .and. len_trim(ohlc_path) > 0) fam = 'NAGARCH-range'
            do h = 0, hmax
                sh = s1
                sh%nharm = h
                if (ifam == 2) then
                    sh%garch = .true.
                    sh%garch_range = len_trim(ohlc_path) > 0
                end if
                call fit_restart(sh, lv_start(sh, dat), fh(h))
                if (h > 0) then             ! also a warm start from H - 1, new harmonics at 0; keep the better
                    th0 = lv_start(sh, dat)
                    nm0 = lv_names(sh)
                    do jj = 1, size(nm0)
                        do kk = 1, size(fh(h - 1)%names)
                            if (fh(h - 1)%names(kk) == nm0(jj)) th0(jj) = fh(h - 1)%theta(kk)
                        end do
                    end do
                    th0(size(th0) - merge(1, 0, sh%student) - 1:size(th0) - merge(1, 0, sh%student)) = 0
                    call fit_restart(sh, th0, fw)
                    if (fw%loglik > fh(h)%loglik) fh(h) = fw
                end if
                call lv_obs_loglik(sh, fh(h)%theta, dat, lc(:, h))
                clic(h) = -2*fh(h)%loglik + 2*fh(h)%p_eff
            end do
            write(output_unit, '(3a)') 'level model, ', trim(fam), ': calendar harmonics H in log variance; dCLIC against the best H'
            write(output_unit, '(a)', advance='no') '  H        loglik  params   p_eff          CLIC     dCLIC  z vs H=0  z vs H-1'
            if (ifam == 2) write(output_unit, '(a)', advance='no') '  a(1+t^2)   gamma    beta   theta  persist'
            write(output_unit, '(a)') ''
            do h = 0, hmax
                write(output_unit, '(2x,i1,f14.2,i8,f8.2,f14.2,f10.2)', advance='no') h, fh(h)%loglik, &
                    size(fh(h)%theta), fh(h)%p_eff, clic(h), clic(h) - minval(clic)
                if (h > 0) then
                    write(output_unit, '(2f10.2)', advance='no') lv_vuong(dat, lc(:, h), lc(:, 0), &
                        fh(h)%p_eff - fh(0)%p_eff), lv_vuong(dat, lc(:, h), lc(:, h - 1), fh(h)%p_eff - fh(h - 1)%p_eff)
                else
                    write(output_unit, '(20x)', advance='no')
                end if
                if (ifam == 2) then
                    call lv_garch_params(fh(h)%spec, fh(h)%theta, gom, gal, gbe, gth, gpe, gga)
                    write(output_unit, '(2x,3f8.4,f8.3,f9.4)', advance='no') gal*(1 + gth**2), gga, gbe, gth, gpe
                end if
                write(output_unit, '(a)') merge('    ', '  NC', fh(h)%converged)
            end do
            write(output_unit, '(a)') '  seasonal volatility multiplier exp(s/2) at mid-month (geometric year mean 1), ' &
                //'peak/trough; then harmonic z (date-clustered)'
            write(output_unit, '(5x,12a6,a8)') 'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', &
                'Nov', 'Dec', 'pk/tr'
            do h = 1, hmax
                do mo = 1, 12
                    tm = (mo - 0.5_dp)/12
                    sm(mo) = 0
                    do jj = 1, h
                        sm(mo) = sm(mo) + lv_param(fh(h)%spec, fh(h)%theta, cos_name(jj))*cos(twopi_*jj*tm) &
                            + lv_param(fh(h)%spec, fh(h)%theta, sin_name(jj))*sin(twopi_*jj*tm)
                    end do
                end do
                sm = exp(sm/2)
                write(output_unit, '(2x,a,i1,12f6.3,f8.3)', advance='no') 'H', h, sm, maxval(sm)/minval(sm)
                do kk = 1, size(fh(h)%theta)
                    if (fh(h)%names(kk)(1:3) == 'cos' .or. fh(h)%names(kk)(1:3) == 'sin') write(output_unit, '(f6.1)', &
                        advance='no') fh(h)%theta(kk)/fh(h)%se_cluster(kk)
                end do
                write(output_unit, '(a)') ''
            end do
        end do
    end subroutine seasonal_scan

    ! does the calendar seasonal differ by delivery month? (--delivery J)
    subroutine delivery_study()
        character(len=3), parameter :: mname(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', &
            'Oct', 'Nov', 'Dec']
        character(len=32), parameter :: lab(3) = [character(len=32) :: 'calendar seasonal', &
            '+ delivery-month level', '+ delivery x calendar']
        type(lv_spec) :: s1, sm(3)
        type(lv_fit) :: fm(3), fw
        real(dp) :: wsum
        integer, parameter :: nmin = 200
        real(dp) :: clic(3), lc(dat%n, 3), gom, gal, gbe, gth, gpe, gga, v(12, 12), tm, tdm, gm, s2(12, 12)
        real(dp), allocatable :: th0(:)
        character(len=8), allocatable :: nm0(:)
        integer :: cnt(12, 12), cntn(12, 12), dm(dat%n), cm(dat%n), i, m, jj, kk, h, nd, c, im
        logical :: listed(12)
        character(len=16) :: fam

        h = nharm
        if (h <= 0) h = 2
        if (h > 3) error stop '--seasonal must be 1 to 3 with --delivery'
        do i = 1, dat%n
            dm(i) = min(12, max(1, int(modulo(dat%tdel(i), 1.0_dp)*12) + 1))
            cm(i) = min(12, max(1, int(modulo(dat%t(i), 1.0_dp)*12) + 1))
        end do
        cnt = 0
        cntn = 0
        s2 = 0
        do i = 1, dat%n
            cnt(dm(i), cm(i)) = cnt(dm(i), cm(i)) + 1
            if (dat%tau(i) < 0.6_dp) then
                cntn(dm(i), cm(i)) = cntn(dm(i), cm(i)) + 1
                s2(dm(i), cm(i)) = s2(dm(i), cm(i)) + dat%r(i)**2
            end if
        end do
        listed = sum(cnt, dim=2) > 0.01_dp*dat%n
        nd = count(listed)
        write(output_unit, '(a,i0,a)', advance='no') 'delivery months listed (', nd, '):'
        do m = 1, 12
            if (listed(m)) write(output_unit, '(1x,a)', advance='no') mname(m)
        end do
        write(output_unit, '(a)') ''
        if (2*ndel_opt > nd - 1) error stop '--delivery J needs J <= (listed delivery months - 1)/2'

        s1 = lv_spec()
        s1%student = .not. gaussian
        s1%components = comp
        s1%fix_kappa = kfix > 0
        if (kfix > 0) s1%kappa = kfix
        s1%level = .true.
        s1%garch = .true.
        s1%garch_range = len_trim(ohlc_path) > 0
        s1%nharm = h
        fam = merge('NAGARCH-range', 'NAGARCH      ', s1%garch_range)
        sm = s1
        sm(2)%ndel = ndel_opt
        sm(3)%ndel = ndel_opt
        sm(3)%nxh = h
        do im = 1, 3
            call fit_restart(sm(im), lv_start(sm(im), dat), fm(im))
            if (im > 1) then            ! also a warm start from the previous model, new terms at 0; keep the better
                th0 = lv_start(sm(im), dat)
                nm0 = lv_names(sm(im))
                do jj = 1, size(nm0)
                    if (nm0(jj)(1:1) == 'd') th0(jj) = 0
                    do kk = 1, size(fm(im - 1)%names)
                        if (fm(im - 1)%names(kk) == nm0(jj)) th0(jj) = fm(im - 1)%theta(kk)
                    end do
                end do
                call fit_restart(sm(im), th0, fw)
                if (fw%loglik > fm(im)%loglik) fm(im) = fw
            end if
            write(output_unit, '(2x,a,a28,f14.2,a)') 'fitted ', lab(im), fm(im)%loglik, &
                merge('               ', '  (unconverged)', fm(im)%converged)
            flush(output_unit)
            call lv_obs_loglik(sm(im), fm(im)%theta, dat, lc(:, im))
            clic(im) = -2*fm(im)%loglik + 2*fm(im)%p_eff
        end do
        write(output_unit, '(3a,i0,a,i0)') 'level model, ', trim(fam), ', calendar harmonics H = ', h, &
            ', delivery harmonics J = ', ndel_opt
        write(output_unit, '(a)') '  model                             loglik  params   p_eff          CLIC     dCLIC' &
            //'  z vs prev  z vs 1  a(1+t^2)   gamma    beta   theta  persist'
        do im = 1, 3
            write(output_unit, '(2x,a28,f14.2,i8,f8.2,f14.2,f10.2)', advance='no') lab(im), fm(im)%loglik, &
                size(fm(im)%theta), fm(im)%p_eff, clic(im), clic(im) - minval(clic)
            if (im > 1) then
                write(output_unit, '(f11.2,f8.2)', advance='no') lv_vuong(dat, lc(:, im), lc(:, im - 1), &
                    fm(im)%p_eff - fm(im - 1)%p_eff), lv_vuong(dat, lc(:, im), lc(:, 1), fm(im)%p_eff - fm(1)%p_eff)
            else
                write(output_unit, '(19x)', advance='no')
            end if
            call lv_garch_params(fm(im)%spec, fm(im)%theta, gom, gal, gbe, gth, gpe, gga)
            write(output_unit, '(2x,3f8.4,f8.3,f9.4)', advance='no') gal*(1 + gth**2), gga, gbe, gth, gpe
            write(output_unit, '(a)') merge('    ', '  NC', fm(im)%converged)
        end do
        write(output_unit, '(a)') '  delivery-term z (date-clustered), model 3:'
        do kk = 1, size(fm(3)%theta)
            if (fm(3)%names(kk)(1:1) == 'd') write(output_unit, '(4x,a8,f9.4,f7.2)') fm(3)%names(kk), &
                fm(3)%theta(kk), fm(3)%theta(kk)/fm(3)%se_cluster(kk)
        end do

        ! delivery-month level multiplier of model 2 (geometric mean 1 over listed months)
        write(output_unit, '(a)') '  model 2: delivery-month volatility multiplier exp(delta/2), geometric mean 1 ' &
            //'over listed months'
        gm = 0
        do m = 1, 12
            if (.not. listed(m)) cycle
            tdm = (m - 0.5_dp)/12
            v(m, 1) = del_term(fm(2), 0.0_dp, tdm)
            gm = gm + v(m, 1)/nd
        end do
        write(output_unit, '(4x)', advance='no')
        do m = 1, 12
            if (listed(m)) write(output_unit, '(a7)', advance='no') mname(m)
        end do
        write(output_unit, '(/,4x)', advance='no')
        do m = 1, 12
            if (listed(m)) write(output_unit, '(f7.3)', advance='no') exp((v(m, 1) - gm)/2)
        end do
        write(output_unit, '(a)') ''

        ! model 3: multiplier by delivery month (rows) and calendar month
        ! (columns), centered by observation weights; cells with fewer than
        ! nmin returns are blank. Model 1 is centered with the same weights.
        gm = 0
        wsum = 0
        do m = 1, 12
            if (.not. listed(m)) cycle
            tdm = (m - 0.5_dp)/12
            do c = 1, 12
                tm = (c - 0.5_dp)/12
                v(m, c) = cal_term(fm(3), tm) + del_term(fm(3), tm, tdm)
                gm = gm + cnt(m, c)*v(m, c)
                wsum = wsum + cnt(m, c)
            end do
        end do
        gm = gm/wsum
        write(output_unit, '(a,i0,a)') '  model 3: volatility multiplier exp((s(t) + delivery terms)/2) at mid-month, by ' &
            //'delivery month (rows) and calendar month (columns), observation-weighted geometric mean 1 (blank: < ', &
            nmin, ' returns); then pk/tr over the shown cells'
        call month_header()
        do m = 1, 12
            if (.not. listed(m)) cycle
            write(output_unit, '(2x,a3)', advance='no') mname(m)
            do c = 1, 12
                if (cnt(m, c) >= nmin) then
                    write(output_unit, '(f6.2)', advance='no') exp((v(m, c) - gm)/2)
                else
                    write(output_unit, '(6x)', advance='no')
                end if
            end do
            write(output_unit, '(f8.2)') exp((maxval(v(m, :), mask=cnt(m, :) >= nmin) &
                - minval(v(m, :), mask=cnt(m, :) >= nmin))/2)
        end do
        write(output_unit, '(a)') '  model 1 (one seasonal for all delivery months), same weights:'
        write(output_unit, '(2x,a3)', advance='no') 'all'
        gm = 0
        do c = 1, 12
            v(1, c) = cal_term(fm(1), (c - 0.5_dp)/12)
            gm = gm + sum(cnt(:, c))*v(1, c)
        end do
        gm = gm/sum(cnt)
        do c = 1, 12
            write(output_unit, '(f6.2)', advance='no') exp((v(1, c) - gm)/2)
        end do
        write(output_unit, '(f8.2)') exp((maxval(v(1, :)) - minval(v(1, :)))/2)
        write(output_unit, '(a)') '  observations by delivery month and calendar month (all tenors), hundreds'
        call month_header()
        do m = 1, 12
            if (.not. listed(m)) cycle
            write(output_unit, '(2x,a3)', advance='no') mname(m)
            do c = 1, 12
                write(output_unit, '(i6)', advance='no') nint(cnt(m, c)/100.0_dp)
            end do
            write(output_unit, '(a)') ''
        end do
        write(output_unit, '(a)') '  raw annualized volatility (%) of returns with tau < 0.6 by cell (blank: < 200 returns)'
        call month_header()
        do m = 1, 12
            if (.not. listed(m)) cycle
            write(output_unit, '(2x,a3)', advance='no') mname(m)
            do c = 1, 12
                if (cntn(m, c) >= 200) then
                    write(output_unit, '(f6.1)', advance='no') 100*sqrt(252*s2(m, c)/cntn(m, c))
                else
                    write(output_unit, '(6x)', advance='no')
                end if
            end do
            write(output_unit, '(a)') ''
        end do
    end subroutine delivery_study

    subroutine month_header()
        character(len=3), parameter :: mn(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', &
            'Sep', 'Oct', 'Nov', 'Dec']
        integer :: q
        write(output_unit, '(5x)', advance='no')
        do q = 1, 12
            write(output_unit, '(a6)', advance='no') mn(q)
        end do
        write(output_unit, '(a8)') 'pk/tr'
    end subroutine month_header

    real(dp) function cal_term(f, t) result(sv)
        type(lv_fit), intent(in) :: f
        real(dp), intent(in) :: t
        integer :: q
        sv = 0
        do q = 1, f%spec%nharm
            sv = sv + lv_param(f%spec, f%theta, cos_name(q))*cos(twopi_*q*t) &
                + lv_param(f%spec, f%theta, sin_name(q))*sin(twopi_*q*t)
        end do
    end function cal_term

    ! the delivery terms at calendar time t and delivery time td
    real(dp) function del_term(f, t, td) result(sv)
        type(lv_fit), intent(in) :: f
        real(dp), intent(in) :: t, td
        real(dp) :: a, b
        character(len=8) :: nm
        integer :: j, q
        sv = 0
        do j = 1, f%spec%ndel
            write(nm, '(a,i0)') 'dc', j
            a = lv_param(f%spec, f%theta, nm)
            write(nm, '(a,i0)') 'ds', j
            b = lv_param(f%spec, f%theta, nm)
            do q = 1, f%spec%nxh
                write(nm, '(a,i0,a,i0)') 'dc', j, 'c', q
                a = a + lv_param(f%spec, f%theta, nm)*cos(twopi_*q*t)
                write(nm, '(a,i0,a,i0)') 'dc', j, 's', q
                a = a + lv_param(f%spec, f%theta, nm)*sin(twopi_*q*t)
                write(nm, '(a,i0,a,i0)') 'ds', j, 'c', q
                b = b + lv_param(f%spec, f%theta, nm)*cos(twopi_*q*t)
                write(nm, '(a,i0,a,i0)') 'ds', j, 's', q
                b = b + lv_param(f%spec, f%theta, nm)*sin(twopi_*q*t)
            end do
            sv = sv + a*cos(twopi_*j*td) + b*sin(twopi_*j*td)
        end do
    end function del_term

    ! fit, restarting once from the end point if BFGS did not converge
    subroutine fit_restart(sh, th0, f)
        type(lv_spec), intent(in) :: sh
        real(dp), intent(in) :: th0(:)
        type(lv_fit), intent(out) :: f
        type(lv_fit) :: f2

        call lv_fit_model(sh, dat, th0, f, se=.true.)
        if (.not. f%converged) then
            call lv_fit_model(sh, dat, f%theta, f2, se=.true.)
            if (f2%loglik >= f%loglik) f = f2
        end if
    end subroutine fit_restart

    pure function cos_name(j) result(s)
        integer, intent(in) :: j
        character(len=8) :: s
        write(s, '(a,i0)') 'cos', j
    end function cos_name

    pure function sin_name(j) result(s)
        integer, intent(in) :: j
        character(len=8) :: s
        write(s, '(a,i0)') 'sin', j
    end function sin_name

    ! other contract months' EWMA variance against the own EWMA
    subroutine cross_study()
        character(len=26), parameter :: cname(4) = [character(len=26) :: 'own EWMA', 'own + others', &
            'own + shorter, longer', 'others only']
        type(lv_spec) :: s1, sc(4)
        type(lv_fit) :: fc(4)
        real(dp) :: clic(4), lc(dat%n, 4)
        integer :: c1, kk

        write(output_unit, '(a,3f7.3)') 'corr(own, other) log EWMA; corr(own, shorter); corr(own, longer):', &
            corr_where(dat%lew, dat%lew_o, dat%lew_o /= 0), corr_where(dat%lew, dat%lew_s, dat%lew_s /= 0), &
            corr_where(dat%lew, dat%lew_l, dat%lew_l /= 0)
        s1 = lv_spec()
        s1%student = .not. gaussian
        s1%components = comp
        s1%nharm = nharm
        s1%fix_kappa = kfix > 0
        if (kfix > 0) s1%kappa = kfix
        s1%level = .true.
        sc = s1
        sc(1:3)%ewma = .true.
        sc(2)%other = 1
        sc(3)%other = 2
        sc(4)%other = 1
        do c1 = 1, 4
            call lv_fit_model(sc(c1), dat, lv_start(sc(c1), dat), fc(c1), se=.true.)
            call lv_obs_loglik(sc(c1), fc(c1)%theta, dat, lc(:, c1))
            clic(c1) = -2*fc(c1)%loglik + 2*fc(c1)%p_eff
        end do
        write(output_unit, '(a,f5.3,a)') 'level model with EWMA terms (decay ', dat%lam_ew, '); dCLIC against the best:'
        write(output_unit, '(a)') '  EWMA terms                      loglik  params   p_eff          CLIC     dCLIC  ' &
            //'loadings (se date-clustered)'
        do c1 = 1, 4
            write(output_unit, '(2x,a26,f14.2,i6,f9.2,f14.2,f10.2,2x)', advance='no') cname(c1), fc(c1)%loglik, &
                size(fc(c1)%theta), fc(c1)%p_eff, clic(c1), clic(c1) - minval(clic)
            do kk = 1, size(fc(c1)%theta)
                if (fc(c1)%names(kk)(1:4) == 'phi_' .or. fc(c1)%names(kk)(1:4) == 'psi_') write(output_unit, &
                    '(a,f7.3,a,f6.3,a)', advance='no') trim(fc(c1)%names(kk))//' ', fc(c1)%theta(kk), ' (', &
                    fc(c1)%se_cluster(kk), ')  '
            end do
            write(output_unit, '(a)') merge('    ', '  NC', fc(c1)%converged)
        end do
        write(output_unit, '(a,f7.2)') '  Vuong z, others only against own only (CLIC-penalized):', &
            lv_vuong(dat, lc(:, 4), lc(:, 1), fc(4)%p_eff - fc(1)%p_eff)
    end subroutine cross_study

    pure real(dp) function corr_where(x, y, mask) result(c)
        real(dp), intent(in) :: x(:), y(:)
        logical, intent(in) :: mask(:)
        real(dp) :: mx, my, n

        n = count(mask)
        c = 0
        if (n < 2) return
        mx = sum(x, mask=mask)/n
        my = sum(y, mask=mask)/n
        c = sum((x - mx)*(y - my), mask=mask)/sqrt(sum((x - mx)**2, mask=mask)*sum((y - my)**2, mask=mask))
    end function corr_where

    ! weekend and weekday effects: binned ratios, then the level model with
    ! calendar terms compared by CLIC
    subroutine calendar_study()
        integer, parameter :: ns = 5, nr = 7
        character(len=4), parameter :: sname(ns) = ['all ', 'DJF ', 'MAM ', 'JJA ', 'SON ']
        character(len=12), parameter :: rname(nr) = [character(len=12) :: 'Tue (1 day)', 'Wed (1 day)', 'Thu (1 day)', &
            'Fri (1 day)', '2 days', '3 days (wknd)', '4+ days']
        integer, parameter :: clo(nr) = [2, 3, 4, 5, 6, 7, 8], chi(nr) = [2, 3, 4, 5, 6, 7, 8]
        character(len=22), parameter :: cname(4) = [character(len=22) :: 'no calendar terms', '+ weekend', &
            '+ weekend, weekdays', '+ weekend seasonal']
        logical :: mon(12, ns), mm(12)
        real(dp) :: rat(ns), rb(max(nb, 1)), clic(4), dl, se
        integer :: ir, is, nobs, ndum, kk, c1, m, kw
        type(lv_spec) :: s1, sc(4)
        type(lv_fit) :: fc(4)

        mon = .false.
        mon(:, 1) = .true.
        mon([12, 1, 2], 2) = .true.
        mon([3, 4, 5], 3) = .true.
        mon([6, 7, 8], 4) = .true.
        mon([9, 10, 11], 5) = .true.
        write(output_unit, '(a)') 'mean squared return relative to all one-day returns, by season (count over all ' &
            //'months); 1 = variance in trading time, 3 = a weekend in calendar time:'
        write(output_unit, '(a16,5a9,a10)') 'return', sname, 'returns'
        do ir = 1, nr
            do is = 1, ns
                call lv_cal_ratio(dat, clo(ir), chi(ir), mon(:, is), rat(is), nobs)
                if (is == 1) kk = nobs
            end do
            write(output_unit, '(2x,a14,5f9.3,i10)') rname(ir), rat, kk
        end do
        if (nb > 0) then
            write(output_unit, '(a,i0,a)') 'multi-day returns (2+ days) relative to one-day, with block-bootstrap 90% ' &
                //'interval (', nb, ' replications):'
            do is = 1, ns
                call lv_cal_ratio(dat, 6, 8, mon(:, is), rat(is), nobs)
                do kk = 1, nb
                    call lv_cal_ratio(dat, 6, 8, mon(:, is), rb(kk), ndum, w(:, kk))
                end do
                write(output_unit, '(2x,a4,3f9.3,i10)') sname(is), rat(is), quantile(rb(1:nb), 0.05_dp), &
                    quantile(rb(1:nb), 0.95_dp), nobs
            end do
            write(output_unit, '(a)') 'by calendar month (multi-day / one-day, 90% interval):'
            do m = 1, 12
                mm = .false.
                mm(m) = .true.
                call lv_cal_ratio(dat, 6, 8, mm, dl, nobs)
                do kk = 1, nb
                    call lv_cal_ratio(dat, 6, 8, mm, rb(kk), ndum, w(:, kk))
                end do
                write(output_unit, '(2x,i4,3f9.3,i10)') m, dl, quantile(rb(1:nb), 0.05_dp), quantile(rb(1:nb), &
                    0.95_dp), nobs
            end do
        end if

        s1 = lv_spec()
        s1%student = .not. gaussian
        s1%components = comp
        s1%nharm = nharm
        s1%fix_kappa = kfix > 0
        if (kfix > 0) s1%kappa = kfix
        s1%level = .true.
        s1%ewma = use_ewma
        s1%ewma_fit = fit_lam
        s1%garch = use_garch
        s1%sym = use_sym
        sc = s1
        sc(2)%weekend = .true.
        sc(3)%weekend = .true.
        sc(3)%weekday = .true.
        sc(4)%weekend = .true.
        sc(4)%weekday = .true.
        sc(4)%nwk = max(ncal, 1)
        do c1 = 1, 4
            call lv_fit_model(sc(c1), dat, lv_start(sc(c1), dat), fc(c1), se=.true.)
            clic(c1) = -2*fc(c1)%loglik + 2*fc(c1)%p_eff
        end do
        write(output_unit, '(3a)') 'level model', trim(merge(', EWMA control   ', '                 ', use_ewma)), &
            trim(merge(merge(', GARCH control  ', ', NAGARCH control', use_sym), '                 ', use_garch))
        write(output_unit, '(a)') '  calendar terms              loglik  params   p_eff          CLIC     dCLIC'
        do c1 = 1, 4
            write(output_unit, '(2x,a22,f14.2,i6,f9.2,f14.2,f10.2,a)') cname(c1), fc(c1)%loglik, size(fc(c1)%theta), &
                fc(c1)%p_eff, clic(c1), clic(c1) - minval(clic), merge('    ', '  NC', fc(c1)%converged)
        end do
        do c1 = 2, 4
            write(output_unit, '(a,a)') '  calendar estimates, ', trim(cname(c1))//' (name, estimate, se date-clustered):'
            kw = 0
            do kk = 1, size(fc(c1)%theta)
                if (fc(c1)%names(kk)(1:3) == 'wd_' .or. fc(c1)%names(kk)(1:2) == 'wk') then
                    write(output_unit, '(4x,a8,2f11.4)') fc(c1)%names(kk), fc(c1)%theta(kk), fc(c1)%se_cluster(kk)
                    if (fc(c1)%names(kk) == 'wkend') kw = kk
                end if
            end do
            se = fc(c1)%se_cluster(kw)
            write(output_unit, '(4x,a,f7.3,a,2f7.3,a)') 'weekend variance ratio exp(delta_0)', exp(fc(c1)%theta(kw)), &
                '  (', exp(fc(c1)%theta(kw) - 1.645_dp*se), exp(fc(c1)%theta(kw) + 1.645_dp*se), ')'
        end do
        write(output_unit, '(a)') '  fitted weekend variance ratio exp(delta(t)) by month (mid-month), '//trim(cname(4))//':'
        write(output_unit, '(4x,12i6)') [(m, m = 1, 12)]
        write(output_unit, '(4x,12f6.2)') [(exp(lv_weekend_log(sc(4), fc(4)%theta, (m - 0.5_dp)/12)), m = 1, 12)]
    end subroutine calendar_study

    ! main level model: bootstrap and fitted volatility by d
    subroutine report_main()
        type(lv_fit) :: f
        type(lv_spec) :: s0
        integer :: k2, jj, nok
        real(dp) :: ds, dv(9), tv(2), sl
        character(len=8) :: nm(size(fit(imain)%theta))
        character(len=10), parameter :: dname(5) = ['d*        ', 'ratio-0.5s', 'ratio+0.5s', 'ratio-0.5l', &
            'ratio+0.5l']

        f = fit(imain)
        s0 = f%spec
        s0%nharm = 0           ! seasonal at its average (zero) in the tables
        nm = f%names
        sl = 0
        if (nb > 0) then
            allocate(bpar(size(f%theta) + 5, nb))
            nok = 0
            do k2 = 1, nb
                call lv_fit_model(f%spec, dat, f%theta, bf, wdate=w(:, k2))
                bpar(1:size(f%theta), k2) = bf%theta
                call derived(bf, bpar(size(f%theta) + 1:, k2))
                if (bf%converged) nok = nok + 1
            end do
            write(output_unit, '(a,i1,a,i0,a,i0,a,i0,a)') 'model ', imain, ': block bootstrap, ', nb, &
                ' replications (', nok, ' converged), blocks of ', blk, ' dates'
            write(output_unit, '(a)') '    name      estimate   se(boot)      5%         95%'
            do jj = 1, size(f%theta)
                write(output_unit, '(4x,a8,4f11.5)') nm(jj), f%theta(jj), sd(bpar(jj, :)), quantile(bpar(jj, :), &
                    0.05_dp), quantile(bpar(jj, :), 0.95_dp)
            end do
        end if
        call derived(f, dv(1:5))
        write(output_unit, '(a)') 'derived: d* = -a/(2b) (minimum variance; NaN if b <= 0), and volatility at d = -0.5 ' &
            //'and +0.5 relative to d = 0, at tau = 0.1 and 1 year:'
        write(output_unit, '(a)') '             estimate        5%        95%'
        do jj = 1, 5
            if (nb > 0) then
                write(output_unit, '(2x,a10,3f11.3)') dname(jj), dv(jj), quantile(bpar(size(f%theta) + jj, :), 0.05_dp), &
                    quantile(bpar(size(f%theta) + jj, :), 0.95_dp)
            else
                write(output_unit, '(2x,a10,f11.3)') dname(jj), dv(jj)
            end if
        end do
        write(output_unit, '(a)') 'fitted annualized volatility (%) by d (seasonal, EWMA or NAGARCH component at their averages):'
        write(output_unit, '(a,9f7.2)') '      d    ', [(-0.8_dp + 0.2_dp*(jj - 1), jj = 1, 9)]
        tv = [0.1_dp, 1.0_dp]
        do k2 = 1, 2
            do jj = 1, 9
                ds = -0.8_dp + 0.2_dp*(jj - 1)
                dv(jj) = 100*sqrt(252*exp(lv_logh(s0, f%theta, tv(k2), ds, sl, 0.0_dp)))
            end do
            write(output_unit, '(a,f4.1,a,9f7.2)') '  tau ', tv(k2), '  ', dv
        end do
    end subroutine report_main

    ! d*, and vol(d = -0.5)/vol(0), vol(+0.5)/vol(0) at tau 0.1 and 1
    subroutine derived(f, out)
        type(lv_fit), intent(in) :: f
        real(dp), intent(out) :: out(5)
        real(dp) :: a, b, h0

        a = lv_param(f%spec, f%theta, 'a')
        b = lv_param(f%spec, f%theta, 'b')
        out(1) = ieee_value(0.0_dp, ieee_quiet_nan)
        if (b > 0) out(1) = -a/(2*b)
        h0 = lv_logh(f%spec, f%theta, 0.1_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        out(2) = exp(0.5_dp*(lv_logh(f%spec, f%theta, 0.1_dp, -0.5_dp, 0.0_dp, 0.0_dp) - h0))
        out(3) = exp(0.5_dp*(lv_logh(f%spec, f%theta, 0.1_dp, 0.5_dp, 0.0_dp, 0.0_dp) - h0))
        h0 = lv_logh(f%spec, f%theta, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        out(4) = exp(0.5_dp*(lv_logh(f%spec, f%theta, 1.0_dp, -0.5_dp, 0.0_dp, 0.0_dp) - h0))
        out(5) = exp(0.5_dp*(lv_logh(f%spec, f%theta, 1.0_dp, 0.5_dp, 0.0_dp, 0.0_dp) - h0))
    end subroutine derived

    real(dp) function sd(x)
        real(dp), intent(in) :: x(:)
        real(dp) :: m

        m = sum(x)/size(x)
        sd = sqrt(sum((x - m)**2)/max(size(x) - 1, 1))
    end function sd
end program commodity_level_vol

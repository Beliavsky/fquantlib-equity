! Does the correlation of two futures contracts on the same commodity depend
! on their delivery months? Daily returns of adjacent panel columns (default
! the 1st-2nd and 2nd-3rd nearby contracts) are standardized by a fitted
! volatility model, and the correlation of each pair is modeled in Fisher z.
!
! usage: commodity_corr panel.txt [--pairs 1-2,2-3 | --adjacent K] [--vol lv|ewma] [--seasonal H]
!            [--no-dyn] [--dyn-lambda L] [--gaussian] [--tau-min T] [--window W]
!            [--start-years Y] [--slope-col K]
!
! panel.txt is a daily panel from tools/futures_panel.py --daily; --adjacent
! K uses the pairs 1-2, 2-3, ..., (K-1)-K, so that with K about a year of
! contracts each delivery pair is seen in every calendar month. Returns
! are those of qf_level_vol's lv_build: same-contract daily log returns (roll
! days, returns with tau < T years, default 0.02, and those next to missing
! prices dropped), from Y years (default 2) after the first date.
!
! Standardization (--vol): lv (the default) fits the level-volatility model
! with a NAGARCH factor, 2 calendar harmonics and the delivery-month level
! terms (J = 2, or fewer when few months are listed) to the used columns and
! divides each return by its conditional volatility; ewma divides by the
! RiskMetrics EWMA volatility of the same column (decay 0.94).
!
! The correlation of the standardized returns e1 (the nearer contract) and
! e2 of a pair on a date is rho = tanh(z), with
!   z = base + calendar + delivery terms,
!   base = c + b_gap (T2 - T1) + b_tau log tau1 + phi dyn,
! where T1, T2 are the delivery times, tau1 the nearer contract's years to
! expiry and dyn the centered Fisher z of a pooled EWMA correlation of all
! pairs through the previous day (decay L, default 0.99; --no-dyn drops it),
! a slow control for the correlation regime. Models:
!   1. base;
!   2. + H calendar harmonics (default 2);
!   3. + a level for each delivery pair (the nearer contract's delivery
!      month: one intercept per listed month replaces c and b_gap);
!   4. + a calendar seasonal for each delivery pair (H harmonics each).
! Errors are bivariate standardized Student-t (Gaussian with --gaussian);
! the pairs of a date are treated as independent (composite likelihood) and
! inference is date-clustered: CLIC = -2 loglik + 2 tr(J H^-1) and Vuong z
! with Newey-West weights.
!
! Prints: the correlation of raw and standardized returns by delivery pair
! with model 3's fitted correlation (averaged over the pair's returns); the
! model comparison; model 3's pair levels with their date-clustered standard
! errors; and the standardized correlation by pair and calendar month next to
! model 4's fit (averaged over the cell's returns).
module commodity_corr_m
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_level_vol
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none

    type :: cspec
        logical :: dmy = .false., cal = .false., inter = .false., gap = .false., dyn = .false., student = .true.
        integer :: nharm = 0, nm = 0
    end type cspec

    type :: cfit
        type(cspec) :: sp
        real(dp), allocatable :: th(:), se(:)
        real(dp) :: loglik = 0, p_eff = 0
        logical :: converged = .false.
    end type cfit

    real(dp), parameter :: twopi = 6.283185307179586_dp, pi = 3.141592653589793_dp
    character(len=3), parameter :: mname(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', &
        'Oct', 'Nov', 'Dec']
    character(len=512) :: path, arg, pairstr, volmode
    type(s97_panel) :: pn
    type(lv_data) :: dat
    integer :: na, i, k, nharm, kslope, np, nobs, nd, mlist(12), nm, jv, m, far(12)
    integer, allocatable :: pa(:), pb(:), cols(:)
    real(dp) :: tau_min, window, start_years, dlam
    logical :: ok, use_dyn, gaussian, gap_varies
    ! standardized returns by date index and panel column
    real(dp), allocatable :: es(:, :), rs(:, :), tds(:, :), taus(:, :), ts(:)
    ! pair observations
    real(dp), allocatable :: e1(:), e2(:), r1(:), r2(:), ltau(:), gap(:), dyn(:), tcal(:), hc(:, :), hs(:, :)
    integer, allocatable :: pdate(:), pm1(:), pm2(:), pk(:), pcm(:)
    type(cfit) :: fm(4)
    type(cspec) :: cur_sp                 ! the model being fitted (objective)
    real(dp), allocatable :: lc(:, :)

contains

    subroutine run()
    na = command_argument_count()
    if (na < 1) then
        write(error_unit, '(a)') 'usage: commodity_corr panel.txt [--pairs 1-2,2-3] [--vol lv|ewma] [--seasonal H] ' &
            //'[--no-dyn] [--dyn-lambda L] [--gaussian] [--tau-min T] [--window W] [--start-years Y] [--slope-col K]'
        error stop 1
    end if
    call get_command_argument(1, path)
    pairstr = '1-2,2-3'
    volmode = 'lv'
    nharm = 2
    use_dyn = .true.
    dlam = 0.99_dp
    gaussian = .false.
    tau_min = 0.02_dp
    window = 5
    start_years = 2
    kslope = 4
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--no-dyn')
            use_dyn = .false.
            i = i + 1
            cycle
        case ('--gaussian')
            gaussian = .true.
            i = i + 1
            cycle
        case ('--pairs')
            call get_command_argument(i + 1, pairstr)
        case ('--adjacent')
            call get_command_argument(i + 1, arg)
            read(arg, *) k
            pairstr = ''
            do m = 1, k - 1
                write(arg, '(i0,a,i0)') m, '-', m + 1
                if (m > 1) pairstr = trim(pairstr)//','
                pairstr = trim(pairstr)//trim(arg)
            end do
        case ('--vol')
            call get_command_argument(i + 1, volmode)
        case ('--seasonal')
            call get_command_argument(i + 1, arg)
            read(arg, *) nharm
        case ('--dyn-lambda')
            call get_command_argument(i + 1, arg)
            read(arg, *) dlam
        case ('--tau-min')
            call get_command_argument(i + 1, arg)
            read(arg, *) tau_min
        case ('--window')
            call get_command_argument(i + 1, arg)
            read(arg, *) window
        case ('--start-years')
            call get_command_argument(i + 1, arg)
            read(arg, *) start_years
        case ('--slope-col')
            call get_command_argument(i + 1, arg)
            read(arg, *) kslope
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    if (nharm < 0 .or. nharm > 3) error stop '--seasonal must be 0 to 3'
    if (volmode /= 'lv' .and. volmode /= 'ewma') error stop '--vol must be lv or ewma'

    call s97_read_panel(path, pn, ok)
    if (.not. ok) error stop 'cannot read the panel'
    call parse_pairs(pairstr, pa, pb)
    np = size(pa)
    if (any(pa < 1) .or. any(pb > pn%m) .or. any(pa >= pb)) error stop 'bad --pairs'
    if (kslope < 2 .or. kslope > pn%m) error stop 'bad --slope-col'
    call used_columns(pa, pb, cols)
    call lv_build(pn, cols, window, kslope, start_years, tau_min, dat)
    if (dat%n < 100) error stop 'too few returns'
    write(output_unit, '(3a)') 'panel ', trim(path)
    write(output_unit, '(a,i0,a,i0,5a)') 'returns ', dat%n, ' on ', dat%ndates, ' dates (', dat%date_str(1), ' to ', &
        dat%date_str(dat%ndates), ')'

    call standardize()
    call build_pairs()
    write(output_unit, '(a,i0,a,i0,a)', advance='no') 'pairs ', nobs, ' on ', nd, ' dates; delivery months listed:'
    do m = 1, 12
        if (mlist(m) > 0) write(output_unit, '(1x,a)', advance='no') mname(m)
    end do
    write(output_unit, '(a)') ''
    call raw_by_pair()
    call fit_all()
    call report()

    end subroutine run


    subroutine parse_pairs(s0, a, b)
        character(len=*), intent(in) :: s0
        integer, allocatable, intent(out) :: a(:), b(:)
        character(len=len(s0)) :: s, tok
        integer :: p, q

        s = s0
        allocate(a(0), b(0))
        do while (len_trim(s) > 0)
            p = index(s, ',')
            if (p == 0) then
                tok = s
                s = ''
            else
                tok = s(1:p - 1)
                s = s(p + 1:)
            end if
            q = index(tok, '-')
            if (q == 0) error stop 'pairs are written a-b'
            a = [a, 0]
            b = [b, 0]
            read(tok(1:q - 1), *) a(size(a))
            read(tok(q + 1:), *) b(size(b))
        end do
    end subroutine parse_pairs

    subroutine used_columns(a, b, c)
        integer, intent(in) :: a(:), b(:)
        integer, allocatable, intent(out) :: c(:)
        integer :: j

        allocate(c(0))
        do j = 1, maxval(b)
            if (any(a == j) .or. any(b == j)) c = [c, j]
        end do
    end subroutine used_columns

    ! the delivery month (1-12) of a delivery time
    elemental integer function month_of(t) result(mo)
        real(dp), intent(in) :: t
        mo = min(12, max(1, int(modulo(t, 1.0_dp)*12) + 1))
    end function month_of

    ! standardized returns es(date, column) from the chosen volatility model
    subroutine standardize()
        type(lv_spec) :: sv
        type(lv_fit) :: fv
        real(dp), allocatable :: hv(:), lo(:)
        integer :: cnt(12), dlist, nfl, c
        real(dp) :: omg, alp, bet, tht, per, hmed
        logical, allocatable :: msk(:)

        allocate(es(dat%ndates, pn%m), rs(dat%ndates, pn%m), tds(dat%ndates, pn%m), taus(dat%ndates, pn%m), &
            ts(dat%ndates))
        es = ieee_value(0.0_dp, ieee_quiet_nan)
        rs = es
        tds = es
        taus = es
        allocate(hv(dat%n), lo(dat%n))
        if (volmode == 'lv') then
            cnt = 0
            do k = 1, dat%n
                cnt(month_of(dat%tdel(k))) = cnt(month_of(dat%tdel(k))) + 1
            end do
            dlist = count(cnt > 0.01_dp*dat%n)
            jv = min(2, (dlist - 1)/2)
            sv%level = .true.
            sv%garch = .true.
            sv%nharm = 2
            sv%ndel = jv
            call lv_fit_model(sv, dat, lv_start(sv, dat), fv)
            if (.not. fv%converged) call lv_fit_model(sv, dat, fv%theta, fv)
            call lv_obs_loglik(sv, fv%theta, dat, lo, hv)
            call lv_garch_params(sv, fv%theta, omg, alp, bet, tht, per)
            write(output_unit, '(a,i0,a,f12.2,a,2f8.4,f8.3,f9.4,a)') 'volatility: level model with NAGARCH, H = 2, ' &
                //'delivery J = ', jv, ', loglik', fv%loglik, ', a(1+t^2) beta theta persist', alp*(1 + tht**2), bet, &
                tht, per, merge('              ', ' (unconverged)', fv%converged)
        else
            hv = exp(dat%lew + dat%lew_mean)
            write(output_unit, '(a)') 'volatility: RiskMetrics EWMA (0.94) of each column'
        end if
        ! floor each column's variance at 1/16 of its median (volatility at a
        ! quarter of its median): stale prices of thinly traded far
        ! contracts collapse the EWMA and blow up the next standardized return
        nfl = 0
        do c = 1, pn%m
            msk = dat%tenor == c
            if (count(msk) == 0) cycle
            hmed = median(pack(hv, msk))
            do k = 1, dat%n
                if (msk(k) .and. hv(k) < hmed/16) then
                    hv(k) = hmed/16
                    nfl = nfl + 1
                end if
            end do
        end do
        write(output_unit, '(a,i0,a,f6.3,a)') 'variance floored (1/16 of the column median) for ', nfl, ' returns (', &
            100.0_dp*nfl/dat%n, '%)'
        do k = 1, dat%n
            es(dat%date(k), dat%tenor(k)) = dat%r(k)/sqrt(hv(k))
            rs(dat%date(k), dat%tenor(k)) = dat%r(k)
            tds(dat%date(k), dat%tenor(k)) = dat%tdel(k)
            taus(dat%date(k), dat%tenor(k)) = dat%tau(k)
            ts(dat%date(k)) = dat%t(k)
        end do
        write(output_unit, '(a,f7.4)') 'mean squared standardized return ', sum(dat%r**2/hv)/dat%n
    end subroutine standardize

    real(dp) function median(x) result(md)
        real(dp), intent(in) :: x(:)
        real(dp) :: y(size(x)), t
        integer :: a, b, n, q
        y = x
        n = size(y)
        b = n/2                               ! Shell sort
        do while (b > 0)
            do a = b + 1, n
                t = y(a)
                q = a
                do while (q > b)
                    if (y(q - b) <= t) exit
                    y(q) = y(q - b)
                    q = q - b
                end do
                y(q) = t
            end do
            b = b/2
        end do
        md = y((n + 1)/2)
    end function median

    ! pair observations, the listed delivery months and the pooled EWMA correlation
    subroutine build_pairs()
        integer :: d, p, n, cnt(12), j, nn, c2(12, 12), gm_(12, 24), g, ndrop
        real(dp) :: q11, q12, q22, s11, s12, s22, w, z0
        integer :: ninit

        n = 0
        do d = 1, dat%ndates
            do p = 1, np
                if (.not. ieee_is_nan(es(d, pa(p))) .and. .not. ieee_is_nan(es(d, pb(p)))) n = n + 1
            end do
        end do
        allocate(e1(n), e2(n), r1(n), r2(n), ltau(n), gap(n), dyn(n), tcal(n), pdate(n), pm1(n), pm2(n), pk(n), pcm(n))
        nobs = 0
        cnt = 0
        do d = 1, dat%ndates
            do p = 1, np
                if (ieee_is_nan(es(d, pa(p))) .or. ieee_is_nan(es(d, pb(p)))) cycle
                nobs = nobs + 1
                e1(nobs) = es(d, pa(p))
                e2(nobs) = es(d, pb(p))
                r1(nobs) = rs(d, pa(p))
                r2(nobs) = rs(d, pb(p))
                ltau(nobs) = log(taus(d, pa(p)))
                gap(nobs) = tds(d, pb(p)) - tds(d, pa(p))
                tcal(nobs) = ts(d)
                pdate(nobs) = d
                pm1(nobs) = month_of(tds(d, pa(p)))
                pm2(nobs) = month_of(tds(d, pb(p)))
                pcm(nobs) = month_of(ts(d))
                cnt(pm1(nobs)) = cnt(pm1(nobs)) + 1
            end do
        end do
        ! keep only pairs whose gap (in whole months) is the usual one for
        ! the nearer month: a missing contract would otherwise pair
        ! contracts months apart
        gm_ = 0
        do j = 1, nobs
            g = min(24, max(1, nint(12*gap(j))))
            gm_(pm1(j), g) = gm_(pm1(j), g) + 1
        end do
        ndrop = 0
        nn = 0
        do j = 1, nobs
            g = min(24, max(1, nint(12*gap(j))))
            if (g /= maxloc(gm_(pm1(j), :), dim=1)) then
                ndrop = ndrop + 1
                cnt(pm1(j)) = cnt(pm1(j)) - 1
                cycle
            end if
            nn = nn + 1
            e1(nn) = e1(j)
            e2(nn) = e2(j)
            r1(nn) = r1(j)
            r2(nn) = r2(j)
            ltau(nn) = ltau(j)
            gap(nn) = gap(j)
            tcal(nn) = tcal(j)
            pdate(nn) = pdate(j)
            pm1(nn) = pm1(j)
            pm2(nn) = pm2(j)
            pcm(nn) = pcm(j)
        end do
        nobs = nn
        write(output_unit, '(a,i0,a)') 'pairs dropped for an unusual gap (a missing contract between): ', ndrop
        ! listed months: at least 1% of the pairs; drop the rest
        mlist = 0
        nm = 0
        do m = 1, 12
            if (cnt(m) > 0.01_dp*nobs) then
                nm = nm + 1
                mlist(m) = nm
            end if
        end do
        nn = 0
        do j = 1, nobs
            if (mlist(pm1(j)) == 0) cycle
            nn = nn + 1
            e1(nn) = e1(j)
            e2(nn) = e2(j)
            r1(nn) = r1(j)
            r2(nn) = r2(j)
            ltau(nn) = ltau(j)
            gap(nn) = gap(j)
            tcal(nn) = tcal(j)
            pdate(nn) = pdate(j)
            pm1(nn) = pm1(j)
            pm2(nn) = pm2(j)
            pcm(nn) = pcm(j)
        end do
        nobs = nn
        e1 = e1(1:nobs)
        e2 = e2(1:nobs)
        r1 = r1(1:nobs)
        r2 = r2(1:nobs)
        ltau = ltau(1:nobs)
        gap = gap(1:nobs)
        tcal = tcal(1:nobs)
        pdate = pdate(1:nobs)
        pm1 = pm1(1:nobs)
        pm2 = pm2(1:nobs)
        pcm = pcm(1:nobs)
        pk = mlist(pm1)
        ! renumber dates 1..nd
        nd = 0
        d = 0
        do j = 1, nobs
            if (pdate(j) /= d) then
                d = pdate(j)
                nd = nd + 1
            end if
            pdate(j) = nd
        end do
        ! the far month most often paired with each nearer month (for labels)
        c2 = 0
        do j = 1, nobs
            c2(pm1(j), pm2(j)) = c2(pm1(j), pm2(j)) + 1
        end do
        call set_labels(c2)
        gap_varies = (maxval(gap) - minval(gap)) > 0.02_dp
        ! calendar harmonics
        allocate(hc(3, nobs), hs(3, nobs))
        do k = 1, 3
            hc(k, :) = cos(twopi*k*tcal)
            hs(k, :) = sin(twopi*k*tcal)
        end do
        ! pooled EWMA correlation through the previous date
        ninit = min(250, nobs)
        q11 = sum(e1(1:ninit)**2)/ninit
        q22 = sum(e2(1:ninit)**2)/ninit
        q12 = sum(e1(1:ninit)*e2(1:ninit))/ninit
        j = 1
        do while (j <= nobs)
            d = pdate(j)
            z0 = atanh(max(-0.999_dp, min(0.999_dp, q12/sqrt(q11*q22))))
            s11 = 0
            s12 = 0
            s22 = 0
            w = 0
            k = j
            do while (k <= nobs)
                if (pdate(k) /= d) exit
                dyn(k) = z0
                s11 = s11 + e1(k)**2
                s22 = s22 + e2(k)**2
                s12 = s12 + e1(k)*e2(k)
                w = w + 1
                k = k + 1
            end do
            q11 = dlam*q11 + (1 - dlam)*s11/w
            q22 = dlam*q22 + (1 - dlam)*s22/w
            q12 = dlam*q12 + (1 - dlam)*s12/w
            j = k
        end do
        dyn = dyn - sum(dyn)/nobs
    end subroutine build_pairs

    subroutine set_labels(c2)
        integer, intent(in) :: c2(12, 12)
        integer :: q
        do q = 1, 12
            far(q) = maxloc(c2(q, :), dim=1)
        end do
    end subroutine set_labels

    function pair_label(m1) result(s)
        integer, intent(in) :: m1
        character(len=7) :: s
        s = mname(m1)//'/'//mname(far(m1))
    end function pair_label

    ! correlation of x and y
    pure real(dp) function corr(x, y) result(c)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my
        mx = sum(x)/size(x)
        my = sum(y)/size(y)
        c = sum((x - mx)*(y - my))/sqrt(sum((x - mx)**2)*sum((y - my)**2))
    end function corr

    subroutine raw_by_pair()
        write(output_unit, '(a,f6.3,a,f6.3)') 'all pairs: correlation of raw returns', corr(r1, r2), &
            ', of standardized returns', corr(e1, e2)
    end subroutine raw_by_pair

    ! ---------------------------------------------------------------- model

    pure integer function nparam(sp) result(n)
        type(cspec), intent(in) :: sp
        n = merge(sp%nm, 1, sp%dmy) + merge(1, 0, sp%gap .and. .not. sp%dmy) + 1 + merge(1, 0, sp%dyn) &
            + merge(2*sp%nharm, 0, sp%cal .and. .not. sp%inter) + merge(2*sp%nharm*sp%nm, 0, sp%inter) &
            + merge(1, 0, sp%student)
    end function nparam

    function pnames(sp) result(nm_)
        type(cspec), intent(in) :: sp
        character(len=10) :: nm_(nparam(sp))
        integer :: k0, q, h

        k0 = 0
        if (sp%dmy) then
            do q = 1, 12
                if (mlist(q) == 0) cycle
                nm_(k0 + mlist(q)) = 'c_'//mname(q)
            end do
            k0 = k0 + sp%nm
        else
            k0 = k0 + 1
            nm_(k0) = 'c'
            if (sp%gap) then
                k0 = k0 + 1
                nm_(k0) = 'b_gap'
            end if
        end if
        k0 = k0 + 1
        nm_(k0) = 'b_logtau'
        if (sp%dyn) then
            k0 = k0 + 1
            nm_(k0) = 'phi_dyn'
        end if
        if (sp%cal .and. .not. sp%inter) then
            do h = 1, sp%nharm
                write(nm_(k0 + 1), '(a,i0)') 'cos', h
                write(nm_(k0 + 2), '(a,i0)') 'sin', h
                k0 = k0 + 2
            end do
        end if
        if (sp%inter) then
            do q = 1, 12
                if (mlist(q) == 0) cycle
                do h = 1, sp%nharm
                    write(nm_(k0 + 1), '(a,i0,a)') 'cos', h, '_'//mname(q)
                    write(nm_(k0 + 2), '(a,i0,a)') 'sin', h, '_'//mname(q)
                    k0 = k0 + 2
                end do
            end do
        end if
        if (sp%student) nm_(k0 + 1) = 'lognu_2'
    end function pnames

    ! Fisher z of observation j (calendar month override cm > 0 evaluates the
    ! seasonal at mid-month cm with the observation's other values)
    pure real(dp) function zval(sp, th, j, lt, cmid) result(z)
        type(cspec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        integer, intent(in) :: j
        real(dp), intent(in), optional :: lt, cmid
        real(dp) :: c(3), s(3), ltj
        integer :: k0, h, q

        if (present(cmid)) then
            do h = 1, 3
                c(h) = cos(twopi*h*cmid)
                s(h) = sin(twopi*h*cmid)
            end do
        else
            c = hc(:, j)
            s = hs(:, j)
        end if
        ltj = ltau(j)
        if (present(lt)) ltj = lt
        q = pk(j)
        if (sp%dmy) then
            z = th(q)
            k0 = sp%nm
        else
            z = th(1)
            k0 = 1
            if (sp%gap) then
                k0 = k0 + 1
                z = z + th(k0)*gap(j)
            end if
        end if
        k0 = k0 + 1
        z = z + th(k0)*ltj
        if (sp%dyn) then
            k0 = k0 + 1
            if (.not. present(cmid)) z = z + th(k0)*dyn(j)
        end if
        if (sp%cal .and. .not. sp%inter) then
            do h = 1, sp%nharm
                z = z + th(k0 + 1)*c(h) + th(k0 + 2)*s(h)
                k0 = k0 + 2
            end do
        end if
        if (sp%inter) then
            k0 = k0 + 2*sp%nharm*(q - 1)
            do h = 1, sp%nharm
                z = z + th(k0 + 1)*c(h) + th(k0 + 2)*s(h)
                k0 = k0 + 2
            end do
        end if
    end function zval

    pure subroutine obs_loglik(sp, th, l)
        type(cspec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        real(dp), intent(out) :: l(:)
        real(dp) :: nu, cst, rho, om, q
        integer :: j

        nu = huge(1.0_dp)
        if (sp%student) then
            nu = 2 + exp(th(size(th)))
            cst = log_gamma(0.5_dp*(nu + 2)) - log_gamma(0.5_dp*nu) - log(pi*(nu - 2))
        end if
        do j = 1, nobs
            rho = tanh(zval(sp, th, j))
            rho = max(-0.9999_dp, min(0.9999_dp, rho))
            om = 1 - rho*rho
            q = (e1(j)**2 - 2*rho*e1(j)*e2(j) + e2(j)**2)/om
            if (sp%student) then
                l(j) = cst - 0.5_dp*log(om) - 0.5_dp*(nu + 2)*log(1 + q/(nu - 2))
            else
                l(j) = -log(twopi) - 0.5_dp*log(om) - 0.5_dp*q
            end if
        end do
    end subroutine obs_loglik

    real(dp) function loglik(sp, th) result(ll)
        type(cspec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        real(dp) :: l(nobs)
        call obs_loglik(sp, th, l)
        ll = sum(l)
        if (ll /= ll) ll = -huge(1.0_dp)
    end function loglik

    subroutine fit_model(sp, th0, f)
        type(cspec), intent(in) :: sp
        real(dp), intent(in) :: th0(:)
        type(cfit), intent(out) :: f
        real(dp) :: v(size(th0)), fx
        integer :: it
        logical :: conv

        v = th0
        cur_sp = sp
        call bfgs_minimize_fd(objective, v, 1000, 1.0e-6_dp, fx, it, conv, h_fd=1.0e-6_dp)
        if (.not. conv) call bfgs_minimize_fd(objective, v, 1000, 1.0e-6_dp, fx, it, conv, h_fd=1.0e-6_dp)
        f%sp = sp
        f%th = v
        f%converged = conv
        f%loglik = loglik(sp, v)
        call sandwich(f)
    end subroutine fit_model

    subroutine objective(x, fv)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: fv
        real(dp) :: l
        l = loglik(cur_sp, x)
        fv = merge(huge(1.0_dp)/4, -l/nobs, l <= -huge(1.0_dp))
    end subroutine objective

    ! date-clustered sandwich standard errors and p_eff = tr(J H^-1)
    subroutine sandwich(f)
        type(cfit), intent(inout) :: f
        integer :: n, a, b, j
        real(dp), allocatable :: hs_(:, :), hi(:, :), sc(:, :), x(:), bm(:, :)
        real(dp) :: lp(nobs), lm(nobs), f0
        real(dp), parameter :: hh = 1.0e-3_dp
        logical :: okk

        n = size(f%th)
        allocate(hs_(n, n), hi(n, n), sc(nd, n), x(n), bm(n, n), f%se(n))
        f%se = ieee_value(0.0_dp, ieee_quiet_nan)
        f%p_eff = n
        f0 = f%loglik
        do a = 1, n
            do b = a, n
                if (a == b) then
                    hs_(a, a) = -(shift_ll(f, a, hh, a, 0.0_dp) - 2*f0 + shift_ll(f, a, -hh, a, 0.0_dp))/hh**2
                else
                    hs_(a, b) = -(shift_ll(f, a, hh, b, hh) - shift_ll(f, a, hh, b, -hh) - shift_ll(f, a, -hh, b, hh) &
                        + shift_ll(f, a, -hh, b, -hh))/(4*hh*hh)
                    hs_(b, a) = hs_(a, b)
                end if
            end do
            x = f%th
            x(a) = x(a) + 1.0e-4_dp
            call obs_loglik(f%sp, x, lp)
            x(a) = f%th(a) - 1.0e-4_dp
            call obs_loglik(f%sp, x, lm)
            sc(:, a) = 0
            do j = 1, nobs
                sc(pdate(j), a) = sc(pdate(j), a) + (lp(j) - lm(j))/2.0e-4_dp
            end do
        end do
        call invert(hs_, hi, okk)
        if (.not. okk) return
        bm = matmul(transpose(sc), sc)
        f%p_eff = 0
        do a = 1, n
            f%p_eff = f%p_eff + dot_product(bm(a, :), hi(:, a))
        end do
        bm = matmul(hi, matmul(bm, hi))
        do a = 1, n
            f%se(a) = sqrt(max(bm(a, a), 0.0_dp))
        end do
    end subroutine sandwich

    real(dp) function shift_ll(f, i1, h1, i2, h2) result(l)
        type(cfit), intent(in) :: f
        integer, intent(in) :: i1, i2
        real(dp), intent(in) :: h1, h2
        real(dp) :: y(size(f%th))
        y = f%th
        y(i1) = y(i1) + h1
        y(i2) = y(i2) + h2
        l = loglik(f%sp, y)
    end function shift_ll

    ! Gauss-Jordan inverse with partial pivoting
    subroutine invert(a, ai, okk)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ai(:, :)
        logical, intent(out) :: okk
        real(dp) :: w(size(a, 1), 2*size(a, 1)), t(2*size(a, 1)), piv
        integer :: n, c, r, p

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do c = 1, n
            w(c, n + c) = 1
        end do
        okk = .false.
        do c = 1, n
            p = c - 1 + maxloc(abs(w(c:n, c)), dim=1)
            if (abs(w(p, c)) < 1.0e-300_dp) return
            if (p /= c) then
                t = w(c, :)
                w(c, :) = w(p, :)
                w(p, :) = t
            end if
            piv = w(c, c)
            w(c, :) = w(c, :)/piv
            do r = 1, n
                if (r /= c) w(r, :) = w(r, :) - w(r, c)*w(c, :)
            end do
        end do
        ai = w(:, n + 1:2*n)
        okk = .true.
    end subroutine invert

    ! date-clustered Vuong z of model 1 against model 2 (CLIC-penalized)
    real(dp) function vuong(l1, l2, pen) result(z)
        real(dp), intent(in) :: l1(:), l2(:), pen
        real(dp) :: dd(nd), mu, s, gk
        integer :: j, lag, q

        dd = 0
        do j = 1, nobs
            dd(pdate(j)) = dd(pdate(j)) + l1(j) - l2(j)
        end do
        mu = sum(dd)/nd
        lag = int(4*(nd/100.0_dp)**(2.0_dp/9))
        s = sum((dd - mu)**2)/nd
        do q = 1, min(lag, nd - 1)
            gk = sum((dd(q + 1:nd) - mu)*(dd(1:nd - q) - mu))/nd
            s = s + 2*(1 - q/(lag + 1.0_dp))*gk
        end do
        z = 0
        if (sqrt(nd*s) > 1.0e-2_dp) z = (sum(dd) - pen)/sqrt(nd*s)
    end function vuong

    ! starting values for sp from a fitted model f (matching names; pair
    ! levels from the constant and gap, pair seasonals from the common one)
    function warm(sp, f) result(th)
        type(cspec), intent(in) :: sp
        type(cfit), intent(in) :: f
        real(dp) :: th(nparam(sp))
        character(len=10) :: nn(nparam(sp)), no(size(f%th))
        real(dp) :: c0, g0, mg(12)
        integer :: a, b, q, cntq(12)

        th = start(sp)
        nn = pnames(sp)
        no = pnames(f%sp)
        c0 = th(1)
        g0 = 0
        do b = 1, size(no)
            if (no(b) == 'c') c0 = f%th(b)
            if (no(b) == 'b_gap') g0 = f%th(b)
        end do
        mg = 0
        cntq = 0
        do q = 1, nobs
            mg(pm1(q)) = mg(pm1(q)) + gap(q)
            cntq(pm1(q)) = cntq(pm1(q)) + 1
        end do
        do a = 1, size(nn)
            do b = 1, size(no)
                if (nn(a) == no(b)) th(a) = f%th(b)
                if (nn(a)(1:3) == 'cos' .or. nn(a)(1:3) == 'sin') then
                    if (len_trim(nn(a)) > 4 .and. no(b) == nn(a)(1:4)) th(a) = f%th(b)
                end if
            end do
            if (nn(a)(1:2) == 'c_' .and. .not. any(no == nn(a))) then
                do q = 1, 12
                    if (nn(a)(3:5) == mname(q)) th(a) = c0 + g0*mg(q)/max(cntq(q), 1)
                end do
            end if
        end do
    end function warm

    function start(sp) result(th)
        type(cspec), intent(in) :: sp
        real(dp) :: th(nparam(sp))
        th = 0
        if (sp%dmy) then
            th(1:sp%nm) = atanh(max(-0.99_dp, min(0.99_dp, corr(e1, e2))))
        else
            th(1) = atanh(max(-0.99_dp, min(0.99_dp, corr(e1, e2))))
        end if
        if (sp%student) th(size(th)) = log(4.0_dp)
    end function start

    subroutine fit_all()
        type(cspec) :: sp(4)
        type(cfit) :: fw
        integer :: im

        sp%student = .not. gaussian
        sp%gap = gap_varies
        sp%dyn = use_dyn
        sp%nm = nm
        sp%nharm = nharm
        sp(2:4)%cal = nharm > 0
        sp(3:4)%dmy = .true.
        sp(4)%inter = nharm > 0
        allocate(lc(nobs, 4))
        do im = 1, 4
            call fit_model(sp(im), start(sp(im)), fm(im))
            if (im > 1) then
                call fit_model(sp(im), warm(sp(im), fm(im - 1)), fw)
                if (fw%loglik > fm(im)%loglik) fm(im) = fw
            end if
            call obs_loglik(sp(im), fm(im)%th, lc(:, im))
        end do
    end subroutine fit_all

    subroutine report()
        character(len=32), parameter :: lab(4) = [character(len=32) :: 'base', '+ calendar seasonal', &
            '+ delivery-pair level', '+ delivery-pair seasonal']
        real(dp) :: clic(4), ltm, rr, re, fr, mt, zc
        integer :: im, q, c, a, ncell, b
        logical :: msk(nobs)
        character(len=10), allocatable :: nn(:)
        real(dp), allocatable :: xx(:), yy(:)

        do im = 1, 4
            clic(im) = -2*fm(im)%loglik + 2*fm(im)%p_eff
        end do
        write(output_unit, '(a,i0,a,l1,a,l1)') 'correlation models (Fisher z), calendar harmonics H = ', nharm, &
            ', gap term ', gap_varies, ', pooled EWMA control ', use_dyn
        write(output_unit, '(a)') '  model                              loglik  params   p_eff          CLIC     dCLIC' &
            //'  z vs prev  z vs 1      nu'
        do im = 1, 4
            write(output_unit, '(2x,a28,f15.2,i8,f8.2,f14.2,f10.2)', advance='no') lab(im), fm(im)%loglik, &
                size(fm(im)%th), fm(im)%p_eff, clic(im), clic(im) - minval(clic)
            if (im > 1) then
                write(output_unit, '(f11.2,f8.2)', advance='no') vuong(lc(:, im), lc(:, im - 1), &
                    fm(im)%p_eff - fm(im - 1)%p_eff), vuong(lc(:, im), lc(:, 1), fm(im)%p_eff - fm(1)%p_eff)
            else
                write(output_unit, '(19x)', advance='no')
            end if
            if (fm(im)%sp%student) then
                write(output_unit, '(f8.2)', advance='no') 2 + exp(fm(im)%th(size(fm(im)%th)))
            else
                write(output_unit, '(8x)', advance='no')
            end if
            write(output_unit, '(a)') merge('    ', '  NC', fm(im)%converged)
        end do
        nn = pnames(fm(1)%sp)
        write(output_unit, '(a)', advance='no') '  model 1 estimates (z):'
        do a = 1, size(nn)
            write(output_unit, '(1x,a,f9.4,a,f6.1,a)', advance='no') trim(nn(a)), fm(1)%th(a), ' (', &
                fm(1)%th(a)/fm(1)%se(a), ')'
        end do
        write(output_unit, '(a)') ''
        nn = pnames(fm(3)%sp)
        write(output_unit, '(a)', advance='no') '  model 3 common terms (z):'
        do a = fm(3)%sp%nm + 1, size(nn)
            write(output_unit, '(1x,a,f9.4,a,f6.1,a)', advance='no') trim(nn(a)), fm(3)%th(a), ' (', &
                fm(3)%th(a)/fm(3)%se(a), ')'
        end do
        write(output_unit, '(a)') ''

        ! by delivery pair
        write(output_unit, '(a)') '  by delivery pair (nearer/farther): returns, mean tau1, raw correlation, ' &
            //'standardized correlation, model 3 fit (mean over the pair''s returns), pair level ' &
            //'z with s.e., its difference from the mean of the other pair levels'
        write(output_unit, '(a)') '  pair          n   tau1    raw   std  model3   z_pair   s.e.    diff'
        do q = 1, 12
            if (mlist(q) == 0) cycle
            msk = pm1 == q
            b = count(msk)
            xx = pack(e1, msk)
            yy = pack(e2, msk)
            re = corr(xx, yy)
            xx = pack(r1, msk)
            yy = pack(r2, msk)
            rr = corr(xx, yy)
            ltm = sum(pack(ltau, msk))/b
            a = mlist(q)
            fr = 0
            do c = 1, nobs
                if (msk(c)) fr = fr + tanh(zval(fm(3)%sp, fm(3)%th, c))/b
            end do
            zc = (fm(3)%th(a) - (sum(fm(3)%th(1:nm)) - fm(3)%th(a))/(nm - 1))
            write(output_unit, '(2x,a7,i8,f7.3,3f7.3,f9.3,f7.3,f8.3)') pair_label(q), b, exp(ltm), rr, re, fr, &
                fm(3)%th(a), fm(3)%se(a), zc
        end do

        ! by pair and calendar month
        write(output_unit, '(a)') '  standardized correlation by delivery pair (rows) and calendar month (blank: < 150 ' &
            //'pairs); then model 4 fitted (mean over the cell''s returns)'
        call month_header()
        do q = 1, 12
            if (mlist(q) == 0) cycle
            write(output_unit, '(2x,a7)', advance='no') pair_label(q)
            do c = 1, 12
                msk = pm1 == q .and. pcm == c
                ncell = count(msk)
                if (ncell >= 150) then
                    xx = pack(e1, msk)
                    yy = pack(e2, msk)
                    write(output_unit, '(f6.2)', advance='no') corr(xx, yy)
                else
                    write(output_unit, '(6x)', advance='no')
                end if
            end do
            write(output_unit, '(a)') ''
        end do
        call month_header()
        do q = 1, 12
            if (mlist(q) == 0) cycle
            write(output_unit, '(2x,a7)', advance='no') pair_label(q)
            do c = 1, 12
                msk = pm1 == q .and. pcm == c
                ncell = count(msk)
                if (ncell >= 150) then
                    mt = 0
                    do a = 1, nobs
                        if (msk(a)) mt = mt + tanh(zval(fm(4)%sp, fm(4)%th, a))/ncell
                    end do
                    write(output_unit, '(f6.2)', advance='no') mt
                else
                    write(output_unit, '(6x)', advance='no')
                end if
            end do
            write(output_unit, '(a)') ''
        end do
    end subroutine report

    subroutine month_header()
        integer :: q
        write(output_unit, '(9x)', advance='no')
        do q = 1, 12
            write(output_unit, '(a6)', advance='no') mname(q)
        end do
        write(output_unit, '(a)') ''
    end subroutine month_header

end module commodity_corr_m

program commodity_corr
    use commodity_corr_m, only: run
    implicit none
    call run()
end program commodity_corr

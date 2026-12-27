! Do implied volatility indices predict an ETF's daily volatility beyond its
! own close and range history, and do several indices add to each other?
!
! usage: etf_iv_vol prices_ohlc.csv --iv FILE COL1[,COL2,...] [--symbol S]
!            [--iv-lag K] [--range-est K] [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!
! prices_ohlc.csv is a Yahoo-style wide file (as for garch_ohlc_fit; the
! first symbol unless --symbol). The return of date t is y_t = ln(A_t/A_{t-1})
! with A the adjusted close; open, high and low are put on its dividend
! basis. q_t is the range proxy: squared overnight return plus Parkinson
! (--range-est 1, default), Garman-Klass (2) or Rogers-Satchell (3), y^2
! without a usable bar. FILE is a CSV with Date and index levels in percent
! (empty = missing); index k enters as x_k = (IV_k/100)^2/252 taken on
! the ETF date t - 1 - K (K = --iv-lag, default 0; carried forward over at
! most 5 missing dates). VIX is computed until 4:15 pm ET, after the 4:00
! close, so K = 1 removes that edge.
! Two families of models, all with Student-t errors of variance h_t:
!   log-linear  log h = c + a log v_f + a_r log v_r + sum_k b_k log x_k
!               (v_f and v_r EWMAs of y^2 and q through t - 1, decays
!               estimated; logs centered), with no index, each index alone,
!               all indices, and all indices without the own terms;
!   GARCH-X     h_t = omega + alpha (y_{t-1} - theta sqrt h_{t-1})^2
!               + beta h_{t-1} + gamma q_{t-1} + sum_k d_k x_k
!               (NAGARCH-range plus the indices in variance), with no index,
!               each alone and all, estimated in the identified form
!               omega + alpha y^2 - 2 lambda y sqrt h + (P - alpha) h + ...
!               with lambda = alpha theta and P = alpha (1 + theta^2) + beta
!               (when gamma takes the shock, alpha -> 0 and theta grows with
!               alpha theta^2 and alpha theta fixed); omega (reported as
!               omega/v, v the sample mean of y^2), alpha, gamma, lambda and
!               d_k are free in sign but h must stay positive and P < 1; the
!               first fit starts from the Gaussian NAGARCH-range fit
!               (qf_garch_fit), the others from it with d_k = 0.
! All models use the same dates. Prints: log-likelihood, AIC, the Gaussian
! QLIKE mean(log h + y^2/h), the estimates with sandwich (robust) standard
! errors, the joint Wald test of the index loadings in the all-index
! models, and, with two or more indices, the loading on each later index
! orthogonalized on the first (b_1 + s b_k for the first, where s is the
! slope of log x_k on log x_1), with the correlations of the predictors.
program etf_iv_vol
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_garch_fit, only: ohlc_variance, nagarch_range_fit, nagarch_range_fit_result
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    integer, parameter :: ninit = 60, maxk = 8, maxm = 2*maxk + 6
    integer, parameter :: ic = 1, ia = 2, iar = 3, ilf = 4, ilr = 5, inu = 6     ! log-linear
    integer, parameter :: iom = 1, ial = 2, ipe = 3, iga = 4, ilv = 5             ! GARCH-X (inu = 6 too)
    real(dp), parameter :: pi = 3.141592653589793238_dp
    character(len=1024) :: path, arg, ivpath, ivcols, symbol
    character(len=10) :: d0, d1
    character(len=16) :: ivname(maxk)
    character(len=16), allocatable :: syms(:), fields(:)
    character(len=10), allocatable :: dates(:)
    real(dp), allocatable :: tab(:, :)
    integer :: nrow, ncol, na, i, j, k, nk, ivlag, rest, n, nm, np, m, i0
    ! by ETF row: return, range proxy, index variances x_k on the row's prediction date
    real(dp), allocatable :: y(:), q(:), xiv(:, :), lxs(:, :), ys(:), r(:)
    integer, allocatable :: srow(:)
    character(len=10), allocatable :: dt(:)
    real(dp) :: mlf, mlr, mlx(maxk), lam0, h0
    ! models
    integer :: fam(maxm)
    logical :: free(6 + maxk, maxm), have(maxm)
    character(len=26) :: mname(maxm)
    real(dp), allocatable :: th(:, :), se(:, :), cov(:, :, :)
    real(dp) :: loglik(maxm), qlike(maxm), aic(maxm)
    logical :: conv(maxm)
    integer :: mcur

    na = command_argument_count()
    if (na < 3) then
        write(error_unit, '(a)') 'usage: etf_iv_vol prices_ohlc.csv --iv FILE COL1[,COL2,...] [--symbol S] ' &
            //'[--iv-lag K] [--range-est K] [--start YYYY-MM-DD] [--end YYYY-MM-DD]'
        error stop 1
    end if
    call get_command_argument(1, path)
    ivpath = ''
    ivcols = ''
    symbol = ''
    ivlag = 0
    rest = 1
    d0 = '0000-00-00'
    d1 = '9999-99-99'
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--iv')
            call get_command_argument(i + 1, ivpath)
            call get_command_argument(i + 2, ivcols)
            i = i + 3
            cycle
        case ('--symbol')
            call get_command_argument(i + 1, symbol)
        case ('--iv-lag')
            call get_command_argument(i + 1, arg)
            read(arg, *) ivlag
        case ('--range-est')
            call get_command_argument(i + 1, arg)
            read(arg, *) rest
        case ('--start')
            call get_command_argument(i + 1, d0)
        case ('--end')
            call get_command_argument(i + 1, d1)
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    if (len_trim(ivpath) == 0) error stop 'give --iv FILE COLUMNS'
    call split_list(ivcols, ivname, nk)
    if (nk < 1) error stop 'no index columns'

    call read_wide(trim(path))
    if (len_trim(symbol) == 0) symbol = syms(1)
    call build_returns()
    allocate(xiv(size(y), nk))
    do k = 1, nk
        call read_iv(ivpath, ivname(k), xiv(:, k))
    end do

    ! sample: from the first date with the EWMAs started and every index, to the end
    block
        real(dp), allocatable :: v1(:)
        logical :: insamp(size(y))

        lam0 = 0.94_dp
        call ewma(y**2, lam0, v1)
        insamp = .false.
        do i = 2, size(y)
            if (dt(i) < d0 .or. dt(i) > d1) cycle
            if (ieee_is_nan(v1(i)) .or. any(ieee_is_nan(xiv(i, :)))) cycle
            insamp(i) = .true.
        end do
        n = count(insamp)
        if (n < 250) error stop 'too few dates with every predictor'
        srow = pack([(i, i = 1, size(y))], insamp)
        ys = y(srow)
        r = ys
        lxs = log(xiv(srow, :))
        mlx = 0
        mlx(1:nk) = sum(lxs, dim=1)/n
        mlf = sum(log(v1(srow)))/n
        call ewma(q, lam0, v1)
        mlr = sum(log(v1(srow)))/n
        h0 = sum(ys**2)/n
        i0 = srow(1)
    end block

    ! the models
    np = 6 + nk
    free = .false.
    have = .false.
    nm = 0
    call add_model(1, 'own close + range', [integer ::], .true.)
    do k = 1, nk
        call add_model(1, 'own + '//trim(ivname(k)), [k], .true.)
    end do
    if (nk > 1) call add_model(1, 'own + all indices', [(k, k = 1, nk)], .true.)
    call add_model(1, 'indices only', [(k, k = 1, nk)], .false.)
    call add_model(2, 'NAGARCH-range', [integer ::], .true.)
    do k = 1, nk
        call add_model(2, 'NAGARCH-range + '//trim(ivname(k)), [k], .true.)
    end do
    if (nk > 1) call add_model(2, 'NAGARCH-range + all', [(k, k = 1, nk)], .true.)

    write(output_unit, '(5a)') 'ETF ', trim(symbol), ' from ', trim(path), ''
    write(output_unit, '(a)', advance='no') 'indices:'
    do k = 1, nk
        write(output_unit, '(1x,a)', advance='no') trim(ivname(k))
    end do
    write(output_unit, '(3a,i0,a,i0)') ' from ', trim(ivpath), ', lag ', ivlag, ';  range estimator ', rest
    write(output_unit, '(a,i0,5a,f7.4)') 'returns ', n, ' (', dt(srow(1)), ' to ', dt(srow(n)), &
        '), annualized vol of returns ', sqrt(252*h0)
    call print_corr()

    allocate(th(np, nm), se(np, nm), cov(np, np, nm))
    do m = 1, nm
        call fit(m)
        aic(m) = -2*loglik(m) + 2*count(free(1:np, m))
    end do
    call report()

contains

    subroutine add_model(f, label, ks, own)
        integer, intent(in) :: f, ks(:)
        character(len=*), intent(in) :: label
        logical, intent(in) :: own

        nm = nm + 1
        fam(nm) = f
        mname(nm) = label
        have(nm) = .true.
        free(inu, nm) = .true.
        if (f == 1) then
            free(ic, nm) = .true.
            if (own) free([ia, iar, ilf, ilr], nm) = .true.
        else
            free([iom, ial, ipe, iga, ilv], nm) = .true.
        end if
        free(6 + ks, nm) = .true.
    end subroutine add_model

    subroutine report()
        integer :: kk, jj, kf, idx(maxk), ni
        real(dp) :: w, vv(maxk, maxk), vi(maxk, maxk), b(maxk), s, ttot, setot
        character(len=8) :: pname

        write(output_unit, '(a)') '  model                          loglik  k        AIC    dAIC    QLIKE'
        do m = 1, nm
            write(output_unit, '(2x,a26,f14.2,i3,f11.2,f8.2,f9.4,a)') mname(m), loglik(m), count(free(1:np, m)), &
                aic(m), aic(m) - minval(aic(1:nm)), qlike(m), merge('    ', '  NC', conv(m))
        end do
        write(output_unit, '(a)') 'estimates (sandwich se, t):'
        do m = 1, nm
            write(output_unit, '(2x,a)', advance='no') mname(m)//':'
            do jj = 1, np
                if (.not. free(jj, m)) cycle
                pname = par_name(fam(m), jj)
                write(output_unit, '(2x,a,1x,g11.4,a,f6.2,a)', advance='no') trim(pname), shown(m, jj), ' (', &
                    tstat(m, jj), ')'
            end do
            write(output_unit, '(a)') ''
            if (fam(m) == 1 .and. free(ilf, m)) write(output_unit, '(4x,a,2f8.4)') 'decays lam_f, lam_r:', &
                1/(1 + exp(-th(ilf, m))), 1/(1 + exp(-th(ilr, m)))
            if (fam(m) == 2) write(output_unit, '(4x,a,f8.3,a,f8.4,a,es10.3)') 'NAGARCH theta = lambda/alpha', &
                th(ilv, m)/th(ial, m), ', beta = P - alpha (1 + theta^2)', &
                th(ipe, m) - th(ial, m) - th(ilv, m)**2/th(ial, m), ';  omega', th(iom, m)*h0
            ! joint Wald test and orthogonalized loadings when the model has two or more indices
            ni = count(free(7:np, m))
            if (ni >= 2) then
                kf = 0
                do kk = 1, nk
                    if (free(6 + kk, m)) then
                        kf = kf + 1
                        idx(kf) = 6 + kk
                    end if
                end do
                b(1:kf) = th(idx(1:kf), m)
                vv(1:kf, 1:kf) = cov(idx(1:kf), idx(1:kf), m)
                call invert(vv(1:kf, 1:kf), vi(1:kf, 1:kf))
                w = dot_product(b(1:kf), matmul(vi(1:kf, 1:kf), b(1:kf)))
                write(output_unit, '(4x,a,i0,a,f9.2)') 'joint Wald of the index loadings (chi2 ', kf, '):', w
                if (fam(m) == 1) then
                    do kk = 2, nk
                        s = slope(lxs(:, 1), lxs(:, kk))
                        ttot = th(7, m) + s*th(6 + kk, m)
                        setot = sqrt(max(cov(7, 7, m) + s**2*cov(6 + kk, 6 + kk, m) + 2*s*cov(7, 6 + kk, m), &
                            0.0_dp))
                        write(output_unit, '(4x,5a,f6.3,2a,f7.3,a,f6.2,2a,f7.3,a,f6.2,a)') 'with ', trim(ivname(kk)), &
                            ' orthogonalized on ', trim(ivname(1)), ' (slope', s, '): ', trim(ivname(1)), ttot, &
                            ' (t', ttot/setot, '), ', trim(ivname(kk))//' residual', th(6 + kk, m), ' (t', &
                            tstat(m, 6 + kk), ')'
                    end do
                end if
            end if
        end do
    end subroutine report

    ! the reported value of a parameter (nu on its natural scale)
    real(dp) function shown(mm, jj)
        integer, intent(in) :: mm, jj

        shown = th(jj, mm)
        if (jj == inu) shown = 2 + exp(th(jj, mm))
        if (fam(mm) == 1 .and. (jj == ilf .or. jj == ilr)) shown = 1/(1 + exp(-th(jj, mm)))
    end function shown

    real(dp) function tstat(mm, jj)
        integer, intent(in) :: mm, jj

        tstat = 0
        if (se(jj, mm) > 0) tstat = th(jj, mm)/se(jj, mm)
        if (jj == inu .or. (fam(mm) == 1 .and. (jj == ilf .or. jj == ilr .or. jj == ic))) &
            tstat = 0     ! transformed parameters: no t against 0
    end function tstat

    function par_name(f, jj) result(s)
        integer, intent(in) :: f, jj
        character(len=8) :: s
        character(len=8), parameter :: n1(6) = [character(len=8) :: 'c', 'a', 'a_r', 'lam_f', 'lam_r', 'nu']
        character(len=8), parameter :: n2(6) = [character(len=8) :: 'omega/v', 'alpha', 'P', 'gamma', 'lambda', 'nu']

        if (jj > 6) then
            s = merge('b_', 'd_', f == 1)//trim(ivname(jj - 6))
        else if (f == 1) then
            s = n1(jj)
        else
            s = n2(jj)
        end if
    end function par_name

    subroutine print_corr()
        real(dp), allocatable :: v(:)
        real(dp) :: lf(n), lr(n)

        call ewma(y**2, lam0, v)
        lf = log(v(srow))
        call ewma(q, lam0, v)
        lr = log(v(srow))
        write(output_unit, '(a,f6.3,a,f6.3)', advance='no') 'corr(log v_f, log v_r) ', corr(lf, lr), &
            ';  mean proxy / mean y^2 ', sum(q(srow))/sum(ys**2)
        do k = 1, nk
            write(output_unit, '(3a,f6.3,a,f6.3)', advance='no') ';  ', trim(ivname(k)), ': corr with log v_f ', &
                corr(lf, lxs(:, k)), ', with log v_r ', corr(lr, lxs(:, k))
        end do
        write(output_unit, '(a)') ''
        if (nk > 1) then
            write(output_unit, '(a)', advance='no') 'corr of the log indices with the first:'
            do k = 2, nk
                write(output_unit, '(1x,a,f6.3)', advance='no') trim(ivname(k)), corr(lxs(:, 1), lxs(:, k))
            end do
            write(output_unit, '(a)') ''
        end if
        write(output_unit, '(a)', advance='no') 'mean index vol sqrt(252 x) against realized:'
        do k = 1, nk
            write(output_unit, '(1x,a,f7.4)', advance='no') trim(ivname(k)), sum(sqrt(252*exp(lxs(:, k))))/n
        end do
        write(output_unit, '(a)') ''
    end subroutine print_corr

    ! -------- data --------

    subroutine build_returns()
        integer :: jo, jh, jl, jc, ja, kk, mm
        real(dp) :: fac
        logical, allocatable :: good(:)

        jo = col('Open')
        jh = col('High')
        jl = col('Low')
        jc = col('Close')
        ja = col('Adj Close')
        if (min(jo, jh, jl, jc, ja) == 0) error stop 'the symbol lacks a field'
        allocate(good(nrow))
        do kk = 1, nrow
            good(kk) = all(ieee_is_finite(tab(kk, [jo, jh, jl, jc, ja]))) .and. all(tab(kk, [jo, jh, jl, jc, ja]) > 0)
        end do
        allocate(y(nrow), q(nrow), dt(nrow))
        y = ieee_value(1.0_dp, ieee_quiet_nan)
        q = y
        dt = dates(1:nrow)
        mm = 0
        do kk = 2, nrow
            if (.not. (good(kk) .and. good(kk - 1))) cycle
            fac = tab(kk, ja)/tab(kk, jc)
            y(kk) = log(tab(kk, ja)/tab(kk - 1, ja))
            q(kk) = ohlc_variance(tab(kk, jo)*fac, tab(kk, jh)*fac, tab(kk, jl)*fac, tab(kk, ja), tab(kk - 1, ja), &
                rest, .true.)
            if (ieee_is_nan(q(kk))) q(kk) = y(kk)**2
        end do
        ! rows without a return are dropped
        good = .not. ieee_is_nan(y)
        y = pack(y, good)
        q = pack(q, good)
        dt = pack(dt, good)
    end subroutine build_returns

    integer function col(field) result(jj)
        character(len=*), intent(in) :: field
        integer :: kk

        jj = 0
        do kk = 1, ncol
            if (trim(syms(kk)) == trim(symbol) .and. trim(fields(kk)) == field) then
                jj = kk
                return
            end if
        end do
    end function col

    ! x(i): (IV/100)^2/252 of the index on ETF row i - 1 - ivlag, carried
    ! forward over at most 5 missing rows (NaN otherwise)
    subroutine read_iv(file, cname, x)
        character(len=*), intent(in) :: file, cname
        real(dp), intent(out) :: x(:)
        character(len=4096) :: line
        character(len=64) :: tok(64)
        character(len=10), allocatable :: dts(:)
        real(dp), allocatable :: val(:), lev(:)
        integer :: u, io, ntok, kc, nl, ii, jj, gap
        real(dp) :: last

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the implied volatility file'
        read(u, '(a)') line
        call split_csv(line, tok, ntok)
        kc = 0
        do ii = 2, ntok
            if (trim(tok(ii)) == trim(cname)) kc = ii
        end do
        if (kc == 0) error stop 'column not found in the implied volatility file'
        allocate(dts(100000), val(100000))
        nl = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split_csv(line, tok, ntok)
            if (ntok < kc) cycle
            if (len_trim(tok(kc)) == 0) cycle
            nl = nl + 1
            dts(nl) = tok(1)(1:10)
            read(tok(kc), *, iostat=io) val(nl)
            if (io /= 0 .or. val(nl) <= 0) nl = nl - 1
        end do
        close(u)
        if (nl == 0) error stop 'no values in the implied volatility column'
        allocate(lev(size(dt)))
        lev = ieee_value(1.0_dp, ieee_quiet_nan)
        jj = 1
        gap = 99
        last = -1
        do ii = 1, size(dt)
            do while (jj < nl .and. dts(jj) < dt(ii))
                jj = jj + 1
            end do
            if (dts(jj) == dt(ii)) then
                last = val(jj)
                gap = 0
            else
                gap = gap + 1
            end if
            if (last > 0 .and. gap <= 5) lev(ii) = last
        end do
        x = ieee_value(1.0_dp, ieee_quiet_nan)
        do ii = 2 + ivlag, size(dt)
            if (.not. ieee_is_nan(lev(ii - 1 - ivlag))) x(ii) = (lev(ii - 1 - ivlag)/100)**2/252
        end do
    end subroutine read_iv

    subroutine split_list(s0, out, nout)
        character(len=*), intent(in) :: s0
        character(len=*), intent(out) :: out(:)
        integer, intent(out) :: nout
        integer :: a, b

        nout = 0
        a = 1
        do while (a <= len_trim(s0))
            b = index(s0(a:), ',')
            nout = nout + 1
            if (nout > size(out)) error stop 'too many index columns'
            if (b == 0) then
                out(nout) = s0(a:len_trim(s0))
                exit
            end if
            out(nout) = s0(a:a + b - 2)
            a = a + b
        end do
    end subroutine split_list

    subroutine split_csv(line, tok, nt)
        character(len=*), intent(in) :: line
        character(len=*), intent(out) :: tok(:)
        integer, intent(out) :: nt
        integer :: a, b

        tok = ''
        nt = 0
        a = 1
        do
            b = index(line(a:), ',')
            nt = nt + 1
            if (nt > size(tok)) exit
            if (b == 0) then
                tok(nt) = adjustl(line(a:len_trim(line)))
                exit
            end if
            if (b > 1) tok(nt) = adjustl(line(a:a + b - 2))
            a = a + b
        end do
        nt = min(nt, size(tok))
    end subroutine split_csv

    subroutine read_wide(file)
        character(len=*), intent(in) :: file
        character(len=65536) :: line
        character(len=32) :: tok(2048)
        integer :: u, io, nt, kk, cap
        real(dp), allocatable :: tmp(:, :)
        character(len=10), allocatable :: dtmp(:)

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the prices file'
        read(u, '(a)') line
        call split_csv(line, tok, nt)
        if (tok(1) /= 'symbol') error stop 'first row must start with symbol'
        ncol = nt - 1
        allocate(syms(ncol), fields(ncol))
        syms = tok(2:nt)
        read(u, '(a)') line
        call split_csv(line, tok, nt)
        if (tok(1) /= 'field') error stop 'second row must start with field'
        fields = tok(2:ncol + 1)
        cap = 32768
        allocate(tab(cap, ncol), dates(cap))
        nrow = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split_csv(line, tok, nt)
            if (tok(1) == 'Date' .or. len_trim(tok(1)) < 10) cycle
            nrow = nrow + 1
            if (nrow > cap) then
                allocate(tmp(2*cap, ncol), dtmp(2*cap))
                tmp(1:cap, :) = tab
                dtmp(1:cap) = dates
                call move_alloc(tmp, tab)
                call move_alloc(dtmp, dates)
                cap = 2*cap
            end if
            dates(nrow) = tok(1)(1:10)
            do kk = 1, ncol
                tab(nrow, kk) = ieee_value(0.0_dp, ieee_quiet_nan)
                if (kk + 1 <= nt) then
                    if (len_trim(tok(kk + 1)) > 0) read(tok(kk + 1), *, iostat=io) tab(nrow, kk)
                    if (io /= 0) tab(nrow, kk) = ieee_value(0.0_dp, ieee_quiet_nan)
                end if
            end do
        end do
        close(u)
        if (nrow < 100) error stop 'too few dates'
    end subroutine read_wide

    ! v(i): EWMA of x through row i - 1 (NaN until ninit values)
    pure subroutine ewma(x, lambda, v)
        real(dp), intent(in) :: x(:), lambda
        real(dp), allocatable, intent(out) :: v(:)
        real(dp) :: s, cur
        integer :: ii, cnt

        allocate(v(size(x)))
        v = ieee_value(1.0_dp, ieee_quiet_nan)
        s = 0
        cnt = 0
        cur = -1
        do ii = 1, size(x)
            if (cur > 0) v(ii) = cur
            if (ieee_is_nan(x(ii))) cycle
            if (cnt < ninit) then
                s = s + x(ii)
                cnt = cnt + 1
                if (cnt == ninit) cur = s/ninit
            else
                cur = lambda*cur + (1 - lambda)*x(ii)
            end if
        end do
    end subroutine ewma

    pure real(dp) function corr(a, b)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: ma, mb

        ma = sum(a)/size(a)
        mb = sum(b)/size(b)
        corr = sum((a - ma)*(b - mb))/sqrt(sum((a - ma)**2)*sum((b - mb)**2))
    end function corr

    ! OLS slope of b on a
    pure real(dp) function slope(a, b)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: ma, mb

        ma = sum(a)/size(a)
        mb = sum(b)/size(b)
        slope = sum((a - ma)*(b - mb))/sum((a - ma)**2)
    end function slope

    ! -------- likelihood and fitting --------

    pure function expand(mm, x) result(p)
        integer, intent(in) :: mm
        real(dp), intent(in) :: x(:)
        real(dp) :: p(np)

        p = 0
        p(inu) = log(4.0_dp)
        if (fam(mm) == 1) then
            p(ic) = mlf
        end if
        p = unpack(x, free(1:np, mm), p)
    end function expand

    ! Student-t log-likelihood of each sample return, and h
    pure subroutine obs_ll(mm, p, l, h)
        integer, intent(in) :: mm
        real(dp), intent(in) :: p(np)
        real(dp), intent(out) :: l(:), h(:)
        real(dp), allocatable :: v(:)
        real(dp) :: nu, cst, lh(n), hc, hp, ex
        integer :: kk, t, row

        nu = 2 + exp(p(inu))
        cst = log_gamma(0.5_dp*(nu + 1)) - log_gamma(0.5_dp*nu) - 0.5_dp*log(pi*(nu - 2))
        if (fam(mm) == 1) then
            lh = p(ic)
            if (free(ia, mm)) then
                call ewma(y**2, 1/(1 + exp(-p(ilf))), v)
                lh = lh + p(ia)*(log(v(srow)) - mlf)
                call ewma(q, 1/(1 + exp(-p(ilr))), v)
                lh = lh + p(iar)*(log(v(srow)) - mlr)
            end if
            do kk = 1, nk
                if (free(6 + kk, mm)) lh = lh + p(6 + kk)*(lxs(:, kk) - mlx(kk))
            end do
            h = exp(lh)
        else
            l = -huge(1.0_dp)
            h = 1
            if (p(ipe) >= 1) return
            hp = h0
            h(1) = h0
            do t = 2, n
                row = srow(t)
                ex = 0
                do kk = 1, nk
                    if (free(6 + kk, mm)) ex = ex + p(6 + kk)*exp(lxs(t, kk))
                end do
                hc = p(iom)*h0 + p(ial)*y(row - 1)**2 - 2*p(ilv)*y(row - 1)*sqrt(hp) + (p(ipe) - p(ial))*hp &
                    + p(iga)*q(row - 1) + ex
                if (.not. (hc > 0 .and. hc < 1.0e10_dp)) return
                h(t) = hc
                hp = hc
            end do
        end if
        l = cst - 0.5_dp*log(h) - 0.5_dp*(nu + 1)*log(1 + r**2/((nu - 2)*h))
    end subroutine obs_ll

    subroutine fit(mm)
        integer, intent(in) :: mm
        real(dp), allocatable :: x(:), x2(:), sc(:, :), hs(:, :), hinv(:, :), v(:, :)
        real(dp) :: f, f2, l(n), h(n), p(np)
        integer :: kf, it, qq, s
        logical :: cv, cv2

        kf = count(free(1:np, mm))
        x = start(mm)
        mcur = mm
        call bfgs_minimize_fd(objective, x, 2000, 1.0e-7_dp, f, it, cv)
        if (.not. cv) then      ! one restart from the end point
            x2 = x
            call bfgs_minimize_fd(objective, x2, 2000, 1.0e-7_dp, f2, it, cv2)
            if (f2 <= f) then
                x = x2
                f = f2
                cv = cv2
            end if
        end if
        conv(mm) = cv
        p = expand(mm, x)
        th(:, mm) = p
        call obs_ll(mm, p, l, h)
        loglik(mm) = sum(l)
        qlike(mm) = sum(log(h) + r**2/h)/n
        allocate(sc(n, kf), hs(kf, kf), hinv(kf, kf), v(kf, kf))
        do qq = 1, kf
            sc(:, qq) = score_at(mm, x, qq)
        end do
        do qq = 1, kf
            do s = 1, kf
                hs(s, qq) = -(sum(score_at(mm, shifted(x, qq, step(x(qq))), s)) - &
                    sum(score_at(mm, shifted(x, qq, -step(x(qq))), s)))/(2*step(x(qq)))
            end do
        end do
        hs = 0.5_dp*(hs + transpose(hs))
        call invert(hs, hinv)
        v = matmul(hinv, matmul(matmul(transpose(sc), sc), hinv))
        se(:, mm) = 0
        cov(:, :, mm) = 0
        s = 0
        block
            integer :: map(kf), a2, b2
            do qq = 1, np
                if (free(qq, mm)) then
                    s = s + 1
                    map(s) = qq
                end if
            end do
            do a2 = 1, kf
                se(map(a2), mm) = sqrt(max(v(a2, a2), 0.0_dp))
                do b2 = 1, kf
                    cov(map(a2), map(b2), mm) = v(a2, b2)
                end do
            end do
        end block
    end subroutine fit

    ! start: own-model estimates for the extensions, index loadings at 0
    function start(mm) result(x)
        integer, intent(in) :: mm
        real(dp), allocatable :: x(:)
        real(dp) :: p(np)
        integer :: base
        type(nagarch_range_fit_result) :: g0

        p = 0
        p(inu) = log(4.0_dp)
        base = 0
        if (fam(mm) == 1) then
            if (free(ia, mm)) then
                if (mm > 1) base = 1
                p(ic) = mlf
                p([ia, iar]) = 0.5_dp
                p(ilf) = log(0.94_dp/0.06_dp)
                p(ilr) = log(0.94_dp/0.06_dp)
            else
                p(ic) = mlx(1)
                p(7:np) = 1.0_dp/nk
                where (.not. free(7:np, mm)) p(7:np) = 0
            end if
        else
            if (mm > 1 .and. fam(mm - 1) == 2) then
                base = findloc(fam(1:nm), 2, dim=1)
            end if
            g0 = nagarch_range_fit(ys, q(srow))      ! Gaussian fit, several starts
            p(iom) = g0%omega/h0
            p([ial, ipe, iga, ilv]) = [g0%alpha, g0%alpha*(1 + g0%theta**2) + g0%beta, g0%gamma, g0%alpha*g0%theta]
        end if
        if (base > 0) then
            where (free(1:6, base)) p(1:6) = th(1:6, base)
        end if
        x = pack(p, free(1:np, mm))
    end function start

    pure real(dp) function step(x)
        real(dp), intent(in) :: x

        step = 1.0e-4_dp*max(1.0_dp, abs(x))
    end function step

    pure function shifted(x, qq, hh) result(z)
        real(dp), intent(in) :: x(:), hh
        integer, intent(in) :: qq
        real(dp) :: z(size(x))

        z = x
        z(qq) = z(qq) + hh
    end function shifted

    subroutine objective(xx, fx)
        real(dp), intent(in) :: xx(:)
        real(dp), intent(out) :: fx
        real(dp) :: l2(n), h2(n)

        call obs_ll(mcur, expand(mcur, xx), l2, h2)
        fx = -sum(l2)/n
        if (ieee_is_nan(fx) .or. fx > huge(1.0_dp)/8) fx = huge(1.0_dp)/8
    end subroutine objective

    function score_at(mm, x, s) result(g)
        integer, intent(in) :: mm, s
        real(dp), intent(in) :: x(:)
        real(dp) :: g(n), lp(n), lm(n), h(n), hh

        hh = 1.0e-5_dp*max(1.0_dp, abs(x(s)))
        call obs_ll(mm, expand(mm, shifted(x, s, hh)), lp, h)
        call obs_ll(mm, expand(mm, shifted(x, s, -hh)), lm, h)
        g = (lp - lm)/(2*hh)
    end function score_at

    subroutine invert(a, ainv)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ainv(:, :)
        real(dp) :: w(size(a, 1), 2*size(a, 1)), piv
        integer :: kk, qq, nn

        nn = size(a, 1)
        w = 0
        w(:, 1:nn) = a
        do qq = 1, nn
            w(qq, nn + qq) = 1
        end do
        do qq = 1, nn
            piv = w(qq, qq)
            w(qq, :) = w(qq, :)/piv
            do kk = 1, nn
                if (kk /= qq) w(kk, :) = w(kk, :) - w(kk, qq)*w(qq, :)
            end do
        end do
        ainv = w(:, nn + 1:)
    end subroutine invert
end program etf_iv_vol

! Does an outside measure (a related commodity's recent volatility, or an
! implied volatility index) predict a commodity's volatility beyond its own
! historical measures? RiskMetrics base model on front-contract returns.
!
! usage: related_vol follower_panel.txt [leader_panel.txt] [--iv FILE COLUMN]
!            [--iv-lag K] [--ohlc FILE] [--range-est K] [--fit-lambda]
!            [--lambda L] [--range-lambda L] [--tau-min T]
!            [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!
! The panels are from tools/futures_panel.py (--daily; --ohlc for the
! aligned open, high, low, settlement file). Each commodity's daily return
! is that of its front contract: the nearest contract with at least T years
! (default 0.02) to its last trading day, compared with the same contract's
! price on the previous date (no roll jump).
! Predictors of the return on date t, all known at the close of t - 1:
!   v_f   RiskMetrics EWMA variance of the follower's returns (decay L,
!         default 0.94, started from the mean of the first 60 squares);
!   v_r   with --ohlc, the EWMA (decay --range-lambda, default L) of the
!         follower's range proxy: squared overnight return plus Parkinson
!         (--range-est 1, default), Garman-Klass (2) or Rogers-Satchell (3),
!         r^2 without a usable bar;
!   x     the outside measure: the leader's EWMA variance (matched by date),
!         or with --iv the index column COLUMN of the CSV FILE (Date, then
!         index levels in percent; empty = missing) as (IV/100)^2/252, taken
!         on date t - 1 - K (K = --iv-lag, default 0; the index closes at
!         4:15 pm ET, after the futures settle, so K = 1 removes its edge).
! With Student-t errors of variance h, log-linear in the centered logs:
!   M0 RiskMetrics          h = v_f                               (nu only)
!   M1 own                  log h = c + a log v_f
!   M1r own + range         log h = c + a log v_f + a_r log v_r   (--ohlc)
!   M2 base + outside       the base (M1r with --ohlc, else M1) + b log x
!   M3 outside only         log h = c + b log x
! With --fit-lambda the decays of v_f and v_r are estimated (logit
! parameters) in every model that uses them. All models use the same dates:
! a follower return with every predictor available.
! Prints: log-likelihood, parameters, AIC, the estimates with sandwich
! (robust) standard errors, the decays, the Gaussian QLIKE mean(log h +
! r^2/h), and correlations of the predictors.
program related_vol
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_level_vol, only: lv_read_ohlc
    use qf_garch_fit, only: ohlc_variance
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    integer, parameter :: nmod = 5, ninit = 60, np = 7
    ! parameter vector: c, a, a_r, b, logit lam_f, logit lam_r, log(nu - 2)
    integer, parameter :: ic = 1, ia = 2, iar = 3, ib = 4, ilf = 5, ilr = 6, inu = 7
    real(dp), parameter :: pi = 3.141592653589793238_dp
    character(len=20), parameter :: mname(nmod) = [character(len=20) :: 'M0 RiskMetrics', 'M1 own', &
        'M1r own + range', 'M2 base + outside', 'M3 outside only']
    type(s97_panel) :: pf, pl
    character(len=512) :: pathf, pathl, arg, ivpath, ivcol, ohlcpath
    character(len=10) :: d0, d1
    real(dp) :: lam, lamr, tau_min
    integer :: ivlag, rest
    logical :: fitlam, use_range, use_iv
    ! by follower row: return, squared return, range proxy, log outside measure
    real(dp), allocatable :: rf(:), rf2(:), qf(:), lx(:), rl(:), ql(:), vl(:), ohlc(:, :, :)
    real(dp), allocatable :: r(:)
    integer, allocatable :: srow(:), lidx(:)
    real(dp) :: mlf, mlr, mlx
    logical :: free(np, nmod), have(nmod)
    real(dp) :: th(np, nmod), se(np, nmod), loglik(nmod), qlike(nmod), aic(nmod)
    integer :: na, i, j, n, im, mcur, k
    logical :: ok

    na = command_argument_count()
    if (na < 2) then
        write(error_unit, '(a)') 'usage: related_vol follower_panel.txt [leader_panel.txt] [--iv FILE COLUMN] ' &
            //'[--iv-lag K] [--ohlc FILE] [--range-est K] [--fit-lambda] [--lambda L] [--range-lambda L] ' &
            //'[--tau-min T] [--start YYYY-MM-DD] [--end YYYY-MM-DD]'
        error stop 1
    end if
    call get_command_argument(1, pathf)
    pathl = ''
    ivpath = ''
    ivcol = ''
    ohlcpath = ''
    ivlag = 0
    rest = 1
    fitlam = .false.
    lam = 0.94_dp
    lamr = -1
    tau_min = 0.02_dp
    d0 = '0000-00-00'
    d1 = '9999-99-99'
    i = 2
    call get_command_argument(2, arg)
    if (arg(1:2) /= '--') then
        pathl = arg
        i = 3
    end if
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--iv')
            call get_command_argument(i + 1, ivpath)
            call get_command_argument(i + 2, ivcol)
            i = i + 3
            cycle
        case ('--fit-lambda')
            fitlam = .true.
            i = i + 1
            cycle
        case ('--iv-lag')
            call get_command_argument(i + 1, arg)
            read(arg, *) ivlag
        case ('--ohlc')
            call get_command_argument(i + 1, ohlcpath)
        case ('--range-est')
            call get_command_argument(i + 1, arg)
            read(arg, *) rest
        case ('--lambda')
            call get_command_argument(i + 1, arg)
            read(arg, *) lam
        case ('--range-lambda')
            call get_command_argument(i + 1, arg)
            read(arg, *) lamr
        case ('--tau-min')
            call get_command_argument(i + 1, arg)
            read(arg, *) tau_min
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
    use_iv = len_trim(ivpath) > 0
    use_range = len_trim(ohlcpath) > 0
    if (use_iv .eqv. (len_trim(pathl) > 0)) error stop 'give one of a leader panel and --iv'
    if (lamr <= 0) lamr = lam

    call s97_read_panel(pathf, pf, ok)
    if (.not. ok) error stop 'cannot read the follower panel'
    if (use_range) then
        call lv_read_ohlc(ohlcpath, pf, ohlc, ok)
        if (.not. ok) error stop 'cannot read the OHLC file, or its dates differ from the panel'
    end if
    call front_returns(pf, tau_min, use_range, rf, qf)
    rf2 = rf**2

    ! outside measure by follower row, known at the close of row i - 1
    allocate(lx(pf%n))
    lx = ieee_value(1.0_dp, ieee_quiet_nan)
    if (use_iv) then
        call read_iv(ivpath, ivcol, pf, vl)       ! vl(i): index level on follower date i (NaN if none)
        do i = 2 + ivlag, pf%n
            if (.not. ieee_is_nan(vl(i - 1 - ivlag))) then
                if (vl(i - 1 - ivlag) > 0) lx(i) = log((vl(i - 1 - ivlag)/100)**2/252)
            end if
        end do
    else
        call s97_read_panel(pathl, pl, ok)
        if (.not. ok) error stop 'cannot read the leader panel'
        call front_returns(pl, tau_min, .false., rl, ql)
        call ewma(rl**2, lam, vl)
        allocate(lidx(pf%n))
        lidx = 0
        j = 1
        do i = 1, pf%n
            do while (j < pl%n .and. pl%date(j) < pf%date(i))
                j = j + 1
            end do
            if (pl%date(j) == pf%date(i)) lidx(i) = j
        end do
        do i = 1, pf%n
            if (lidx(i) > 0) lx(i) = log(vl(lidx(i)))
        end do
    end if

    ! sample: follower return, both own EWMAs started, outside measure
    block
        real(dp), allocatable :: v1(:), v2(:)
        logical :: insamp(pf%n)

        call ewma(rf2, lam, v1)
        call ewma(qf, lamr, v2)
        insamp = .false.
        do i = 2, pf%n
            if (pf%date(i) < d0 .or. pf%date(i) > d1) cycle
            if (ieee_is_nan(rf(i)) .or. ieee_is_nan(v1(i)) .or. ieee_is_nan(lx(i))) cycle
            if (use_range .and. ieee_is_nan(v2(i))) cycle
            insamp(i) = .true.
        end do
        n = count(insamp)
        if (n < 250) error stop 'too few dates with every predictor'
        srow = pack([(i, i = 1, pf%n)], insamp)
        r = rf(srow)
        mlf = sum(log(v1(srow)))/n
        mlr = 0
        if (use_range) mlr = sum(log(v2(srow)))/n
        mlx = sum(lx(srow))/n
    end block

    ! which parameters each model estimates
    free = .false.
    free(inu, :) = .true.
    free([ic, ia], 2:4) = .true.
    free(iar, 3:4) = use_range
    free(ib, 4:5) = .true.
    free(ic, 5) = .true.
    if (fitlam) then
        free(ilf, 2:4) = .true.
        free(ilr, 3:4) = use_range
    end if
    have = .true.
    have(3) = use_range

    write(output_unit, '(2a)') 'follower ', trim(pathf)
    if (use_iv) then
        write(output_unit, '(5a,i0)') 'outside measure: implied volatility ', trim(ivcol), ' from ', trim(ivpath), &
            ', lag ', ivlag
    else
        write(output_unit, '(3a)') 'outside measure: EWMA variance of ', trim(pathl), ' (matched by date)'
    end if
    if (use_range) write(output_unit, '(3a,i0)') 'range control from ', trim(ohlcpath), ', estimator ', rest
    write(output_unit, '(a,i0,5a,f5.3,a,f5.3,a,l1,a,f5.3)') 'returns ', n, ' (', pf%date(srow(1)), ' to ', &
        pf%date(srow(n)), '), EWMA decay ', lam, ', range decay ', lamr, ', decays estimated ', fitlam, &
        ', tau_min ', tau_min
    call print_corr()
    do im = 1, nmod
        if (.not. have(im)) cycle
        call fit(im, th(:, im), loglik(im), se(:, im), qlike(im))
        aic(im) = -2*loglik(im) + 2*count(free(:, im))
    end do
    write(output_unit, '(a)') '  model                   loglik  k        AIC    dAIC   a (se)          a_r (se)        ' &
        //'b (se)           t(b)  lam_f  lam_r     nu    QLIKE'
    do im = 1, nmod
        if (.not. have(im)) cycle
        k = count(free(:, im))
        write(output_unit, '(2x,a20,f12.2,i3,f11.2,f8.2)', advance='no') mname(im), loglik(im), k, aic(im), &
            aic(im) - minval(aic, mask=have)
        call put(ia, merge('   1            ', '   -            ', im == 1))
        call put(iar, '   -            ')
        call put(ib, '   -            ')
        if (free(ib, im)) then
            write(output_unit, '(f7.2)', advance='no') th(ib, im)/se(ib, im)
        else
            write(output_unit, '(a7)', advance='no') ''
        end if
        write(output_unit, '(2f7.3,f7.2,f9.4)') lam_of(th(:, im), ilf, lam), lam_of(th(:, im), ilr, lamr), &
            2 + exp(th(inu, im)), qlike(im)
    end do

contains

    subroutine put(q, blank)
        integer, intent(in) :: q
        character(len=*), intent(in) :: blank

        if (free(q, im)) then
            write(output_unit, '(f7.3,a,f5.3,a)', advance='no') th(q, im), ' (', se(q, im), ')  '
        else
            write(output_unit, '(a)', advance='no') blank
        end if
    end subroutine put

    pure real(dp) function lam_of(p, q, default) result(l)
        real(dp), intent(in) :: p(np), default
        integer, intent(in) :: q

        l = default
        if (p(q) /= 0) l = 1/(1 + exp(-p(q)))
    end function lam_of

    subroutine print_corr()
        real(dp) :: lf(n), lr(n), lxs(n)
        real(dp), allocatable :: v(:)

        call ewma(rf2, lam, v)
        lf = log(v(srow))
        lxs = lx(srow)
        write(output_unit, '(a,f6.3,a,f7.4)', advance='no') 'corr(log v_f, log x) ', corr(lf, lxs), &
            ';  annualized vol of returns ', sqrt(252*sum(r**2)/n)
        if (use_range) then
            call ewma(qf, lamr, v)
            lr = log(v(srow))
            write(output_unit, '(a,f6.3,a,f6.3,a,f6.3)', advance='no') ';  corr(log v_f, log v_r) ', corr(lf, lr), &
                ';  corr(log v_r, log x) ', corr(lr, lxs), ';  mean proxy / mean r^2', sum(qf(srow))/sum(r**2)
        end if
        write(output_unit, '(a,f7.4)') ';  mean sqrt(252 x) ', sum(sqrt(252*exp(lxs)))/n
    end subroutine print_corr

    ! front-contract return of each date (NaN if none): the nearest contract
    ! with tau >= tmin against its own price on the previous date; q is the
    ! range proxy when rng (r^2 without it or without a usable bar)
    subroutine front_returns(p, tmin, rng, ret, q)
        type(s97_panel), intent(in) :: p
        real(dp), intent(in) :: tmin
        logical, intent(in) :: rng
        real(dp), allocatable, intent(out) :: ret(:), q(:)
        integer :: i, j, k
        real(dp) :: v

        allocate(ret(p%n), q(p%n))
        ret = ieee_value(1.0_dp, ieee_quiet_nan)
        q = ret
        do i = 2, p%n
            do j = 1, p%m
                if (.not. ieee_is_nan(p%y(i, j)) .and. p%tau(i, j) >= tmin) exit
            end do
            if (j > p%m) cycle
            do k = 1, p%m
                if (abs(p%tdel(i - 1, k) - p%tdel(i, j)) < 1.0e-6_dp .and. .not. ieee_is_nan(p%y(i - 1, k))) then
                    ret(i) = p%y(i, j) - p%y(i - 1, k)
                    q(i) = ret(i)**2
                    if (rng) then
                        v = ohlc_variance(ohlc(i, j, 1), ohlc(i, j, 2), ohlc(i, j, 3), exp(p%y(i, j)), &
                            exp(p%y(i - 1, k)), rest, .true.)
                        if (.not. ieee_is_nan(v)) q(i) = v
                    end if
                    exit
                end if
            end do
        end do
    end subroutine front_returns

    ! v(i): EWMA of x through date i - 1 (NaN until ninit values); missing
    ! values leave it unchanged
    pure subroutine ewma(x, lambda, v)
        real(dp), intent(in) :: x(:), lambda
        real(dp), allocatable, intent(out) :: v(:)
        real(dp) :: s, cur
        integer :: i, cnt

        allocate(v(size(x)))
        v = ieee_value(1.0_dp, ieee_quiet_nan)
        s = 0
        cnt = 0
        cur = -1
        do i = 1, size(x)
            if (cur > 0) v(i) = cur
            if (ieee_is_nan(x(i))) cycle
            if (cnt < ninit) then
                s = s + x(i)
                cnt = cnt + 1
                if (cnt == ninit) cur = s/ninit
            else
                cur = lambda*cur + (1 - lambda)*x(i)
            end if
        end do
    end subroutine ewma

    ! index column col of the CSV (Date, levels) on each panel date
    subroutine read_iv(path, col, p, lev)
        character(len=*), intent(in) :: path, col
        type(s97_panel), intent(in) :: p
        real(dp), allocatable, intent(out) :: lev(:)
        character(len=4096) :: line
        character(len=64) :: tok(64)
        character(len=10), allocatable :: dts(:)
        real(dp), allocatable :: val(:)
        integer :: u, io, ntok, kc, nl, i, j

        open(newunit=u, file=path, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the implied volatility file'
        read(u, '(a)') line
        call split(line, tok, ntok)
        kc = 0
        do i = 2, ntok
            if (trim(tok(i)) == trim(col)) kc = i
        end do
        if (kc == 0) error stop 'column not found in the implied volatility file'
        allocate(dts(100000), val(100000))
        nl = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, tok, ntok)
            if (ntok < kc) cycle
            if (len_trim(tok(kc)) == 0) cycle
            nl = nl + 1
            dts(nl) = tok(1)(1:10)
            read(tok(kc), *, iostat=io) val(nl)
            if (io /= 0) nl = nl - 1
        end do
        close(u)
        if (nl == 0) error stop 'no values in the implied volatility column'
        allocate(lev(p%n))
        lev = ieee_value(1.0_dp, ieee_quiet_nan)
        j = 1
        do i = 1, p%n
            do while (j < nl .and. dts(j) < p%date(i))
                j = j + 1
            end do
            if (dts(j) == p%date(i)) lev(i) = val(j)
        end do
    end subroutine read_iv

    ! split a CSV line, keeping empty fields
    subroutine split(line, tok, ntok)
        character(len=*), intent(in) :: line
        character(len=*), intent(out) :: tok(:)
        integer, intent(out) :: ntok
        integer :: i0, i1

        ntok = 0
        tok = ''
        i0 = 1
        do
            i1 = index(line(i0:), ',')
            ntok = ntok + 1
            if (i1 == 0) then
                tok(ntok) = adjustl(line(i0:len_trim(line)))
                exit
            end if
            if (i1 > 1) tok(ntok) = adjustl(line(i0:i0 + i1 - 2))
            i0 = i0 + i1
            if (ntok == size(tok)) exit
        end do
    end subroutine split

    pure real(dp) function corr(x, y)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my

        mx = sum(x)/size(x)
        my = sum(y)/size(y)
        corr = sum((x - mx)*(y - my))/sqrt(sum((x - mx)**2)*sum((y - my)**2))
    end function corr

    ! full parameter vector of model m from its free parameters
    pure function expand(m, x) result(p)
        integer, intent(in) :: m
        real(dp), intent(in) :: x(:)
        real(dp) :: p(np)
        integer :: q, kk

        p = 0
        p(ic) = mlf
        p(ia) = 1
        p(inu) = log(4.0_dp)
        if (m == 5) p(ia) = 0
        kk = 0
        do q = 1, np
            if (free(q, m)) then
                kk = kk + 1
                p(q) = x(kk)
            end if
        end do
    end function expand

    pure function start(m) result(x)
        integer, intent(in) :: m
        real(dp), allocatable :: x(:)
        real(dp) :: p(np)

        p = 0
        p(ic) = mlf
        if (m == 5) p(ic) = mlx
        p(ia) = 1
        if (m == 3 .or. m == 4) p([ia, iar]) = [0.5_dp, 0.5_dp]
        p(ilf) = log(lam/(1 - lam))
        p(ilr) = log(lamr/(1 - lamr))
        p(inu) = log(4.0_dp)
        x = pack(p, free(:, m))
    end function start

    ! Student-t log-likelihood of each sample return, and log h
    pure subroutine obs_ll(p, l, lh)
        real(dp), intent(in) :: p(np)
        real(dp), intent(out) :: l(:), lh(:)
        real(dp), allocatable :: v(:)
        real(dp) :: nu, cst, lf

        nu = 2 + exp(p(inu))
        cst = log_gamma(0.5_dp*(nu + 1)) - log_gamma(0.5_dp*nu) - 0.5_dp*log(pi*(nu - 2))
        lh = p(ic)
        if (p(ia) /= 0) then
            lf = lam
            if (p(ilf) /= 0) lf = 1/(1 + exp(-p(ilf)))
            call ewma(rf2, lf, v)
            lh = lh + p(ia)*(log(v(srow)) - mlf)
        end if
        if (p(iar) /= 0) then
            lf = lamr
            if (p(ilr) /= 0) lf = 1/(1 + exp(-p(ilr)))
            call ewma(qf, lf, v)
            lh = lh + p(iar)*(log(v(srow)) - mlr)
        end if
        if (p(ib) /= 0) lh = lh + p(ib)*(lx(srow) - mlx)
        l = cst - 0.5_dp*lh - 0.5_dp*(nu + 1)*log(1 + r**2/((nu - 2)*exp(lh)))
    end subroutine obs_ll

    subroutine fit(m, p, lmax, sep, qlk)
        integer, intent(in) :: m
        real(dp), intent(out) :: p(np), lmax, sep(np), qlk
        real(dp), allocatable :: x(:), sc(:, :), hs(:, :), hinv(:, :), v(:, :)
        real(dp) :: f, l(n), lh(n)
        integer :: kf, it, q, s
        logical :: conv

        kf = count(free(:, m))
        x = start(m)
        mcur = m
        call bfgs_minimize_fd(objective, x, 1000, 1.0e-7_dp, f, it, conv)
        p = expand(m, x)
        call obs_ll(p, l, lh)
        lmax = sum(l)
        qlk = sum(lh + r**2/exp(lh))/n
        ! sandwich: scores and Hessian by central differences
        allocate(sc(n, kf), hs(kf, kf), hinv(kf, kf), v(kf, kf))
        do q = 1, kf
            sc(:, q) = score_at(m, x, q)
        end do
        do q = 1, kf
            do s = 1, kf
                hs(s, q) = -(sum(score_at(m, shifted(x, q, 1.0e-4_dp), s)) - &
                    sum(score_at(m, shifted(x, q, -1.0e-4_dp), s)))/2.0e-4_dp
            end do
        end do
        hs = 0.5_dp*(hs + transpose(hs))
        call invert(hs, hinv)
        v = matmul(hinv, matmul(matmul(transpose(sc), sc), hinv))
        sep = 0
        s = 0
        do q = 1, np
            if (free(q, m)) then
                s = s + 1
                sep(q) = sqrt(max(v(s, s), 0.0_dp))
            end if
        end do
        if (.not. conv) write(output_unit, '(3a)') '  (', trim(mname(m)), ' did not converge)'
    end subroutine fit

    pure function shifted(x, q, h) result(y)
        real(dp), intent(in) :: x(:), h
        integer, intent(in) :: q
        real(dp) :: y(size(x))

        y = x
        y(q) = y(q) + h
    end function shifted

    ! mean negative log-likelihood of model mcur
    subroutine objective(xx, fx)
        real(dp), intent(in) :: xx(:)
        real(dp), intent(out) :: fx
        real(dp) :: l2(n), lh2(n)

        call obs_ll(expand(mcur, xx), l2, lh2)
        fx = -sum(l2)/n
        if (ieee_is_nan(fx)) fx = huge(1.0_dp)
    end subroutine objective

    ! score of free parameter s at x, by central differences
    function score_at(m, x, s) result(g)
        integer, intent(in) :: m, s
        real(dp), intent(in) :: x(:)
        real(dp) :: g(n), lp(n), lm(n), lh(n)
        real(dp), parameter :: h = 1.0e-5_dp

        call obs_ll(expand(m, shifted(x, s, h)), lp, lh)
        call obs_ll(expand(m, shifted(x, s, -h)), lm, lh)
        g = (lp - lm)/(2*h)
    end function score_at

    ! Gauss-Jordan inverse of a small symmetric positive definite matrix
    subroutine invert(a, ainv)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ainv(:, :)
        real(dp) :: w(size(a, 1), 2*size(a, 1)), piv
        integer :: kk, q, nn

        nn = size(a, 1)
        w = 0
        w(:, 1:nn) = a
        do q = 1, nn
            w(q, nn + q) = 1
        end do
        do q = 1, nn
            piv = w(q, q)
            w(q, :) = w(q, :)/piv
            do kk = 1, nn
                if (kk /= q) w(kk, :) = w(kk, :) - w(kk, q)*w(q, :)
            end do
        end do
        ainv = w(:, nn + 1:)
    end subroutine invert
end program related_vol

! Does 15-minute intraday data predict a futures market's daily volatility
! better than daily closes and daily ranges?
!
! usage: intraday_rv ROOT.csv [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!
! ROOT.csv comes from tools/kibot_rv.py: per date the most active contract's
! close-to-close return y (from the last 15-minute bar of the previous
! session to that of this one), the session open, high, low and close, and
! the realized measures of its bar returns: rv = sum r^2, bipower bv,
! semivariances rsn and rsp, quarticity rq. The daily range proxy q is the
! squared gap from the previous close to the open plus Parkinson.
! Predictors of date t use dates up to t - 1. HAR terms (Corsi 2009) are the
! logs of the previous day's value and of the means over the previous 5 and
! 22 dates.
! Part A, the daily return: Student-t errors of variance h, log h linear in
! centered predictors, compared by log-likelihood and AIC, with sandwich t
! statistics:
!   EWMAs (decays estimated) of y^2, q and rv, alone and together;
!   HAR-RV; HAR-RV + the y^2 and q EWMAs; HAR-RS (the previous day's rv
!   split into negative and positive semivariance; Patton and Sheppard
!   2015); HAR-CJ (bipower HAR terms plus the previous day's jump share
!   max(rv - bv, 0)/rv; Andersen, Bollerslev and Diebold 2007); HARQ (the
!   daily loading falls with the measurement error 0.5 log rq - log rv;
!   Bollerslev, Patton and Quaedvlieg 2016); HAR in the daily range alone.
! Part B, realized variance itself: OLS of log(mean rv over t..t+H-1),
! H = 1, 5 and 22, on HAR sets from squared returns (5 and 22 days), daily
! ranges, rv, rv plus ranges, semivariances, bipower and jumps, and rv with
! the quarticity interaction: R^2 and Newey-West t statistics.
program intraday_rv
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_garch_fit, only: ohlc_variance
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    integer, parameter :: ncol = 15, nser = 3, ninit = 60, maxp = 2 + ncol + 2*nser + 1
    real(dp), parameter :: pi = 3.141592653589793238_dp
    ! fixed regressor columns
    integer, parameter :: c_rvd = 1, c_rvw = 2, c_rvm = 3, c_rsn = 4, c_rsp = 5, c_bvd = 6, c_bvw = 7, c_bvm = 8, &
        c_jmp = 9, c_rq = 10, c_qd = 11, c_qw = 12, c_qm = 13, c_y2w = 14, c_y2m = 15
    character(len=8), parameter :: cname(ncol) = [character(len=8) :: 'rv_d', 'rv_w', 'rv_m', 'rsn_d', 'rsp_d', &
        'bv_d', 'bv_w', 'bv_m', 'jump_d', 'rv_d*rq', 'q_d', 'q_w', 'q_m', 'y2_w', 'y2_m']
    character(len=4), parameter :: sname(nser) = ['y^2 ', 'q   ', 'rv  ']
    character(len=1024) :: path, arg
    character(len=10) :: d0, d1
    character(len=10), allocatable :: dt(:)
    real(dp), allocatable :: y(:), q(:), rv(:), bv(:), rsn(:), rsp(:), rq(:), ser(:, :), xall(:, :)
    integer, allocatable :: srow(:)
    real(dp), allocatable :: x(:, :), r(:)
    real(dp) :: mser(nser), fl
    integer :: nd, n, na, i, m, nm
    ! Part A models: fixed columns and EWMA series
    integer, parameter :: maxm = 16
    logical :: usec(ncol, maxm), uses(nser, maxm)
    character(len=34) :: mname(maxm)
    real(dp) :: loglik(maxm), aic(maxm)
    real(dp), allocatable :: est(:, :), se(:, :)
    integer :: mcur

    na = command_argument_count()
    if (na < 1) then
        write(error_unit, '(a)') 'usage: intraday_rv ROOT.csv [--start YYYY-MM-DD] [--end YYYY-MM-DD]'
        error stop 1
    end if
    call get_command_argument(1, path)
    d0 = '2010-01-01'
    d1 = '9999-99-99'
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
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
    call read_csv(trim(path))
    call build()

    write(output_unit, '(3a)') 'file ', trim(path), ''
    write(output_unit, '(a,i0,5a)') 'returns ', n, ' (', dt(srow(1)), ' to ', dt(srow(n)), ')'
    write(output_unit, '(a,3f8.4,a,f7.3,a,f7.3)') 'annualized vol: returns, sqrt(mean rv), sqrt(mean q):', &
        sqrt(252*sum(y(srow)**2)/n), sqrt(252*sum(rv(srow))/n), sqrt(252*sum(q(srow))/n), &
        ';  mean bv/rv', sum(bv(srow))/sum(rv(srow)), ';  mean rsn/rv', sum(rsn(srow))/sum(rv(srow))
    write(output_unit, '(a,3f7.3)') 'corr of log rv_{t-1} with log q_{t-1}, log y^2 EWMA, log rv EWMA:', &
        corr(x(:, c_rvd), x(:, c_qd)), corr(x(:, c_rvd), lser(1, 0.94_dp)), corr(x(:, c_rvd), lser(3, 0.94_dp))

    call part_a()
    call part_b()

contains

    ! ---------------- data ----------------

    subroutine read_csv(file)
        character(len=*), intent(in) :: file
        character(len=1024) :: line
        character(len=40) :: tok(20)
        integer :: u, io, nt, cap, k
        real(dp) :: v(15), o, h, l, c, pc

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the file'
        read(u, '(a)') line
        cap = 20000
        allocate(dt(cap), y(cap), q(cap), rv(cap), bv(cap), rsn(cap), rsp(cap), rq(cap))
        nd = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split_csv(line, tok, nt)
            if (nt < 15) cycle
            nd = nd + 1
            if (nd > cap) error stop 'too many rows'
            dt(nd) = tok(1)(1:10)
            do k = 3, 15
                read(tok(k), *) v(k)
            end do
            y(nd) = v(3)
            o = v(4)
            h = v(5)
            l = v(6)
            c = v(7)
            pc = v(8)
            q(nd) = ohlc_variance(o, h, l, c, pc, 1, .true.)
            if (ieee_is_nan(q(nd))) q(nd) = y(nd)**2
            rv(nd) = v(11)
            bv(nd) = v(12)
            rsn(nd) = v(13)
            rsp(nd) = v(14)
            rq(nd) = v(15)
        end do
        close(u)
        dt = dt(1:nd)
        y = y(1:nd)
        q = q(1:nd)
        rv = rv(1:nd)
        bv = bv(1:nd)
        rsn = rsn(1:nd)
        rsp = rsp(1:nd)
        rq = rq(1:nd)
    end subroutine read_csv

    ! regressors of each date (known at t - 1) and the sample
    subroutine build()
        integer :: t, k
        logical :: ins(nd)

        fl = 1.0e-4_dp*sum(rv)/nd          ! floor for logs of near-zero values
        allocate(xall(nd, ncol))
        xall = ieee_value(1.0_dp, ieee_quiet_nan)
        do t = 23, nd
            xall(t, c_rvd) = lg(rv(t - 1))
            xall(t, c_rvw) = lg(sum(rv(t - 5:t - 1))/5)
            xall(t, c_rvm) = lg(sum(rv(t - 22:t - 1))/22)
            xall(t, c_rsn) = lg(rsn(t - 1))
            xall(t, c_rsp) = lg(rsp(t - 1))
            xall(t, c_bvd) = lg(bv(t - 1))
            xall(t, c_bvw) = lg(sum(bv(t - 5:t - 1))/5)
            xall(t, c_bvm) = lg(sum(bv(t - 22:t - 1))/22)
            xall(t, c_jmp) = max(rv(t - 1) - bv(t - 1), 0.0_dp)/rv(t - 1)
            xall(t, c_rq) = 0.5_dp*lg(rq(t - 1)) - lg(rv(t - 1))      ! interacted below, after centering
            xall(t, c_qd) = lg(q(t - 1))
            xall(t, c_qw) = lg(sum(q(t - 5:t - 1))/5)
            xall(t, c_qm) = lg(sum(q(t - 22:t - 1))/22)
            xall(t, c_y2w) = lg(sum(y(t - 5:t - 1)**2)/5)
            xall(t, c_y2m) = lg(sum(y(t - 22:t - 1)**2)/22)
        end do
        allocate(ser(nd, nser))
        ser(:, 1) = y**2
        ser(:, 2) = q
        ser(:, 3) = rv
        ins = .false.
        do t = 23 + ninit, nd
            if (dt(t) >= d0 .and. dt(t) <= d1) ins(t) = .true.
        end do
        n = count(ins)
        if (n < 500) error stop 'too few dates'
        srow = pack([(t, t = 1, nd)], ins)
        x = xall(srow, :)
        do k = 1, ncol
            x(:, k) = x(:, k) - sum(x(:, k))/n
        end do
        x(:, c_rq) = x(:, c_rvd)*x(:, c_rq)
        x(:, c_rq) = x(:, c_rq) - sum(x(:, c_rq))/n
        r = y(srow)
        do k = 1, nser
            mser(k) = sum(lser(k, 0.94_dp))/n
        end do
    end subroutine build

    pure real(dp) function lg(v)
        real(dp), intent(in) :: v
        lg = log(max(v, fl))
    end function lg

    ! log EWMA of series k with decay lam at the sample dates (through t - 1)
    function lser(k, lam) result(l)
        integer, intent(in) :: k
        real(dp), intent(in) :: lam
        real(dp) :: l(n)
        real(dp), allocatable :: v(:)

        call ewma(ser(:, k), lam, v)
        l = log(v(srow))
    end function lser

    pure subroutine ewma(xs, lambda, v)
        real(dp), intent(in) :: xs(:), lambda
        real(dp), allocatable, intent(out) :: v(:)
        real(dp) :: s, cur
        integer :: ii, cnt

        allocate(v(size(xs)))
        v = ieee_value(1.0_dp, ieee_quiet_nan)
        s = 0
        cnt = 0
        cur = -1
        do ii = 1, size(xs)
            if (cur > 0) v(ii) = cur
            if (cnt < ninit) then
                s = s + xs(ii)
                cnt = cnt + 1
                if (cnt == ninit) cur = s/ninit
            else
                cur = lambda*cur + (1 - lambda)*xs(ii)
            end if
        end do
    end subroutine ewma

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

    pure real(dp) function corr(a, b)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: ma, mb

        ma = sum(a)/size(a)
        mb = sum(b)/size(b)
        corr = sum((a - ma)*(b - mb))/sqrt(sum((a - ma)**2)*sum((b - mb)**2))
    end function corr

    ! ---------------- Part A: the daily return ----------------

    subroutine add(label, cols, sers)
        character(len=*), intent(in) :: label
        integer, intent(in) :: cols(:), sers(:)

        nm = nm + 1
        mname(nm) = label
        usec(:, nm) = .false.
        uses(:, nm) = .false.
        usec(cols, nm) = .true.
        uses(sers, nm) = .true.
    end subroutine add

    subroutine part_a()
        integer :: kk, j, np
        character(len=12) :: lab

        nm = 0
        call add('EWMA y^2 (close)', [integer ::], [1])
        call add('EWMA q (daily range)', [integer ::], [2])
        call add('EWMA rv (15-minute)', [integer ::], [3])
        call add('EWMA y^2 + q', [integer ::], [1, 2])
        call add('EWMA y^2 + q + rv', [integer ::], [1, 2, 3])
        call add('HAR in q (daily range)', [c_qd, c_qw, c_qm], [integer ::])
        call add('HAR-RV', [c_rvd, c_rvw, c_rvm], [integer ::])
        call add('HAR-RV + EWMA y^2 + q', [c_rvd, c_rvw, c_rvm], [1, 2])
        call add('HAR-RV + HAR q', [c_rvd, c_rvw, c_rvm, c_qd, c_qw, c_qm], [integer ::])
        call add('HAR-RS (semivariances)', [c_rsn, c_rsp, c_rvw, c_rvm], [integer ::])
        call add('HAR-CJ (bipower + jump)', [c_bvd, c_bvw, c_bvm, c_jmp], [integer ::])
        call add('HARQ', [c_rvd, c_rvw, c_rvm, c_rq], [integer ::])
        allocate(est(maxp, nm), se(maxp, nm))
        do m = 1, nm
            call fit(m)
            np = count(usec(:, m)) + 2*count(uses(:, m)) + 2
            aic(m) = -2*loglik(m) + 2*np
        end do
        write(output_unit, '(a)') 'Part A: daily return, Student-t, log h linear in the centered predictors'
        write(output_unit, '(a)') '  model                                     loglik  k        AIC    dAIC   loadings (t); EWMA decays'
        do m = 1, nm
            np = count(usec(:, m)) + 2*count(uses(:, m)) + 2
            write(output_unit, '(2x,a34,f14.2,i3,f11.2,f8.2)', advance='no') mname(m), loglik(m), np, aic(m), &
                aic(m) - minval(aic(1:nm))
            j = 2
            do kk = 1, ncol
                if (.not. usec(kk, m)) cycle
                write(output_unit, '(2x,a,f7.3,a,f6.1,a)', advance='no') trim(cname(kk))//' ', est(j, m), ' (', &
                    tval(j, m), ')'
                j = j + 1
            end do
            do kk = 1, nser
                if (.not. uses(kk, m)) cycle
                lab = 'ew_'//trim(sname(kk))
                write(output_unit, '(2x,a,f7.3,a,f6.1,a,f6.3)', advance='no') trim(lab)//' ', est(j, m), ' (', &
                    tval(j, m), ') lam', 1/(1 + exp(-est(j + 1, m)))
                j = j + 2
            end do
            write(output_unit, '(a,f6.2)') '  nu', 2 + exp(est(j, m))
        end do
    end subroutine part_a

    real(dp) function tval(j, mm)
        integer, intent(in) :: j, mm

        tval = 0
        if (se(j, mm) > 0) tval = est(j, mm)/se(j, mm)
    end function tval

    ! parameter layout of model mm: c, fixed loadings, (loading, logit decay) per series, log(nu - 2)
    pure integer function npar(mm)
        integer, intent(in) :: mm

        npar = 2 + count(usec(:, mm)) + 2*count(uses(:, mm))
    end function npar

    pure subroutine obs_ll(mm, p, l, lh)
        integer, intent(in) :: mm
        real(dp), intent(in) :: p(:)
        real(dp), intent(out) :: l(:), lh(:)
        real(dp), allocatable :: v(:)
        real(dp) :: nu, cst
        integer :: kk, j

        lh = p(1)
        j = 2
        do kk = 1, ncol
            if (.not. usec(kk, mm)) cycle
            lh = lh + p(j)*x(:, kk)
            j = j + 1
        end do
        do kk = 1, nser
            if (.not. uses(kk, mm)) cycle
            call ewma(ser(:, kk), 1/(1 + exp(-p(j + 1))), v)
            lh = lh + p(j)*(log(v(srow)) - mser(kk))
            j = j + 2
        end do
        nu = 2 + exp(p(j))
        cst = log_gamma(0.5_dp*(nu + 1)) - log_gamma(0.5_dp*nu) - 0.5_dp*log(pi*(nu - 2))
        l = cst - 0.5_dp*lh - 0.5_dp*(nu + 1)*log(1 + r**2/((nu - 2)*exp(lh)))
    end subroutine obs_ll

    subroutine fit(mm)
        integer, intent(in) :: mm
        real(dp), allocatable :: p(:), sc(:, :), hs(:, :), hinv(:, :), v(:, :)
        real(dp) :: f, l(n), lh(n)
        integer :: kf, it, qq, s, j, kk
        logical :: cv

        kf = npar(mm)
        allocate(p(kf))
        p(1) = log(sum(r**2)/n)
        j = 2
        do kk = 1, ncol
            if (.not. usec(kk, mm)) cycle
            p(j) = 0.3_dp
            if (kk == c_jmp .or. kk == c_rq) p(j) = 0
            j = j + 1
        end do
        do kk = 1, nser
            if (.not. uses(kk, mm)) cycle
            p(j) = 1.0_dp/count(uses(:, mm))
            p(j + 1) = log(0.94_dp/0.06_dp)
            j = j + 2
        end do
        p(j) = log(4.0_dp)
        mcur = mm
        call bfgs_minimize_fd(objective, p, 2000, 1.0e-7_dp, f, it, cv)
        if (.not. cv) call bfgs_minimize_fd(objective, p, 2000, 1.0e-7_dp, f, it, cv)
        if (.not. cv) write(output_unit, '(3a)') '  (', trim(mname(mm)), ' did not converge)'
        call obs_ll(mm, p, l, lh)
        loglik(mm) = sum(l)
        est(:, mm) = 0
        est(1:kf, mm) = p
        allocate(sc(n, kf), hs(kf, kf), hinv(kf, kf), v(kf, kf))
        do qq = 1, kf
            sc(:, qq) = score_at(mm, p, qq)
        end do
        do qq = 1, kf
            do s = 1, kf
                hs(s, qq) = -(sum(score_at(mm, shifted(p, qq, 1.0e-4_dp), s)) - &
                    sum(score_at(mm, shifted(p, qq, -1.0e-4_dp), s)))/2.0e-4_dp
            end do
        end do
        hs = 0.5_dp*(hs + transpose(hs))
        call invert(hs, hinv)
        v = matmul(hinv, matmul(matmul(transpose(sc), sc), hinv))
        se(:, mm) = 0
        do qq = 1, kf
            se(qq, mm) = sqrt(max(v(qq, qq), 0.0_dp))
        end do
    end subroutine fit

    subroutine objective(xx, fx)
        real(dp), intent(in) :: xx(:)
        real(dp), intent(out) :: fx
        real(dp) :: l2(n), lh2(n)

        call obs_ll(mcur, xx, l2, lh2)
        fx = -sum(l2)/n
        if (ieee_is_nan(fx)) fx = huge(1.0_dp)/8
    end subroutine objective

    function score_at(mm, p, s) result(g)
        integer, intent(in) :: mm, s
        real(dp), intent(in) :: p(:)
        real(dp) :: g(n), lp(n), lm(n), lh(n)
        real(dp), parameter :: h = 1.0e-5_dp

        call obs_ll(mm, shifted(p, s, h), lp, lh)
        call obs_ll(mm, shifted(p, s, -h), lm, lh)
        g = (lp - lm)/(2*h)
    end function score_at

    pure function shifted(p, qq, h) result(z)
        real(dp), intent(in) :: p(:), h
        integer, intent(in) :: qq
        real(dp) :: z(size(p))

        z = p
        z(qq) = z(qq) + h
    end function shifted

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

    ! ---------------- Part B: log realized variance ----------------

    subroutine part_b()
        integer, parameter :: nb = 7, nh = 3
        integer, parameter :: hz(nh) = [1, 5, 22]
        character(len=30), parameter :: bname(nb) = [character(len=30) :: 'HAR in y^2 (5, 22 days)', &
            'HAR in q (daily range)', 'HAR-RV', 'HAR-RV + HAR q', 'HAR-RS', 'HAR-CJ', 'HARQ']
        integer :: sets(6, nb), nset(nb), ib, ih, t, nn, kk, lags
        real(dp) :: r2(nb, nh), bcoef(7), tst(7), r2v
        real(dp), allocatable :: z(:), xx(:, :)
        character(len=240) :: coefs(nb)

        sets = 0
        nset = [2, 3, 3, 6, 4, 4, 4]
        sets(1:2, 1) = [c_y2w, c_y2m]
        sets(1:3, 2) = [c_qd, c_qw, c_qm]
        sets(1:3, 3) = [c_rvd, c_rvw, c_rvm]
        sets(1:6, 4) = [c_rvd, c_rvw, c_rvm, c_qd, c_qw, c_qm]
        sets(1:4, 5) = [c_rsn, c_rsp, c_rvw, c_rvm]
        sets(1:4, 6) = [c_bvd, c_bvw, c_bvm, c_jmp]
        sets(1:4, 7) = [c_rvd, c_rvw, c_rvm, c_rq]
        write(output_unit, '(a)') 'Part B: OLS of log(mean rv over t..t+H-1) on HAR sets; R^2 by H, ' &
            //'and for H = 1 the slopes (Newey-West t)'
        write(output_unit, '(2x,a30,3(a6,i2),a)') 'regressors', ('   H =', hz(ih), ih = 1, nh), '   slopes at H = 1'
        do ib = 1, nb
            do ih = 1, nh
                nn = n - hz(ih) + 1
                do while (srow(nn) + hz(ih) - 1 > nd)
                    nn = nn - 1
                end do
                allocate(z(nn), xx(nn, nset(ib) + 1))
                do t = 1, nn
                    z(t) = log(max(sum(rv(srow(t):srow(t) + hz(ih) - 1))/hz(ih), 1.0e-4_dp*sum(rv)/nd))
                end do
                xx(:, 1) = 1
                do kk = 1, nset(ib)
                    xx(:, kk + 1) = x(1:nn, sets(kk, ib))
                end do
                lags = hz(ih) + 5
                call ols(z, xx, lags, bcoef(1:nset(ib) + 1), tst(1:nset(ib) + 1), r2v)
                r2(ib, ih) = r2v
                if (ih == 1) then
                    coefs(ib) = ''
                    do kk = 1, nset(ib)
                        write(coefs(ib)(len_trim(coefs(ib)) + 2:), '(a,f6.2,a,f5.1,a)') trim(cname(sets(kk, ib)))//' ', &
                            bcoef(kk + 1), '(', tst(kk + 1), ')'
                    end do
                end if
                deallocate(z, xx)
            end do
            write(output_unit, '(2x,a30,3f8.3,2x,a)') bname(ib), r2(ib, :), trim(coefs(ib))
        end do
    end subroutine part_b

    ! OLS of z on xx with Newey-West (Bartlett, L lags) t statistics and R^2
    subroutine ols(z, xx, lags, b, t, r2)
        real(dp), intent(in) :: z(:), xx(:, :)
        integer, intent(in) :: lags
        real(dp), intent(out) :: b(:), t(:), r2
        real(dp) :: xtx(size(xx, 2), size(xx, 2)), xi(size(xx, 2), size(xx, 2)), e(size(z)), &
            s(size(xx, 2), size(xx, 2)), g(size(xx, 2), size(xx, 2)), v(size(xx, 2), size(xx, 2)), w
        integer :: k, j, nn

        nn = size(z)
        xtx = matmul(transpose(xx), xx)
        call invert(xtx, xi)
        b = matmul(xi, matmul(transpose(xx), z))
        e = z - matmul(xx, b)
        r2 = 1 - sum(e**2)/sum((z - sum(z)/nn)**2)
        s = 0
        do j = 0, lags
            w = 1 - real(j, dp)/(lags + 1)
            g = 0
            do k = j + 1, nn
                g = g + e(k)*e(k - j)*spread_outer(xx(k, :), xx(k - j, :))
            end do
            if (j == 0) then
                s = s + g
            else
                s = s + w*(g + transpose(g))
            end if
        end do
        v = matmul(xi, matmul(s, xi))
        do k = 1, size(b)
            t(k) = b(k)/sqrt(max(v(k, k), tiny(1.0_dp)))
        end do
    end subroutine ols

    pure function spread_outer(a, b) result(o)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: o(size(a), size(b))
        integer :: k

        do k = 1, size(b)
            o(:, k) = a*b(k)
        end do
    end function spread_outer
end program intraday_rv

! Does a related commodity's recent volatility predict a commodity's
! volatility beyond its own? RiskMetrics base model on front-contract
! returns.
!
! usage: related_vol follower_panel.txt leader_panel.txt [--lambda L]
!            [--tau-min T] [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!
! The panels are from tools/futures_panel.py (--daily). Each commodity's
! daily return is that of its front contract: the nearest contract with at
! least T years (default 0.02) to its last trading day, compared with the
! same contract's price on the previous date, so the series rolls about a
! week before expiry without a roll jump. v_f and v_L are RiskMetrics EWMA
! variances (decay L, default 0.94, started from the mean of the first 60
! squared returns) of the follower and the leader through the previous
! date; the leader is matched by date. With Student-t errors of variance h:
!   M0 RiskMetrics          h = v_f                                (nu only)
!   M1 own, calibrated      log h = c + a (log v_f - m_f)
!   M2 own + leader         log h = c + a (log v_f - m_f) + b (log v_L - m_L)
!   M3 leader only          log h = c + b (log v_L - m_L)
! (m_f, m_L the sample means of the logs) fitted by maximum likelihood on
! the dates where both EWMAs exist and the follower has a return.
! Prints: log-likelihood, parameters, AIC, the estimates with sandwich
! (robust) standard errors, the Gaussian QLIKE mean(log h + r^2/h), and
! corr(log v_f, log v_L) and corr(r_f, r_L).
program related_vol
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    integer, parameter :: nmod = 4, ninit = 60
    real(dp), parameter :: pi = 3.141592653589793238_dp
    character(len=20), parameter :: mname(nmod) = [character(len=20) :: 'M0 RiskMetrics', 'M1 own, calibrated', &
        'M2 own + leader', 'M3 leader only']
    ! free parameters (c, a, b, log(nu - 2)) of each model
    logical, parameter :: free(4, nmod) = reshape([.false., .false., .false., .true., .true., .true., .false., .true., &
        .true., .true., .true., .true., .true., .false., .true., .true.], [4, nmod])
    type(s97_panel) :: pf, pl
    character(len=512) :: pathf, pathl, arg
    character(len=10) :: d0, d1
    real(dp) :: lam, tau_min, mf, ml, cfl, crr
    real(dp), allocatable :: rf(:), rl(:), vf(:), vl(:), r(:), lf(:), ll_(:), rlx(:)
    character(len=10), allocatable :: dsel(:)
    real(dp) :: th(4, nmod), se(4, nmod), loglik(nmod), qlike(nmod)
    integer :: na, i, k, n, im, j, nf, mcur
    integer, allocatable :: lidx(:)
    logical :: ok

    na = command_argument_count()
    if (na < 2) then
        write(error_unit, '(a)') 'usage: related_vol follower_panel.txt leader_panel.txt [--lambda L] [--tau-min T] ' &
            //'[--start YYYY-MM-DD] [--end YYYY-MM-DD]'
        error stop 1
    end if
    call get_command_argument(1, pathf)
    call get_command_argument(2, pathl)
    lam = 0.94_dp
    tau_min = 0.02_dp
    d0 = '0000-00-00'
    d1 = '9999-99-99'
    i = 3
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--lambda')
            call get_command_argument(i + 1, arg)
            read(arg, *) lam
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
    call s97_read_panel(pathf, pf, ok)
    if (.not. ok) error stop 'cannot read the follower panel'
    call s97_read_panel(pathl, pl, ok)
    if (.not. ok) error stop 'cannot read the leader panel'

    call front_returns(pf, tau_min, rf)
    call front_returns(pl, tau_min, rl)
    call ewma(rf, lam, vf)
    call ewma(rl, lam, vl)
    ! leader row of each follower date (0 if absent); both panels are sorted
    allocate(lidx(pf%n))
    lidx = 0
    j = 1
    do i = 1, pf%n
        do while (j < pl%n .and. pl%date(j) < pf%date(i))
            j = j + 1
        end do
        if (pl%date(j) == pf%date(i)) lidx(i) = j
    end do
    ! sample: follower return, both EWMAs (through the previous date)
    allocate(r(pf%n), lf(pf%n), ll_(pf%n), rlx(pf%n), dsel(pf%n))
    n = 0
    do i = 2, pf%n
        if (pf%date(i) < d0 .or. pf%date(i) > d1) cycle
        if (ieee_is_nan(rf(i)) .or. ieee_is_nan(vf(i)) .or. lidx(i) == 0) cycle
        if (ieee_is_nan(vl(lidx(i)))) cycle
        n = n + 1
        r(n) = rf(i)
        lf(n) = log(vf(i))
        ll_(n) = log(vl(lidx(i)))
        rlx(n) = rl(lidx(i))
        dsel(n) = pf%date(i)
    end do
    if (n < 250) error stop 'too few common dates'
    r = r(1:n)
    lf = lf(1:n)
    ll_ = ll_(1:n)
    rlx = rlx(1:n)
    mf = sum(lf)/n
    ml = sum(ll_)/n
    lf = lf - mf
    ll_ = ll_ - ml
    cfl = corr(lf, ll_)
    nf = count(.not. ieee_is_nan(rlx))
    crr = corr(pack(r, .not. ieee_is_nan(rlx)), pack(rlx, .not. ieee_is_nan(rlx)))

    write(output_unit, '(4a)') 'follower ', trim(pathf), ', leader ', trim(pathl)
    write(output_unit, '(a,i0,5a,f5.3,a,f5.3)') 'returns ', n, ' (', dsel(1), ' to ', dsel(n), '), EWMA decay ', lam, &
        ', tau_min ', tau_min
    write(output_unit, '(a,f6.3,a,f6.3,a,f7.4,a,f7.4)') 'corr(log v_f, log v_L) ', cfl, ';  corr(r_f, r_L) ', crr, &
        ';  annualized vol f, L ', sqrt(252*sum(r**2)/n), ' ', sqrt(252*sum(pack(rlx, .not. ieee_is_nan(rlx))**2)/nf)
    do im = 1, nmod
        call fit(im, th(:, im), loglik(im), se(:, im), qlike(im))
    end do
    write(output_unit, '(a)') '  model                   loglik  k        AIC    dAIC      a (se)            ' &
        //'b (se)           t(b)     nu   QLIKE'
    do im = 1, nmod
        k = count(free(:, im))
        write(output_unit, '(2x,a20,f12.2,i3,f11.2,f8.2)', advance='no') mname(im), loglik(im), k, &
            -2*loglik(im) + 2*k, -2*(loglik(im) - k) - minval(-2*(loglik - count(free, dim=1)))
        if (free(2, im)) then
            write(output_unit, '(f8.3,a,f6.3,a)', advance='no') th(2, im), ' (', se(2, im), ')   '
        else
            write(output_unit, '(a)', advance='no') merge('   1                ', '   -                ', im == 1)
        end if
        if (free(3, im)) then
            write(output_unit, '(f8.3,a,f6.3,a,f6.2)', advance='no') th(3, im), ' (', se(3, im), ')', &
                th(3, im)/se(3, im)
        else
            write(output_unit, '(a)', advance='no') '                         '
        end if
        write(output_unit, '(f7.2,f9.4)') 2 + exp(th(4, im)), qlike(im)
    end do

contains

    ! front-contract return of each date (NaN if none): the nearest contract
    ! with tau >= tau_min against its own price on the previous date
    subroutine front_returns(p, tmin, ret)
        type(s97_panel), intent(in) :: p
        real(dp), intent(in) :: tmin
        real(dp), allocatable, intent(out) :: ret(:)
        integer :: i, j, k

        allocate(ret(p%n))
        ret = ieee_value(1.0_dp, ieee_quiet_nan)
        do i = 2, p%n
            do j = 1, p%m
                if (.not. ieee_is_nan(p%y(i, j)) .and. p%tau(i, j) >= tmin) exit
            end do
            if (j > p%m) cycle
            do k = 1, p%m
                if (abs(p%tdel(i - 1, k) - p%tdel(i, j)) < 1.0e-6_dp .and. .not. ieee_is_nan(p%y(i - 1, k))) then
                    ret(i) = p%y(i, j) - p%y(i - 1, k)
                    exit
                end if
            end do
        end do
    end subroutine front_returns

    ! v(i): EWMA variance through date i - 1 (NaN until ninit returns);
    ! missing returns leave it unchanged
    subroutine ewma(ret, lambda, v)
        real(dp), intent(in) :: ret(:), lambda
        real(dp), allocatable, intent(out) :: v(:)
        real(dp) :: s, cur
        integer :: i, cnt

        allocate(v(size(ret)))
        v = ieee_value(1.0_dp, ieee_quiet_nan)
        s = 0
        cnt = 0
        cur = -1
        do i = 1, size(ret)
            if (cur > 0) v(i) = cur
            if (ieee_is_nan(ret(i))) cycle
            if (cnt < ninit) then
                s = s + ret(i)**2
                cnt = cnt + 1
                if (cnt == ninit) cur = s/ninit
            else
                cur = lambda*cur + (1 - lambda)*ret(i)**2
            end if
        end do
    end subroutine ewma

    pure real(dp) function corr(x, y)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my

        mx = sum(x)/size(x)
        my = sum(y)/size(y)
        corr = sum((x - mx)*(y - my))/sqrt(sum((x - mx)**2)*sum((y - my)**2))
    end function corr

    ! full parameter vector (c, a, b, log(nu - 2)) from the free ones of model m
    pure function expand(m, x) result(p)
        integer, intent(in) :: m
        real(dp), intent(in) :: x(:)
        real(dp) :: p(4)
        integer :: q, kk

        p = [mf, 1.0_dp, 0.0_dp, log(4.0_dp)]
        if (m == 4) p(2) = 0          ! M3 has no own term
        kk = 0
        do q = 1, 4
            if (free(q, m)) then
                kk = kk + 1
                p(q) = x(kk)
            end if
        end do
    end function expand

    ! Student-t log-likelihood of each return
    pure subroutine obs_ll(p, l, lh)
        real(dp), intent(in) :: p(4)
        real(dp), intent(out) :: l(:), lh(:)
        real(dp) :: nu, cst

        nu = 2 + exp(p(4))
        cst = log_gamma(0.5_dp*(nu + 1)) - log_gamma(0.5_dp*nu) - 0.5_dp*log(pi*(nu - 2))
        lh = p(1) + p(2)*lf + p(3)*ll_
        l = cst - 0.5_dp*lh - 0.5_dp*(nu + 1)*log(1 + r**2/((nu - 2)*exp(lh)))
    end subroutine obs_ll

    subroutine fit(m, p, lmax, sep, ql)
        integer, intent(in) :: m
        real(dp), intent(out) :: p(4), lmax, sep(4), ql
        real(dp), allocatable :: x(:), sc(:, :), hs(:, :), hinv(:, :), v(:, :)
        real(dp) :: f, l(n), lh(n), lp(n), lm(n), h, xp(4), xm(4)
        integer :: kf, it, q, s
        logical :: conv

        kf = count(free(:, m))
        x = pack([mf, 1.0_dp, 0.0_dp, log(4.0_dp)], free(:, m))
        mcur = m
        call bfgs_minimize_fd(objective, x, 500, 1.0e-7_dp, f, it, conv)
        p = expand(m, x)
        call obs_ll(p, l, lh)
        lmax = sum(l)
        ql = sum(lh + r**2/exp(lh))/n
        ! sandwich: scores by central differences, Hessian from the scores
        allocate(sc(n, kf), hs(kf, kf), hinv(kf, kf), v(kf, kf))
        h = 1.0e-5_dp
        do q = 1, kf
            xp = 0
            xm = 0
            xp(1:kf) = x
            xm(1:kf) = x
            xp(q) = xp(q) + h
            xm(q) = xm(q) - h
            call obs_ll(expand(m, xp(1:kf)), lp, lh)
            call obs_ll(expand(m, xm(1:kf)), lm, lh)
            sc(:, q) = (lp - lm)/(2*h)
        end do
        do q = 1, kf
            xp = 0
            xm = 0
            xp(1:kf) = x
            xm(1:kf) = x
            xp(q) = xp(q) + h
            xm(q) = xm(q) - h
            do s = 1, kf
                hs(s, q) = -(sum(score_at(m, xp(1:kf), s)) - sum(score_at(m, xm(1:kf), s)))/(2*h)
            end do
        end do
        hs = 0.5_dp*(hs + transpose(hs))
        call invert(hs, hinv)
        v = matmul(hinv, matmul(matmul(transpose(sc), sc), hinv))
        sep = 0
        s = 0
        do q = 1, 4
            if (free(q, m)) then
                s = s + 1
                sep(q) = sqrt(max(v(s, s), 0.0_dp))
            end if
        end do
        if (.not. conv) write(output_unit, '(3a)') '  (', trim(mname(m)), ' did not converge)'
    end subroutine fit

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
        real(dp) :: g(n), xp(size(x)), xm(size(x)), lp(n), lm(n), lh(n)
        real(dp), parameter :: h = 1.0e-5_dp

        xp = x
        xm = x
        xp(s) = xp(s) + h
        xm(s) = xm(s) - h
        call obs_ll(expand(m, xp), lp, lh)
        call obs_ll(expand(m, xm), lm, lh)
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

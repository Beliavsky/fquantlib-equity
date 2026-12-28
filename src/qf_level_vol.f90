! Level-dependent volatility of commodity futures returns, with the
! Samuelson (maturity) effect and a calendar seasonal; recent volatility
! enters through a RiskMetrics EWMA, not GARCH.
!
! Observations: daily log returns r of the same contract (roll days and the
! last days before expiry dropped) for several tenors j of a futures panel
! (qf_schwartz97's s97_panel from tools/futures_panel.py --daily), with
!   tau   years to the contract's last trade,
!   d     the deviation of the front contract's log price on the previous
!         day from its trailing mean over the previous W years (an expanding
!         window until W years of history exist): the long-run price level,
!   slope the annualized basis between the first and k-th columns on the
!         previous day, (ln F_1 - ln F_k)/(tau_k - tau_1): > 0 backwardation,
!   v     the RiskMetrics EWMA variance of the same column's returns through
!         the previous day, v_t = lam_ew v_{t-1} + (1 - lam_ew) r_{t-1}^2
!         (lam_ew = 0.94; same-contract returns only, so roll days and
!         returns with tau < tau_min do not update it); lew = log v minus its
!         sample mean.
! Daily variance (per trading day), r = sqrt(h) e with e standardized
! Student-t (nu > 2) or Gaussian:
!   log form:        log h = c + s e^{-kappa tau} + L (1 + lam e^{-kappa tau}) + g slope + phi lew + S(t)
!   components form: h = e^{S(t) + phi lew} (e^c + e^{c_S} e^{-2 kappa tau} e^{L + g slope})
! with L = a d + b d^2 and S(t) = sum_h (u_h cos 2 pi h t + w_h sin 2 pi h t).
! b > 0 makes variance U-shaped in d, minimal at d* = -a/(2b); lam > 0
! concentrates the level effect at short maturities; in the components form
! the level effect acts only on the short-maturity (Samuelson) component.
! With the EWMA term (phi near 1 is RiskMetrics with a fixed maturity and
! level structure) the level coefficients measure what the long-run price
! level adds beyond recent volatility: a GARCH-like control with a single
! parameter, so estimation costs about the same.
! NAGARCH alternative (spline-GARCH style, Engle and Rangel 2008): h = g exp(D)
! with D the log form above and, per column, a unit-mean NAGARCH(1,1)
! component driven by the standardized return e = r/sqrt(h),
!   g' = (1 - p) + beta g + alpha g (e - theta)^2,  p = beta + alpha (1 + theta^2),
! updated at each of the column's observations (g = 1 at the start). The
! deterministic terms then set the unconditional variance and the level
! coefficients measure what the price level adds beyond volatility
! clustering with leverage (theta > 0: falling prices raise volatility).
! Parameters: logit p, logit of the share alpha (1 + theta^2)/p, and theta
! (symmetric GARCH, sym: theta = 0 and only the first two).
! ewma_fit estimates the EWMA decay too (parameter logit lam_ew after phi):
! the EWMA is then recomputed from each column's stream of valid returns at
! every likelihood evaluation, and centered at its sample mean.
! Calendar effects: each return has a code from its end date's weekday and
! the calendar days since the previous trading date, 1-5 for a one-day return
! ending Monday-Friday, 6, 7 and 8 for returns spanning 2, 3 (a weekend) and
! 4 or more days. weekday adds one-day effects for Tuesday-Thursday (Friday
! is minus their sum, so the four average zero; Monday has no one-day
! returns); weekend adds delta(t) = delta_0 + sum_h (p_h cos 2 pi h t +
! q_h sin 2 pi h t) (nwk harmonics) to the log variance of multi-day returns,
! so exp(delta) is their variance relative to the average one-day return:
! 1 if variance accrues in trading time, 3 for a weekend in calendar time.
! Delivery-month seasonal (ndel > 0): with T the contract's delivery time
! (middle of its delivery month), log variance gains the torus Fourier terms
!   sum_{j<=ndel} [ (p_j + sum_{h<=nxh} (pc_jh cos 2 pi h t + ps_jh sin 2 pi h t)) cos 2 pi j T
!                 + (q_j + sum_{h<=nxh} (qc_jh cos 2 pi h t + qs_jh sin 2 pi h t)) sin 2 pi j T ],
! so contracts of different delivery months may differ in level (p, q) and in
! their calendar seasonal (the interactions). With D listed delivery months,
! ndel <= (D - 1)/2 keeps the terms identified; at the maximum the delivery
! terms span all delivery-month dummies.
! Other contract months: other = 1 adds psi times the centered log of the
! mean EWMA variance of the other used columns (same date, through the
! previous day) to log variance; other = 2 instead adds psi_s times that of
! the shorter columns (for every column but the first) and psi_l times that
! of the longer columns (for every column but the last), each centered over
! the observations where it is defined and zero elsewhere. With or without
! the own EWMA term, they measure whether other months' recent volatility
! predicts a contract's volatility beyond its own.
! Range-based variance (lv_build with ohlc): for each same-contract return
! the daily variance proxy q = ln(O/C_prev)^2 + an intraday estimator from
! the day's open, high, low and settlement (high and low widened to cover
! the open and the settlement): Garman-Klass 0.5 ln(H/L)^2 - (2 ln 2 - 1)
! ln(C/O)^2 (default), Parkinson ln(H/L)^2/(4 ln 2) or Rogers-Satchell
! u (u - c) + d (d - c) with u, d, c the logs of H, L, C over O. Days
! without a usable bar (a missing field or H = L) use r^2. Its EWMA (decay
! lam_r, started like the close EWMA) enters log variance as phi_r times the
! centered log (range); range_fit estimates lam_r.
! NAGARCH-range (garch_range, after nagarch_range_fit of qf_garch_fit): the
! unit-mean factor adds the day's range proxy, g' = (1 - p) + beta g +
! alpha g (e - theta)^2 + gamma g x, x = q/(rho h) with rho = mean q / mean
! r^2 (x = e^2 without OHLC), persistence p = alpha (1 + theta^2) + gamma +
! beta; gamma = s_r p, alpha (1 + theta^2) = (1 - s_r) shr p and beta =
! (1 - s_r)(1 - shr) p, with s_r = logistic(lgt_grng).
! Model selection: the composite likelihood counts each date about once per
! tenor, so AIC's 2k is too small; lv_fit holds p_eff = tr(J H^-1) for the
! CLIC (Varin and Vidoni 2005), and lv_vuong gives a date-clustered Vuong
! statistic for non-nested comparisons.
! Estimation maximizes the composite log-likelihood (returns of different
! tenors on a date treated as independent; inference therefore clusters by
! date or resamples whole dates). Block bootstrap: circular blocks of
! consecutive dates, as date weights in the likelihood.
module qf_level_vol
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_schwartz97, only: s97_panel
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private

    real(dp), parameter :: twopi = 6.283185307179586477_dp, pi = 3.141592653589793238_dp

    type, public :: lv_data
        integer :: n = 0, ndates = 0
        real(dp), allocatable :: r(:), tau(:), d(:), slope(:), t(:)
        real(dp), allocatable :: lew(:)                ! centered log EWMA variance
        real(dp) :: lew_mean = 0, lam_ew = 0.94_dp
        integer, allocatable :: date(:), tenor(:)     ! date index (1..ndates) and panel column
        real(dp), allocatable :: hc(:, :), hs(:, :)    ! cos, sin 2 pi h t (h = 1..3) by observation (lv_prepare)
        real(dp), allocatable :: tdel(:)               ! the contract's delivery time (middle of the delivery month)
        real(dp), allocatable :: dc(:, :), ds(:, :)    ! cos, sin 2 pi j tdel (j = 1..5) by observation (lv_prepare)
        character(len=10), allocatable :: date_str(:)  ! by date index
        ! EWMA stream (ewma_fit): each used column's valid returns after the
        ! 60-return start-up, column by column; ews_obs is the observation
        ! whose log EWMA variance is the value before that return's update
        ! (0 if none); ews_v0 > 0 resets the variance at a column's start
        real(dp), allocatable :: ews_r(:), ews_v0(:)
        integer, allocatable :: ews_obs(:)
        ! the same for the range-based proxy q (ewr_q holds q, not a return),
        ! its centered log EWMA at decay lam_r, the share of proxy values that
        ! fell back to r^2 and mean q / mean r^2 over the observations
        real(dp), allocatable :: ewr_q(:), ewr_v0(:), lew_r(:)
        integer, allocatable :: ewr_obs(:)
        real(dp) :: lam_r = 0.94_dp, range_fallback = 0, range_ratio = 0
        ! the range proxy of each observation's own return over range_ratio
        ! (r^2 without OHLC), the x of NAGARCH-range
        real(dp), allocatable :: qx(:)
        integer, allocatable :: cal(:)                 ! calendar code (see above; 0 if unknown)
        ! centered log mean EWMA variance of the other, shorter and longer
        ! used columns (zero where there are none)
        real(dp), allocatable :: lew_o(:), lew_s(:), lew_l(:)
    end type lv_data

    ! which terms the model has; the parameter vector holds the included ones
    ! in the order c, s (or c_S), log kappa, a, b, lam, g, phi, (logit p, logit share, theta),
    ! u_1, w_1, ..., log(nu - 2)
    type, public :: lv_spec
        logical :: components = .false., level = .false., inter = .false., slope = .false., ewma = .false.
        logical :: garch = .false., sym = .false., ewma_fit = .false.
        logical :: weekday = .false., weekend = .false.
        integer :: other = 0                           ! other months' EWMA: 0 none, 1 all others, 2 shorter and longer
        logical :: range = .false., range_fit = .false.  ! range-based EWMA term, its decay estimated
        logical :: garch_range = .false.               ! NAGARCH-range: the range proxy enters the GARCH factor
        integer :: nwk = 0                             ! harmonics of the weekend effect
        logical :: student = .true., fix_kappa = .false.
        integer :: nharm = 0
        ! delivery-month seasonal: ndel harmonics in the delivery time, each
        ! alone and times the first nxh calendar harmonics (nxh <= nharm)
        integer :: ndel = 0, nxh = 0
        real(dp) :: kappa = 2                          ! used when fix_kappa
    end type lv_spec

    type, public :: lv_fit
        type(lv_spec) :: spec
        real(dp), allocatable :: theta(:), se_hess(:), se_cluster(:)
        character(len=8), allocatable :: names(:)
        real(dp) :: loglik = 0
        real(dp) :: p_eff = 0                          ! tr(J H^-1), composite-likelihood effective parameters
        integer :: iterations = 0
        logical :: converged = .false.
    end type lv_fit

    public :: lv_prepare, lv_build, lv_size, lv_names, lv_start, lv_loglik, lv_obs_loglik, lv_fit_model, lv_logh, &
        lv_bin_vol, lv_block_weights, lv_param, lv_nu, lv_garch_params, lv_vuong, lv_cal_ratio, lv_weekend_log, &
        lv_read_ohlc

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    ! Build the observations from a daily panel: tenors cols(:), window W
    ! years, slope between column 1 and column kslope, sample from
    ! start_years after the first date, returns dropped when tau < tau_min;
    ! lam_ew (default 0.94) is the EWMA decay. With ohlc(n, m, 4) (open,
    ! high, low, settlement, aligned with the panel) the range-based EWMA is
    ! built too, with estimator est (1 Parkinson, 2 Garman-Klass, the
    ! default, 3 Rogers-Satchell) and decay lam_r (default lam_ew).
    subroutine lv_build(panel, cols, window, kslope, start_years, tau_min, dat, lam_ew, ohlc, est, lam_r)
        type(s97_panel), intent(in) :: panel
        integer, intent(in) :: cols(:), kslope
        real(dp), intent(in) :: window, start_years, tau_min
        type(lv_data), intent(out) :: dat
        real(dp), intent(in), optional :: lam_ew, ohlc(:, :, :), lam_r
        integer, intent(in), optional :: est
        real(dp), allocatable :: dd(:), sl(:), csum(:), ew(:, :)
        integer, allocatable :: ccnt(:), map(:)
        real(dp) :: t0, lam
        integer :: i, j, k, lo, n, m, nd
        real(dp) :: rr(size(cols)*panel%n), tt(size(cols)*panel%n), dv(size(cols)*panel%n), &
            sv(size(cols)*panel%n), ti(size(cols)*panel%n), ev(size(cols)*panel%n)
        integer :: di(size(cols)*panel%n), tj(size(cols)*panel%n), cv(size(cols)*panel%n)
        real(dp) :: eo(size(cols)*panel%n), es(size(cols)*panel%n), el(size(cols)*panel%n), &
            tdv(size(cols)*panel%n)
        logical :: ho(size(cols)*panel%n), hs_(size(cols)*panel%n), hl(size(cols)*panel%n)
        integer, allocatable :: oix(:, :)

        n = panel%n
        lam = 0.94_dp
        if (present(lam_ew)) lam = lam_ew
        call ewma_panel(panel, tau_min, lam, ew)
        ! trailing mean of the front log price by cumulative sums over finite values
        allocate(dd(n), sl(n), csum(0:n), ccnt(0:n), map(n))
        csum(0) = 0
        ccnt(0) = 0
        do i = 1, n
            csum(i) = csum(i - 1)
            ccnt(i) = ccnt(i - 1)
            if (.not. ieee_is_nan(panel%y(i, 1))) then
                csum(i) = csum(i) + panel%y(i, 1)
                ccnt(i) = ccnt(i) + 1
            end if
        end do
        lo = 1
        do i = 1, n
            do while (panel%t(lo) < panel%t(i) - window)
                lo = lo + 1
            end do
            dd(i) = nan()
            if (ccnt(i) - ccnt(lo - 1) > 0 .and. .not. ieee_is_nan(panel%y(i, 1))) &
                dd(i) = panel%y(i, 1) - (csum(i) - csum(lo - 1))/(ccnt(i) - ccnt(lo - 1))
            sl(i) = nan()
            if (.not. ieee_is_nan(panel%y(i, 1)) .and. .not. ieee_is_nan(panel%y(i, kslope))) then
                if (panel%tau(i, kslope) > panel%tau(i, 1) + 1.0e-6_dp) sl(i) = (panel%y(i, 1) - &
                    panel%y(i, kslope))/(panel%tau(i, kslope) - panel%tau(i, 1))
            end if
        end do
        t0 = panel%t(1) + start_years
        allocate(oix(n, panel%m))
        oix = 0
        m = 0
        map = 0
        nd = 0
        do i = 2, n
            if (panel%t(i) < t0) cycle
            if (ieee_is_nan(dd(i - 1)) .or. ieee_is_nan(sl(i - 1))) cycle
            do k = 1, size(cols)
                j = cols(k)
                if (.not. valid_return(panel, i, j, tau_min)) cycle
                if (ieee_is_nan(ew(i, j))) cycle
                if (map(i) == 0) then
                    nd = nd + 1
                    map(i) = nd
                end if
                m = m + 1
                rr(m) = panel%y(i, j) - panel%y(i - 1, j)
                tt(m) = panel%tau(i, j)
                tdv(m) = panel%tdel(i, j)
                dv(m) = dd(i - 1)
                sv(m) = sl(i - 1)
                ti(m) = panel%t(i)
                di(m) = map(i)
                tj(m) = j
                ev(m) = log(ew(i, j))
                cv(m) = calendar_code(panel%date(i - 1), panel%date(i))
                call other_ewma(ew(i, :), cols, k, eo(m), es(m), el(m), ho(m), hs_(m), hl(m))
                oix(i, j) = m
            end do
        end do
        dat%n = m
        dat%lam_ew = lam
        dat%lew_mean = 0
        if (m > 0) dat%lew_mean = sum(ev(1:m))/m
        dat%lew = ev(1:m) - dat%lew_mean
        dat%ndates = nd
        dat%r = rr(1:m)
        dat%tau = tt(1:m)
        dat%tdel = tdv(1:m)
        dat%d = dv(1:m)
        dat%slope = sv(1:m)
        dat%t = ti(1:m)
        dat%date = di(1:m)
        dat%tenor = tj(1:m)
        dat%cal = cv(1:m)
        call center_where(eo(1:m), ho(1:m), dat%lew_o)
        call center_where(es(1:m), hs_(1:m), dat%lew_s)
        call center_where(el(1:m), hl(1:m), dat%lew_l)
        allocate(dat%date_str(nd))
        do i = 1, n
            if (map(i) > 0) dat%date_str(map(i)) = panel%date(i)
        end do
        call ewma_stream(panel, cols, tau_min, oix, dat)
        if (present(ohlc)) then
            dat%lam_r = lam
            if (present(lam_r)) dat%lam_r = lam_r
            k = 2
            if (present(est)) k = est
            call range_stream(panel, cols, tau_min, oix, ohlc, k, dat)
            allocate(dat%lew_r(dat%n))
            call ewma_from(dat%ewr_q, dat%ewr_v0, dat%ewr_obs, dat%lam_r, dat%lew_r)
        end if
        call lv_prepare(dat)
    end subroutine lv_build

    ! Read an OHLC file from tools/futures_panel.py --ohlc, aligned line by
    ! line with the panel: ohlc(i, j, 1:4) = open, high, low, settlement
    ! (NaN if missing); ok is false if a date differs from the panel's.
    subroutine lv_read_ohlc(path, panel, ohlc, ok)
        character(len=*), intent(in) :: path
        type(s97_panel), intent(in) :: panel
        real(dp), allocatable, intent(out) :: ohlc(:, :, :)
        logical, intent(out) :: ok
        character(len=4096) :: line
        character(len=10) :: dstr
        character(len=32) :: tok(4*panel%m + 1)
        integer :: u, io, i, j, q

        allocate(ohlc(panel%n, panel%m, 4))
        ohlc = nan()
        ok = .false.
        open(newunit=u, file=path, status='old', action='read', iostat=io)
        if (io /= 0) return
        i = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
            i = i + 1
            if (i > panel%n) then
                close(u)
                return
            end if
            read(line, *, iostat=io) tok
            if (io /= 0) then
                close(u)
                return
            end if
            dstr = tok(1)(1:10)
            if (dstr /= panel%date(i)) then
                close(u)
                return
            end if
            do j = 1, panel%m
                do q = 1, 4
                    if (tok(1 + 4*(j - 1) + q)(1:3) /= 'nan') read(tok(1 + 4*(j - 1) + q), *, iostat=io) ohlc(i, j, q)
                    if (io /= 0) ohlc(i, j, q) = nan()
                end do
            end do
        end do
        close(u)
        ok = i == panel%n
    end subroutine lv_read_ohlc

    ! range-based variance proxy of the return on date i in column j (see the
    ! module header), or r^2 without a usable bar; fell is true then
    pure subroutine range_proxy(panel, ohlc, i, j, est, q, fell)
        type(s97_panel), intent(in) :: panel
        real(dp), intent(in) :: ohlc(:, :, :)
        integer, intent(in) :: i, j, est
        real(dp), intent(out) :: q
        logical, intent(out) :: fell
        real(dp) :: o, h, l, c, cp, u, dn, cc, hl
        real(dp), parameter :: ln2 = 0.6931471805599453_dp

        q = (panel%y(i, j) - panel%y(i - 1, j))**2
        fell = .true.
        o = ohlc(i, j, 1)
        h = ohlc(i, j, 2)
        l = ohlc(i, j, 3)
        c = exp(panel%y(i, j))
        cp = exp(panel%y(i - 1, j))
        if (ieee_is_nan(o) .or. ieee_is_nan(h) .or. ieee_is_nan(l)) return
        if (o <= 0 .or. l <= 0) return
        h = max(h, o, c)
        l = min(l, o, c)
        if (h <= l) return
        hl = log(h/l)
        u = log(h/o)
        dn = log(l/o)
        cc = log(c/o)
        select case (est)
        case (1)
            q = hl**2/(4*ln2)
        case (3)
            q = u*(u - cc) + dn*(dn - cc)
        case default
            q = 0.5_dp*hl**2 - (2*ln2 - 1)*cc**2
        end select
        q = max(q, 0.0_dp) + log(o/cp)**2
        fell = .false.
    end subroutine range_proxy

    ! the stream of range proxies of the used columns, like ewma_stream
    pure subroutine range_stream(panel, cols, tau_min, oix, ohlc, est, dat)
        type(s97_panel), intent(in) :: panel
        integer, intent(in) :: cols(:), oix(:, :), est
        real(dp), intent(in) :: tau_min, ohlc(:, :, :)
        type(lv_data), intent(inout) :: dat
        integer, parameter :: ninit = 60
        real(dp) :: qs(size(cols)*panel%n), v0(size(cols)*panel%n), s0, q, vstart, sq, sr
        integer :: ob(size(cols)*panel%n), i, j, k, cnt, ns, nf, nq
        logical :: fell

        if (allocated(dat%qx)) deallocate(dat%qx)
        allocate(dat%qx(dat%n))
        dat%qx = dat%r**2
        ns = 0
        nf = 0
        nq = 0
        sq = 0
        sr = 0
        do k = 1, size(cols)
            j = cols(k)
            s0 = 0
            cnt = 0
            vstart = -1
            do i = 2, panel%n
                if (.not. valid_return(panel, i, j, tau_min)) cycle
                call range_proxy(panel, ohlc, i, j, est, q, fell)
                if (oix(i, j) > 0) dat%qx(oix(i, j)) = q
                if (cnt < ninit) then
                    s0 = s0 + q
                    cnt = cnt + 1
                    if (cnt == ninit) vstart = s0/ninit
                    cycle
                end if
                ns = ns + 1
                qs(ns) = q
                ob(ns) = oix(i, j)
                v0(ns) = vstart
                vstart = -1
                if (oix(i, j) > 0) then
                    nq = nq + 1
                    if (fell) nf = nf + 1
                    sq = sq + q
                    sr = sr + (panel%y(i, j) - panel%y(i - 1, j))**2
                end if
            end do
        end do
        dat%ewr_q = qs(1:ns)
        dat%ewr_v0 = v0(1:ns)
        dat%ewr_obs = ob(1:ns)
        dat%range_fallback = real(nf, dp)/max(nq, 1)
        dat%range_ratio = sq/max(sr, tiny(1.0_dp))
        if (dat%range_ratio > 0) dat%qx = dat%qx/dat%range_ratio
    end subroutine range_stream

    ! centered log EWMA, at decay lam, of a stream of variance proxies
    pure subroutine ewma_from(sq, sv0, sob, lam, lw)
        real(dp), intent(in) :: sq(:), sv0(:), lam
        integer, intent(in) :: sob(:)
        real(dp), intent(out) :: lw(:)
        real(dp) :: v
        integer :: k

        lw = 0
        v = 1
        do k = 1, size(sq)
            if (sv0(k) > 0) v = sv0(k)
            if (sob(k) > 0) lw(sob(k)) = log(v)
            v = lam*v + (1 - lam)*sq(k)
        end do
        if (size(lw) > 0) lw = lw - sum(lw)/size(lw)
    end subroutine ewma_from

    ! log mean EWMA variance of the used columns other than cols(k), shorter
    ! (cols(1:k-1)) and longer (cols(k+1:)), over those with a finite value
    pure subroutine other_ewma(ewrow, cols, k, eo, es, el, ho, hs, hl)
        real(dp), intent(in) :: ewrow(:)
        integer, intent(in) :: cols(:), k
        real(dp), intent(out) :: eo, es, el
        logical, intent(out) :: ho, hs, hl
        real(dp) :: so, ss, sl
        integer :: q, no, ns, nl

        so = 0
        ss = 0
        sl = 0
        no = 0
        ns = 0
        nl = 0
        do q = 1, size(cols)
            if (q == k .or. ieee_is_nan(ewrow(cols(q)))) cycle
            so = so + ewrow(cols(q))
            no = no + 1
            if (q < k) then
                ss = ss + ewrow(cols(q))
                ns = ns + 1
            else
                sl = sl + ewrow(cols(q))
                nl = nl + 1
            end if
        end do
        ho = no > 0
        hs = ns > 0
        hl = nl > 0
        eo = 0
        es = 0
        el = 0
        if (ho) eo = log(so/no)
        if (hs) es = log(ss/ns)
        if (hl) el = log(sl/nl)
    end subroutine other_ewma

    ! x centered at its mean over mask, and zero off the mask
    pure subroutine center_where(x, mask, y)
        real(dp), intent(in) :: x(:)
        logical, intent(in) :: mask(:)
        real(dp), allocatable, intent(out) :: y(:)

        allocate(y(size(x)))
        y = 0
        if (count(mask) > 0) y = merge(x - sum(x, mask=mask)/count(mask), 0.0_dp, mask)
    end subroutine center_where

    ! days since 1970-01-01 of a proleptic Gregorian date
    pure integer function days_civil(y, mo, dd) result(z)
        integer, intent(in) :: y, mo, dd
        integer :: yy, era, yoe, doy, doe

        yy = y - merge(1, 0, mo <= 2)
        era = merge(yy, yy - 399, yy >= 0)/400
        yoe = yy - era*400
        doy = (153*(mo + merge(-3, 9, mo > 2)) + 2)/5 + dd - 1
        doe = yoe*365 + yoe/4 - yoe/100 + doy
        z = era*146097 + doe - 719468
    end function days_civil

    ! calendar code of a return from date a to date b ('YYYY-MM-DD'); 0 if unreadable
    pure integer function calendar_code(a, b) result(c)
        character(len=*), intent(in) :: a, b
        integer :: ya, ma, da, yb, mb, db, ia, ib, gap, io

        c = 0
        read(a(1:4), '(i4)', iostat=io) ya
        if (io /= 0) return
        read(a(6:7), '(i2)', iostat=io) ma
        if (io /= 0) return
        read(a(9:10), '(i2)', iostat=io) da
        if (io /= 0) return
        read(b(1:4), '(i4)', iostat=io) yb
        if (io /= 0) return
        read(b(6:7), '(i2)', iostat=io) mb
        if (io /= 0) return
        read(b(9:10), '(i2)', iostat=io) db
        if (io /= 0) return
        ia = days_civil(ya, ma, da)
        ib = days_civil(yb, mb, db)
        gap = ib - ia
        if (gap <= 0) return
        if (gap == 1) then
            c = modulo(ib + 3, 7) + 1          ! 1 = Monday (1970-01-01 was a Thursday)
            if (c > 5) c = 0
        else
            c = min(gap, 4) + 4
        end if
    end function calendar_code

    ! a same-contract return on date i in column j that enters the study
    pure logical function valid_return(panel, i, j, tau_min) result(ok)
        type(s97_panel), intent(in) :: panel
        integer, intent(in) :: i, j
        real(dp), intent(in) :: tau_min

        ok = .false.
        if (i < 2) return
        if (ieee_is_nan(panel%y(i, j)) .or. ieee_is_nan(panel%y(i - 1, j))) return
        if (abs(panel%tdel(i, j) - panel%tdel(i - 1, j)) > 1.0e-6_dp) return   ! roll
        if (panel%tau(i, j) < tau_min) return
        ok = .true.
    end function valid_return

    ! ew(i, j): EWMA variance of column j's valid returns through date i - 1,
    ! started from the mean square of its first 60 valid returns (NaN until
    ! then; the sample starts later). Invalid returns leave it unchanged.
    pure subroutine ewma_panel(panel, tau_min, lam, ew)
        type(s97_panel), intent(in) :: panel
        real(dp), intent(in) :: tau_min, lam
        real(dp), allocatable, intent(out) :: ew(:, :)
        integer, parameter :: ninit = 60
        real(dp) :: v, r, s0
        integer :: i, j, cnt

        allocate(ew(panel%n, panel%m))
        do j = 1, panel%m
            ew(:, j) = nan()
            s0 = 0
            cnt = 0
            v = -1
            do i = 2, panel%n
                if (v > 0) ew(i, j) = v
                if (.not. valid_return(panel, i, j, tau_min)) cycle
                r = panel%y(i, j) - panel%y(i - 1, j)
                if (v > 0) then
                    v = lam*v + (1 - lam)*r*r
                else
                    s0 = s0 + r*r
                    cnt = cnt + 1
                    if (cnt == ninit) v = s0/ninit
                end if
            end do
        end do
    end subroutine ewma_panel

    ! the EWMA stream of the used columns (see lv_data), matching ewma_panel
    pure subroutine ewma_stream(panel, cols, tau_min, oix, dat)
        type(s97_panel), intent(in) :: panel
        integer, intent(in) :: cols(:), oix(:, :)
        real(dp), intent(in) :: tau_min
        type(lv_data), intent(inout) :: dat
        integer, parameter :: ninit = 60
        real(dp) :: rs(size(cols)*panel%n), v0(size(cols)*panel%n), s0, r, vstart
        integer :: ob(size(cols)*panel%n), i, j, k, cnt, ns

        ns = 0
        do k = 1, size(cols)
            j = cols(k)
            s0 = 0
            cnt = 0
            vstart = -1
            do i = 2, panel%n
                if (.not. valid_return(panel, i, j, tau_min)) cycle
                r = panel%y(i, j) - panel%y(i - 1, j)
                if (cnt < ninit) then
                    s0 = s0 + r*r
                    cnt = cnt + 1
                    if (cnt == ninit) vstart = s0/ninit
                    cycle
                end if
                ns = ns + 1
                rs(ns) = r
                ob(ns) = oix(i, j)
                v0(ns) = vstart
                vstart = -1
            end do
        end do
        dat%ews_r = rs(1:ns)
        dat%ews_v0 = v0(1:ns)
        dat%ews_obs = ob(1:ns)
    end subroutine ewma_stream

    ! centered log EWMA variance of the observations at decay lam
    pure subroutine ewma_from_stream(dat, lam, lw)
        type(lv_data), intent(in) :: dat
        real(dp), intent(in) :: lam
        real(dp), intent(out) :: lw(:)
        real(dp) :: v
        integer :: k

        lw = 0
        v = 1
        do k = 1, size(dat%ews_r)
            if (dat%ews_v0(k) > 0) v = dat%ews_v0(k)
            if (dat%ews_obs(k) > 0) lw(dat%ews_obs(k)) = log(v)
            v = lam*v + (1 - lam)*dat%ews_r(k)**2
        end do
        if (size(lw) > 0) lw = lw - sum(lw)/size(lw)
    end subroutine ewma_from_stream

    ! cache the calendar harmonics of each observation (call after filling t)
    pure subroutine lv_prepare(dat)
        type(lv_data), intent(inout) :: dat
        integer :: h

        if (.not. allocated(dat%cal)) then
            allocate(dat%cal(dat%n))
            dat%cal = 0
        end if
        if (.not. allocated(dat%qx)) dat%qx = dat%r**2
        if (.not. allocated(dat%lew_r)) then
            allocate(dat%lew_r(dat%n))
            dat%lew_r = 0
        end if
        if (.not. allocated(dat%lew_o)) then
            allocate(dat%lew_o(dat%n), dat%lew_s(dat%n), dat%lew_l(dat%n))
            dat%lew_o = 0
            dat%lew_s = 0
            dat%lew_l = 0
        end if
        if (allocated(dat%hc)) deallocate(dat%hc, dat%hs)
        allocate(dat%hc(3, dat%n), dat%hs(3, dat%n))
        do h = 1, 3
            dat%hc(h, :) = cos(twopi*h*dat%t)
            dat%hs(h, :) = sin(twopi*h*dat%t)
        end do
        if (.not. allocated(dat%tdel)) dat%tdel = dat%t
        if (allocated(dat%dc)) deallocate(dat%dc, dat%ds)
        allocate(dat%dc(5, dat%n), dat%ds(5, dat%n))
        do h = 1, 5
            dat%dc(h, :) = cos(twopi*h*dat%tdel)
            dat%ds(h, :) = sin(twopi*h*dat%tdel)
        end do
    end subroutine lv_prepare

    pure integer function lv_size(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = 2 + merge(0, 1, sp%fix_kappa) + merge(2, 0, sp%level) + merge(1, 0, sp%inter .and. sp%level .and. &
            .not. sp%components) + merge(1, 0, sp%slope) + merge(1, 0, sp%ewma) + merge(1, 0, sp%ewma .and. sp%ewma_fit) &
            + sp%other + n_range(sp) + n_garch(sp) + 2*sp%nharm + merge(3, 0, sp%weekday) &
            + merge(1 + 2*sp%nwk, 0, sp%weekend) + n_del(sp) + merge(1, 0, sp%student)
    end function lv_size

    ! number of delivery-month seasonal parameters
    pure integer function n_del(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = sp%ndel*(2 + 4*sp%nxh)
    end function n_del

    ! position of the first delivery-month seasonal parameter
    pure integer function del_index(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = cal_index(sp) + merge(3, 0, sp%weekday) + merge(1 + 2*sp%nwk, 0, sp%weekend)
    end function del_index

    ! delivery-month seasonal term of log variance
    pure real(dp) function delivery_effect(sp, th, hc, hs, dc, ds) result(v)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:), hc(3), hs(3), dc(5), ds(5)
        real(dp) :: a, b
        integer :: k, j, h

        v = 0
        k = del_index(sp)
        do j = 1, sp%ndel
            a = th(k)
            b = th(k + 1)
            k = k + 2
            do h = 1, sp%nxh
                a = a + th(k)*hc(h) + th(k + 1)*hs(h)
                b = b + th(k + 2)*hc(h) + th(k + 3)*hs(h)
                k = k + 4
            end do
            v = v + a*dc(j) + b*ds(j)
        end do
    end function delivery_effect

    pure function lv_names(sp) result(nm)
        type(lv_spec), intent(in) :: sp
        character(len=8) :: nm(lv_size(sp))
        integer :: k, h, j

        nm(1) = 'c'
        nm(2) = merge('c_S     ', 's       ', sp%components)
        k = 2
        if (.not. sp%fix_kappa) then
            k = k + 1
            nm(k) = 'logkappa'
        end if
        if (sp%level) then
            nm(k + 1) = 'a'
            nm(k + 2) = 'b'
            k = k + 2
            if (sp%inter .and. .not. sp%components) then
                k = k + 1
                nm(k) = 'lam'
            end if
        end if
        if (sp%slope) then
            k = k + 1
            nm(k) = 'g_slope'
        end if
        if (sp%ewma) then
            k = k + 1
            nm(k) = 'phi_ewma'
            if (sp%ewma_fit) then
                k = k + 1
                nm(k) = 'lgt_lam'
            end if
        end if
        if (sp%other == 1) then
            k = k + 1
            nm(k) = 'psi_oth'
        else if (sp%other == 2) then
            nm(k + 1) = 'psi_shrt'
            nm(k + 2) = 'psi_long'
            k = k + 2
        end if
        if (sp%range) then
            k = k + 1
            nm(k) = 'phi_rng'
            if (sp%range_fit) then
                k = k + 1
                nm(k) = 'lgt_lamr'
            end if
        end if
        if (sp%garch) then
            nm(k + 1) = 'lgt_pers'
            nm(k + 2) = 'lgt_shr'
            k = k + 2
            if (.not. sp%sym) then
                k = k + 1
                nm(k) = 'theta'
            end if
            if (sp%garch_range) then
                k = k + 1
                nm(k) = 'lgt_grng'
            end if
        end if
        do h = 1, sp%nharm
            write(nm(k + 1), '(a,i0)') 'cos', h
            write(nm(k + 2), '(a,i0)') 'sin', h
            k = k + 2
        end do
        if (sp%weekday) then
            nm(k + 1:k + 3) = ['wd_tue  ', 'wd_wed  ', 'wd_thu  ']
            k = k + 3
        end if
        if (sp%weekend) then
            k = k + 1
            nm(k) = 'wkend'
            do h = 1, sp%nwk
                write(nm(k + 1), '(a,i0)') 'wk_cos', h
                write(nm(k + 2), '(a,i0)') 'wk_sin', h
                k = k + 2
            end do
        end if
        do j = 1, sp%ndel
            write(nm(k + 1), '(a,i0)') 'dc', j
            write(nm(k + 2), '(a,i0)') 'ds', j
            k = k + 2
            do h = 1, sp%nxh
                write(nm(k + 1), '(a,i0,a,i0)') 'dc', j, 'c', h
                write(nm(k + 2), '(a,i0,a,i0)') 'dc', j, 's', h
                write(nm(k + 3), '(a,i0,a,i0)') 'ds', j, 'c', h
                write(nm(k + 4), '(a,i0,a,i0)') 'ds', j, 's', h
                k = k + 4
            end do
        end do
        if (sp%student) nm(k + 1) = 'lognu_2'
    end function lv_names

    ! value of a named parameter (NaN if absent): kappa and nu are returned
    ! on their natural scales
    pure real(dp) function lv_param(sp, th, name) result(v)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        character(len=*), intent(in) :: name
        character(len=8) :: nm(lv_size(sp))
        integer :: k

        v = nan()
        if (name == 'kappa' .and. sp%fix_kappa) then
            v = sp%kappa
            return
        end if
        nm = lv_names(sp)
        do k = 1, size(nm)
            if (name == 'kappa' .and. nm(k) == 'logkappa') v = exp(th(k))
            if (name == 'nu' .and. nm(k) == 'lognu_2') v = 2 + exp(th(k))
            if (trim(nm(k)) == name) v = th(k)
        end do
    end function lv_param

    pure real(dp) function lv_nu(sp, th) result(nu)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)

        nu = huge(1.0_dp)
        if (sp%student) nu = 2 + exp(th(size(th)))
    end function lv_nu

    ! starting values: c from the mean squared return
    pure function lv_start(sp, dat) result(th)
        type(lv_spec), intent(in) :: sp
        type(lv_data), intent(in) :: dat
        real(dp) :: th(lv_size(sp))
        real(dp) :: v

        v = sum(dat%r**2)/max(dat%n, 1)
        th = 0
        th(1) = log(v)
        if (sp%components) then
            th(1) = log(0.6_dp*v)
            th(2) = log(0.6_dp*v)
        else
            th(2) = 0.3_dp
        end if
        if (.not. sp%fix_kappa) th(3) = log(sp%kappa)
        if (sp%ewma .and. sp%ewma_fit) th(garch_index(sp) - sp%other - n_range(sp) - 1) = log(dat%lam_ew/(1 - dat%lam_ew))
        if (sp%range .and. sp%range_fit) th(garch_index(sp) - 1) = log(dat%lam_r/(1 - dat%lam_r))
        if (sp%garch) th(garch_index(sp):garch_index(sp) + 1) = [log(0.97_dp/0.03_dp), log(0.06_dp/0.94_dp)]
        if (sp%garch .and. sp%garch_range) th(garch_index(sp) + n_garch(sp) - 1) = log(0.1_dp/0.9_dp)
        if (sp%student) th(size(th)) = log(4.0_dp)
    end function lv_start

    ! position of the first NAGARCH parameter (one past the EWMA parameters)
    pure integer function garch_index(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = 3 + merge(0, 1, sp%fix_kappa) + merge(2, 0, sp%level) + merge(1, 0, sp%inter .and. sp%level .and. &
            .not. sp%components) + merge(1, 0, sp%slope) + merge(1, 0, sp%ewma) + merge(1, 0, sp%ewma .and. sp%ewma_fit) &
            + sp%other + n_range(sp)
    end function garch_index

    ! number of GARCH parameters
    pure integer function n_garch(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = 0
        if (sp%garch) k = merge(2, 3, sp%sym) + merge(1, 0, sp%garch_range)
    end function n_garch

    ! number of range-EWMA parameters
    pure integer function n_range(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = merge(1, 0, sp%range) + merge(1, 0, sp%range .and. sp%range_fit)
    end function n_range

    ! NAGARCH omega = 1 - p, alpha, beta, theta, persistence p and the
    ! NAGARCH-range gamma (0 without garch_range) from th
    pure subroutine lv_garch_params(sp, th, omega, alpha, beta, theta, pers, gamma)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        real(dp), intent(out) :: omega, alpha, beta, theta, pers
        real(dp), intent(out), optional :: gamma
        real(dp) :: shr, sr
        integer :: k

        k = garch_index(sp)
        pers = 1/(1 + exp(-th(k)))
        shr = 1/(1 + exp(-th(k + 1)))
        theta = 0
        if (.not. sp%sym) theta = th(k + 2)
        sr = 0
        if (sp%garch_range) sr = 1/(1 + exp(-th(k + n_garch(sp) - 1)))
        alpha = (1 - sr)*shr*pers/(1 + theta**2)
        beta = (1 - sr)*(1 - shr)*pers
        omega = 1 - pers
        if (present(gamma)) gamma = sr*pers
    end subroutine lv_garch_params

    ! log h of observation (tau, d, slope, t), with centered log EWMA
    ! variance lew (default 0, its sample average), calendar code cal
    ! (default 0: the average one-day return) and delivery time tdel
    ! (default t; used only with the delivery-month seasonal)
    pure real(dp) function lv_logh(sp, th, tau, d, slope, t, lew, cal, tdel) result(lh)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:), tau, d, slope, t
        real(dp), intent(in), optional :: lew, tdel
        integer, intent(in), optional :: cal
        real(dp) :: hc(3), hs(3), dc(5), ds(5), le, td
        integer :: h, c

        do h = 1, 3
            hc(h) = cos(twopi*h*t)
            hs(h) = sin(twopi*h*t)
        end do
        td = t
        if (present(tdel)) td = tdel
        do h = 1, 5
            dc(h) = cos(twopi*h*td)
            ds(h) = sin(twopi*h*td)
        end do
        le = 0
        if (present(lew)) le = lew
        c = 0
        if (present(cal)) c = cal
        lh = logh_core(sp, th, tau, d, slope, le, hc, hs, c, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], dc, ds)
    end function lv_logh

    ! the weekend log variance effect delta(t) (0 without the weekend term)
    pure real(dp) function lv_weekend_log(sp, th, t) result(dl)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:), t
        real(dp) :: hc(3), hs(3)
        integer :: h

        dl = 0
        if (.not. sp%weekend) return
        do h = 1, 3
            hc(h) = cos(twopi*h*t)
            hs(h) = sin(twopi*h*t)
        end do
        dl = calendar_effect(sp, th, 7, hc, hs)
    end function lv_weekend_log

    ! position of the first calendar parameter
    pure integer function cal_index(sp) result(k)
        type(lv_spec), intent(in) :: sp

        k = garch_index(sp) + n_garch(sp) + 2*sp%nharm
    end function cal_index

    ! calendar term of log variance for code c
    pure real(dp) function calendar_effect(sp, th, c, hc, hs) result(v)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:), hc(3), hs(3)
        integer, intent(in) :: c
        integer :: k, h

        v = 0
        k = cal_index(sp)
        if (sp%weekday) then
            if (c >= 2 .and. c <= 4) v = th(k + c - 2)
            if (c == 5) v = -sum(th(k:k + 2))
            k = k + 3
        end if
        if (sp%weekend .and. c >= 6) then
            v = th(k)
            do h = 1, sp%nwk
                v = v + th(k + 2*h - 1)*hc(h) + th(k + 2*h)*hs(h)
            end do
        end if
    end function calendar_effect

    ! log h given cos, sin 2 pi h t
    pure real(dp) function logh_core(sp, th, tau, d, slope, lew, hc, hs, cal, oth, dc, ds) result(lh)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:), tau, d, slope, lew, hc(3), hs(3)
        integer, intent(in) :: cal
        real(dp), intent(in) :: oth(4)          ! lew_o, lew_s, lew_l, lew_r
        real(dp), intent(in) :: dc(5), ds(5)    ! cos, sin 2 pi j tdel
        real(dp) :: kap, e, lev, seas
        integer :: k, h

        k = 2
        if (sp%fix_kappa) then
            kap = sp%kappa
        else
            k = 3
            kap = exp(th(3))
        end if
        e = exp(-kap*tau)
        lev = 0
        if (sp%level) then
            lev = th(k + 1)*d + th(k + 2)*d*d
            k = k + 2
            if (sp%inter .and. .not. sp%components) then
                k = k + 1
                lev = lev*(1 + th(k)*e)
            end if
        end if
        if (sp%slope) then
            k = k + 1
            lev = lev + th(k)*slope
        end if
        seas = 0
        if (sp%ewma) then
            k = k + 1
            seas = th(k)*lew
            if (sp%ewma_fit) k = k + 1
        end if
        if (sp%other == 1) then
            k = k + 1
            seas = seas + th(k)*oth(1)
        else if (sp%other == 2) then
            seas = seas + th(k + 1)*oth(2) + th(k + 2)*oth(3)
            k = k + 2
        end if
        if (sp%range) then
            k = k + 1
            seas = seas + th(k)*oth(4)
            if (sp%range_fit) k = k + 1
        end if
        k = k + n_garch(sp)
        do h = 1, sp%nharm
            seas = seas + th(k + 1)*hc(h) + th(k + 2)*hs(h)
            k = k + 2
        end do
        if (sp%weekday .or. sp%weekend) seas = seas + calendar_effect(sp, th, cal, hc, hs)
        if (sp%ndel > 0) seas = seas + delivery_effect(sp, th, hc, hs, dc, ds)
        if (sp%components) then
            lh = seas + log(exp(th(1)) + exp(th(2) + lev)*e*e)
        else
            lh = th(1) + th(2)*e + lev + seas
        end if
    end function logh_core

    ! log-likelihood of each observation
    ! (observations are in date order, so the NAGARCH recursion of each
    ! column runs through its observations); hout returns the conditional
    ! variances
    pure subroutine lv_obs_loglik(sp, th, dat, l, hout)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        type(lv_data), intent(in) :: dat
        real(dp), intent(out) :: l(:)
        real(dp), intent(out), optional :: hout(:)
        real(dp) :: nu, cst, lh, h, om, al, be, tg, pe, e, ga
        real(dp), allocatable :: g(:), lw(:), lwr(:)
        integer :: i, j

        nu = lv_nu(sp, th)
        if (sp%ewma .and. sp%ewma_fit) then
            allocate(lw(dat%n))
            call ewma_from_stream(dat, 1/(1 + exp(-th(garch_index(sp) - sp%other - n_range(sp) - 1))), lw)
        else
            lw = dat%lew
        end if
        if (sp%range .and. sp%range_fit) then
            allocate(lwr(dat%n))
            call ewma_from(dat%ewr_q, dat%ewr_v0, dat%ewr_obs, 1/(1 + exp(-th(garch_index(sp) - 1))), lwr)
        else
            lwr = dat%lew_r
        end if
        if (sp%student) cst = log_gamma(0.5_dp*(nu + 1)) - log_gamma(0.5_dp*nu) - 0.5_dp*log(pi*(nu - 2))
        if (sp%garch) then
            call lv_garch_params(sp, th, om, al, be, tg, pe, ga)
            allocate(g(maxval(dat%tenor)))
            g = 1
        end if
        do i = 1, dat%n
            lh = logh_core(sp, th, dat%tau(i), dat%d(i), dat%slope(i), lw(i), dat%hc(:, i), dat%hs(:, i), dat%cal(i), &
                [dat%lew_o(i), dat%lew_s(i), dat%lew_l(i), lwr(i)], dat%dc(:, i), dat%ds(:, i))
            if (sp%garch) then
                j = dat%tenor(i)
                lh = lh + log(g(j))
            end if
            h = exp(lh)
            if (present(hout)) hout(i) = h
            if (sp%student) then
                l(i) = cst - 0.5_dp*lh - 0.5_dp*(nu + 1)*log(1 + dat%r(i)**2/((nu - 2)*h))
            else
                l(i) = -0.5_dp*(log(twopi) + lh + dat%r(i)**2/h)
            end if
            if (sp%garch) then
                e = dat%r(i)/sqrt(h)
                if (sp%garch_range) then
                    g(j) = om + g(j)*(be + al*(e - tg)**2 + ga*dat%qx(i)/h)
                else
                    g(j) = om + be*g(j) + al*g(j)*(e - tg)**2
                end if
            end if
        end do
    end subroutine lv_obs_loglik

    ! Date-clustered Vuong statistic for model 1 against model 2 from their
    ! observation log-likelihoods: (sum_t D_t - penalty)/sqrt(T S), with D_t
    ! the sum of l1 - l2 on date t and S the Newey-West long-run variance of
    ! D_t (Bartlett weights, lag floor(4 (T/100)^(2/9))). penalty =
    ! p_eff1 - p_eff2 makes it a test of the CLIC difference; z > 1.96
    ! favors model 1 at 5% (for non-nested models; nested ones at the
    ! boundary are non-standard).
    pure real(dp) function lv_vuong(dat, l1, l2, penalty) result(z)
        type(lv_data), intent(in) :: dat
        real(dp), intent(in) :: l1(:), l2(:), penalty
        real(dp) :: dd(dat%ndates), mu, s, gk
        integer :: i, k, nt, lag

        nt = dat%ndates
        dd = 0
        do i = 1, dat%n
            dd(dat%date(i)) = dd(dat%date(i)) + l1(i) - l2(i)
        end do
        mu = sum(dd)/nt
        lag = int(4*(nt/100.0_dp)**(2.0_dp/9))
        s = sum((dd - mu)**2)/nt
        do k = 1, min(lag, nt - 1)
            gk = sum((dd(k + 1:nt) - mu)*(dd(1:nt - k) - mu))/nt
            s = s + 2*(1 - k/(lag + 1.0_dp))*gk
        end do
        ! models that coincide (a nested model at its boundary) have D_t of
        ! rounding size and are not distinguished: z = 0
        z = 0
        if (sqrt(nt*s) > 1.0e-2_dp) z = (sum(dd) - penalty)/sqrt(nt*s)
    end function lv_vuong

    ! mean squared return of calendar codes clo..chi relative to that of all
    ! one-day returns (codes 1-5), in calendar months m with mon(m) true,
    ! optionally weighted by date; nobs counts the returns in clo..chi
    pure subroutine lv_cal_ratio(dat, clo, chi, mon, ratio, nobs, wdate)
        type(lv_data), intent(in) :: dat
        integer, intent(in) :: clo, chi
        logical, intent(in) :: mon(12)
        real(dp), intent(out) :: ratio
        integer, intent(out) :: nobs
        real(dp), intent(in), optional :: wdate(:)
        real(dp) :: s1, w1, s2, w2, wt
        integer :: i, m, c

        s1 = 0
        w1 = 0
        s2 = 0
        w2 = 0
        nobs = 0
        do i = 1, dat%n
            m = min(12, int(12*(dat%t(i) - floor(dat%t(i)))) + 1)
            if (.not. mon(m)) cycle
            c = dat%cal(i)
            wt = 1
            if (present(wdate)) wt = wdate(dat%date(i))
            if (c >= 1 .and. c <= 5) then
                s1 = s1 + wt*dat%r(i)**2
                w1 = w1 + wt
            end if
            if (c >= clo .and. c <= chi) then
                s2 = s2 + wt*dat%r(i)**2
                w2 = w2 + wt
                nobs = nobs + 1
            end if
        end do
        ratio = nan()
        if (w1 > 0 .and. w2 > 0 .and. s1 > 0) ratio = (s2/w2)/(s1/w1)
    end subroutine lv_cal_ratio

    ! composite log-likelihood, optionally weighted by date (bootstrap)
    real(dp) function lv_loglik(sp, th, dat, wdate) result(ll)
        type(lv_spec), intent(in) :: sp
        real(dp), intent(in) :: th(:)
        type(lv_data), intent(in) :: dat
        real(dp), intent(in), optional :: wdate(:)
        real(dp) :: l(dat%n)

        ll = -huge(1.0_dp)
        if (any(abs(th) > 50)) return
        call lv_obs_loglik(sp, th, dat, l)
        if (present(wdate)) then
            ll = sum(wdate(dat%date)*l)
        else
            ll = sum(l)
        end if
        if (ll /= ll) ll = -huge(1.0_dp)
    end function lv_loglik

    ! maximize from th0; with se, Hessian and date-clustered sandwich standard errors
    subroutine lv_fit_model(sp, dat, th0, res, wdate, se)
        type(lv_spec), intent(in) :: sp
        type(lv_data), intent(in) :: dat
        real(dp), intent(in) :: th0(:)
        type(lv_fit), intent(out) :: res
        real(dp), intent(in), optional :: wdate(:)
        logical, intent(in), optional :: se
        real(dp) :: v(size(th0)), f
        integer :: it
        logical :: conv

        v = th0
        call bfgs_minimize_fd(objective, v, 500, 1.0e-6_dp, f, it, conv, h_fd=1.0e-6_dp)
        res%spec = sp
        res%theta = v
        res%names = lv_names(sp)
        res%iterations = it
        res%converged = conv
        res%loglik = lv_loglik(sp, v, dat, wdate)
        if (present(se)) then
            if (se) call standard_errors(sp, dat, res)
        end if
    contains
        subroutine objective(x, fx)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: fx
            real(dp) :: l

            l = lv_loglik(sp, x, dat, wdate)
            fx = merge(huge(1.0_dp)/4, -l/dat%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine lv_fit_model

    subroutine standard_errors(sp, dat, res)
        type(lv_spec), intent(in) :: sp
        type(lv_data), intent(in) :: dat
        type(lv_fit), intent(inout) :: res
        integer :: np, i, j
        real(dp) :: th(size(res%theta)), hs(size(res%theta), size(res%theta)), hi(size(res%theta), size(res%theta)), &
            sc(dat%ndates, size(res%theta)), lp(dat%n), lm(dat%n), f0, fpp, fpm, fmp, fmm, b(size(res%theta), &
            size(res%theta))
        real(dp), parameter :: hh = 1.0e-3_dp
        logical :: ok

        np = size(res%theta)
        th = res%theta
        allocate(res%se_hess(np), res%se_cluster(np))
        res%se_hess = nan()
        res%se_cluster = nan()
        f0 = lv_loglik(sp, th, dat)
        do i = 1, np
            do j = i, np
                if (i == j) then
                    hs(i, i) = -(ll_shift(i, hh, i, 0.0_dp) - 2*f0 + ll_shift(i, -hh, i, 0.0_dp))/hh**2
                else
                    fpp = ll_shift(i, hh, j, hh)
                    fpm = ll_shift(i, hh, j, -hh)
                    fmp = ll_shift(i, -hh, j, hh)
                    fmm = ll_shift(i, -hh, j, -hh)
                    hs(i, j) = -(fpp - fpm - fmp + fmm)/(4*hh*hh)
                    hs(j, i) = hs(i, j)
                end if
            end do
            th(i) = res%theta(i) + 1.0e-4_dp
            call lv_obs_loglik(sp, th, dat, lp)
            th(i) = res%theta(i) - 1.0e-4_dp
            call lv_obs_loglik(sp, th, dat, lm)
            th(i) = res%theta(i)
            sc(:, i) = 0
            do j = 1, dat%n
                sc(dat%date(j), i) = sc(dat%date(j), i) + (lp(j) - lm(j))/2.0e-4_dp
            end do
        end do
        call invert(hs, hi, ok)
        if (.not. ok) return
        b = matmul(transpose(sc), sc)
        res%p_eff = 0
        do i = 1, np
            res%p_eff = res%p_eff + dot_product(b(i, :), hi(:, i))
        end do
        b = matmul(hi, matmul(b, hi))
        do i = 1, np
            res%se_hess(i) = sqrt(max(hi(i, i), 0.0_dp))
            res%se_cluster(i) = sqrt(max(b(i, i), 0.0_dp))
        end do
    contains
        real(dp) function ll_shift(i1, h1, i2, h2) result(l)
            integer, intent(in) :: i1, i2
            real(dp), intent(in) :: h1, h2
            real(dp) :: x(size(res%theta))

            x = res%theta
            x(i1) = x(i1) + h1
            x(i2) = x(i2) + h2
            l = lv_loglik(sp, x, dat)
        end function ll_shift
    end subroutine standard_errors

    pure subroutine invert(a, ainv, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ainv(:, :)
        logical, intent(out) :: ok
        real(dp) :: w(size(a, 1), 2*size(a, 1)), row(2*size(a, 1))
        integer :: n, i, j, p

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do i = 1, n
            w(i, n + i) = 1
        end do
        ok = .false.
        do i = 1, n
            p = maxloc(abs(w(i:n, i)), 1) + i - 1
            if (abs(w(p, i)) <= tiny(1.0_dp)) return
            if (p /= i) then
                row = w(i, :)
                w(i, :) = w(p, :)
                w(p, :) = row
            end if
            w(i, :) = w(i, :)/w(i, i)
            do j = 1, n
                if (j /= i) w(j, :) = w(j, :) - w(j, i)*w(i, :)
            end do
        end do
        ainv = w(:, n + 1:)
        ok = .true.
    end subroutine invert

    ! annualized volatility sqrt(252 mean r^2) of the observations with
    ! lo <= d < hi and taulo <= tau < tauhi, weighted by date (bootstrap);
    ! nobs is the (unweighted) number of observations, nyears the number of
    ! distinct calendar years among them
    ! with relative, sqrt(mean r^2/v) instead: realized volatility relative
    ! to the EWMA forecast (1 when the EWMA is unbiased)
    ! (or, given hvar, relative to the conditional variances hvar)
    subroutine lv_bin_vol(dat, lo, hi, taulo, tauhi, vol, nobs, nyears, wdate, relative, hvar)
        type(lv_data), intent(in) :: dat
        real(dp), intent(in) :: lo, hi, taulo, tauhi
        real(dp), intent(out) :: vol
        integer, intent(out) :: nobs, nyears
        real(dp), intent(in), optional :: wdate(:)
        logical, intent(in), optional :: relative
        real(dp), intent(in), optional :: hvar(:)
        real(dp) :: s, w, wi, sc
        logical :: rel
        logical :: seen(1900:2100)
        integer :: i, y

        rel = .false.
        if (present(relative)) rel = relative
        if (present(hvar)) rel = .true.
        s = 0
        w = 0
        nobs = 0
        seen = .false.
        do i = 1, dat%n
            if (dat%d(i) < lo .or. dat%d(i) >= hi .or. dat%tau(i) < taulo .or. dat%tau(i) >= tauhi) cycle
            wi = 1
            if (present(wdate)) wi = wdate(dat%date(i))
            sc = 1
            if (rel) sc = exp(-(dat%lew(i) + dat%lew_mean))
            if (present(hvar)) sc = 1/hvar(i)
            s = s + wi*sc*dat%r(i)**2
            w = w + wi
            nobs = nobs + 1
            y = min(2100, max(1900, int(dat%t(i))))
            seen(y) = .true.
        end do
        nyears = 0
        do y = 1900, 2100
            if (seen(y)) nyears = nyears + 1
        end do
        vol = nan()
        if (w > 0) vol = sqrt(merge(1.0_dp, 252.0_dp, rel)*s/w)
    end subroutine lv_bin_vol

    ! circular block bootstrap: how many times each date is drawn, in blocks
    ! of len consecutive dates, until ndates dates are drawn
    subroutine lv_block_weights(ndates, len, w)
        integer, intent(in) :: ndates, len
        real(dp), intent(out) :: w(:)
        real(dp) :: u
        integer :: drawn, s, k

        w = 0
        drawn = 0
        do while (drawn < ndates)
            call random_number(u)
            s = int(u*ndates)
            do k = 0, len - 1
                if (drawn >= ndates) exit
                w(modulo(s + k, ndates) + 1) = w(modulo(s + k, ndates) + 1) + 1
                drawn = drawn + 1
            end do
        end do
    end subroutine lv_block_weights
end module qf_level_vol

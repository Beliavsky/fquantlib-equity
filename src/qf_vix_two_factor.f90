! A two-factor displaced model of the VIX futures curve, for pricing VIX
! options and options on VIX futures ETNs (qf_vxx) in one model.
!
!   VIX_T = c + exp(theta_i + y1_T + y2_T)           at a futures expiry T_i,
!   dy1 = -kappa1 y1 dt + dL1,
!   dy2 = -kappa2 y2 dt + lambda dL1 + dL2,          y1_0 = y2_0 = 0,
! L1 and L2 independent Levy processes with mean 0 and variances sigma1^2,
! sigma2^2 per year: NIG(alpha_k, beta_k) (qf_vix_nig), or Brownian when
! alpha_k <= 0. Two speeds give a fast and a slow factor, so the first and
! second futures are imperfectly correlated; lambda correlates the factors.
!
! Clock. The model runs on a grid of business days t_0 = 0 < t_1 < ... (years
! of 365 days, so a weekend step is three days long), and every expiry is a
! grid point. Over step j (length D_j, midpoint m_j) the shocks dL1, dL2 are
! increments of the Levy processes, entering the factors with the decay to
! the midpoint:
!   y1' = e^{-kappa1 D} y1 + e^{-kappa1 D/2} dL1,
!   y2' = e^{-kappa2 D} y2 + e^{-kappa2 D/2} (lambda dL1 + dL2).
! Then x_{T_i} = theta_i + sum_j [a1_ij dL1_j + a2_ij dL2_j] with
! a1 = e^{-kappa1 (T_i - m_j)} + lambda e^{-kappa2 (T_i - m_j)},
! a2 = e^{-kappa2 (T_i - m_j)}, and with psi_k the cumulant of L_k per year
!   K_i(u; from step k) = sum_{j >= k, t_j < T_i} D_j [psi1(u a1_ij) + psi2(u a2_ij)].
! The future on grid day k is exactly a martingale on the grid:
!   F_i(t_k) = c + exp(theta_i + e^{-kappa1 (T_i - t_k)} y1 + e^{-kappa2 (T_i - t_k)} y2
!                  + K_i(1; k)),
! and theta_i = ln(F_i(0) - c) - K_i(1; 0) fits today's futures exactly.
!
! VIX options at T_i: VIX_{T_i} = c + exp(theta_i + Y), Y with cumulant
! K_i(u; 0), priced by COS (1024 terms) as in qf_vix_nig; calls by parity on
! the future. Undiscounted.
!
! Calibration (vix2_calibrate): Levenberg-Marquardt on Black implied
! volatility residuals of VIX options (futures fitted exactly by theta), any
! parameter held by equal bounds.
!
! Calendar helpers: day numbers (days since 1970-01-01), business days
! (weekdays not in a holiday list), and the standard monthly VIX expiry (the
! Wednesday 30 days before the third Friday of the next month, moved to the
! previous business day for holidays).
module qf_vix_two_factor
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix_displaced, only: displaced_implied_vol
    implicit none
    private

    real(dp), parameter :: pi = 3.14159265358979323846_dp
    integer, parameter :: ncos = 1024
    integer, parameter, public :: vix2_nparam = 10

    type, public :: vix2_model
        real(dp) :: c = 0                       ! floor, VIX points
        real(dp) :: kappa1 = 0, kappa2 = 0      ! factor speeds, per year
        real(dp) :: sigma1 = 0, sigma2 = 0      ! driver volatilities, per sqrt(year)
        real(dp) :: alpha1 = 0, beta1 = 0       ! NIG shape of L1 (alpha1 <= 0: Brownian)
        real(dp) :: alpha2 = 0, beta2 = 0       ! NIG shape of L2
        real(dp) :: lambda = 0                  ! loading of L1 on the second factor
    end type vix2_model

    ! The business-day grid and today's futures.
    type, public :: vix2_market
        integer :: n = 0                        ! last grid index (grid is 0..n)
        integer, allocatable :: day(:)          ! day numbers, 0..n
        real(dp), allocatable :: t(:)           ! years from day(0), 0..n
        integer :: m = 0                        ! number of futures
        integer, allocatable :: expiry(:)       ! grid index of each future's expiry, increasing
        real(dp), allocatable :: future(:)      ! today's futures prices
        integer :: previous_expiry = 0          ! day number of the last expiry on or before day(0)
        integer, allocatable :: holidays(:)
        integer :: status = qf_invalid
    end type vix2_market

    ! Per-model tables: theta_i and K_i(1; k) for k = 0..expiry(i).
    type, public :: vix2_tables
        real(dp), allocatable :: theta(:)
        real(dp), allocatable :: krem(:, :)     ! (0:n, m)
        integer :: status = qf_invalid
    end type vix2_tables

    ! VIX options of one expiry: market prices (discounted) and kinds.
    type, public :: vix2_slice
        integer :: future = 0                   ! index of the future (its expiry)
        integer, allocatable :: kind(:)         ! qf_call or qf_put
        real(dp), allocatable :: strike(:), price(:)
    end type vix2_slice

    type, public :: vix2_fit_result
        type(vix2_model) :: model
        real(dp) :: rmse_vol = 0                ! RMS implied-volatility error
        integer :: iterations = 0, used = 0, status = qf_invalid
    end type vix2_fit_result

    public :: vix2_market_make, vix2_prepare, vix2_future, vix2_vix_options, vix2_valid, vix2_vector, &
        vix2_from_vector, vix2_calibrate, vix2_psi, vix2_cumulant, vix2_slice_vols
    public :: vx_day_number, vx_weekday, vx_is_business_day, vx_previous_business_day, vx_monthly_expiry, &
        vx_iso, vx_parse_date, vx_business_days_between
contains
    ! ---------- calendar ----------
    pure integer function vx_day_number(y, m, d) result(z)
        integer, intent(in) :: y, m, d
        integer :: yy, era, yoe, doy, doe

        yy = y
        if (m <= 2) yy = yy - 1
        era = merge(yy, yy - 399, yy >= 0)/400
        yoe = yy - era*400
        doy = (153*(m + merge(-3, 9, m > 2)) + 2)/5 + d - 1
        doe = yoe*365 + yoe/4 - yoe/100 + doy
        z = era*146097 + doe - 719468
    end function vx_day_number

    ! Monday = 0, ..., Sunday = 6.
    pure integer function vx_weekday(z)
        integer, intent(in) :: z

        vx_weekday = modulo(z + 3, 7)
    end function vx_weekday

    pure logical function vx_is_business_day(z, holidays)
        integer, intent(in) :: z, holidays(:)

        vx_is_business_day = vx_weekday(z) <= 4 .and. .not. any(holidays == z)
    end function vx_is_business_day

    pure integer function vx_previous_business_day(z, holidays) result(p)
        integer, intent(in) :: z, holidays(:)

        p = z - 1
        do while (.not. vx_is_business_day(p, holidays))
            p = p - 1
        end do
    end function vx_previous_business_day

    ! Business days in (a, b].
    pure integer function vx_business_days_between(a, b, holidays) result(k)
        integer, intent(in) :: a, b, holidays(:)
        integer :: z

        k = 0
        do z = a + 1, b
            if (vx_is_business_day(z, holidays)) k = k + 1
        end do
    end function vx_business_days_between

    ! Monthly VIX expiry in (year, month): 30 days before the third Friday of
    ! the next month (that Friday moved back to a business day if a holiday),
    ! moved back to a business day if a holiday.
    pure integer function vx_monthly_expiry(year, month, holidays) result(e)
        integer, intent(in) :: year, month, holidays(:)
        integer :: y, m, first, friday

        y = year
        m = month + 1
        if (m > 12) then
            m = 1
            y = y + 1
        end if
        first = vx_day_number(y, m, 1)
        friday = first + modulo(4 - vx_weekday(first), 7) + 14
        if (.not. vx_is_business_day(friday, holidays)) friday = vx_previous_business_day(friday, holidays)
        e = friday - 30
        if (.not. vx_is_business_day(e, holidays)) e = vx_previous_business_day(e, holidays)
    end function vx_monthly_expiry

    function vx_iso(z) result(s)
        integer, intent(in) :: z
        character(len=10) :: s
        integer :: zz, era, doe, yoe, y, doy, mp, d, m

        zz = z + 719468
        era = merge(zz, zz - 146096, zz >= 0)/146097
        doe = zz - era*146097
        yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
        y = yoe + era*400
        doy = doe - (365*yoe + yoe/4 - yoe/100)
        mp = (5*doy + 2)/153
        d = doy - (153*mp + 2)/5 + 1
        m = mp + merge(3, -9, mp < 10)
        if (m <= 2) y = y + 1
        write(s, '(i4.4,"-",i2.2,"-",i2.2)') y, m, d
    end function vx_iso

    ! YYYY-MM-DD to a day number; -huge on failure.
    integer function vx_parse_date(s) result(z)
        character(*), intent(in) :: s
        integer :: y, m, d, io

        z = -huge(1)
        if (len_trim(s) < 10) return
        read(s(1:4), *, iostat=io) y
        if (io /= 0) return
        read(s(6:7), *, iostat=io) m
        if (io /= 0) return
        read(s(9:10), *, iostat=io) d
        if (io /= 0) return
        z = vx_day_number(y, m, d)
    end function vx_parse_date

    ! ---------- market ----------
    ! The grid of business days from valuation (a business day) through the
    ! last expiry; expiries must be business days after valuation, increasing.
    ! previous_expiry (day number) defaults to the standard monthly expiry
    ! on or before the valuation date.
    function vix2_market_make(valuation, expiries, futures, holidays, previous_expiry) result(mk)
        integer, intent(in) :: valuation, expiries(:)
        real(dp), intent(in) :: futures(:)
        integer, intent(in), optional :: holidays(:), previous_expiry
        type(vix2_market) :: mk
        integer :: z, k, i, y, mo

        if (present(holidays)) then
            mk%holidays = holidays
        else
            allocate(mk%holidays(0))
        end if
        mk%status = qf_invalid
        if (size(expiries) < 1 .or. size(futures) /= size(expiries)) return
        if (.not. vx_is_business_day(valuation, mk%holidays)) return
        if (expiries(1) <= valuation .or. .not. all(futures > 0)) return
        do i = 1, size(expiries)
            if (.not. vx_is_business_day(expiries(i), mk%holidays)) return
            if (i > 1) then
                if (expiries(i) <= expiries(i-1)) return
            end if
        end do
        mk%n = vx_business_days_between(valuation, expiries(size(expiries)), mk%holidays)
        allocate(mk%day(0:mk%n), mk%t(0:mk%n))
        k = 0
        mk%day(0) = valuation
        do z = valuation + 1, expiries(size(expiries))
            if (vx_is_business_day(z, mk%holidays)) then
                k = k + 1
                mk%day(k) = z
            end if
        end do
        mk%t = (mk%day - valuation)/365.0_dp
        mk%m = size(expiries)
        allocate(mk%expiry(mk%m))
        do i = 1, mk%m
            mk%expiry(i) = findloc(mk%day, expiries(i), 1) - 1
        end do
        mk%future = futures
        if (present(previous_expiry)) then
            mk%previous_expiry = previous_expiry
        else
            ! the standard expiry on or before valuation: try this month and the previous ones
            mk%previous_expiry = -huge(1)
            call civil(valuation, y, mo)
            do i = 0, 2
                z = vx_monthly_expiry(y, mo, mk%holidays)
                if (z <= valuation) then
                    mk%previous_expiry = z
                    exit
                end if
                mo = mo - 1
                if (mo < 1) then
                    mo = 12
                    y = y - 1
                end if
            end do
        end if
        if (mk%previous_expiry > valuation .or. mk%previous_expiry == -huge(1)) return
        mk%status = qf_ok
    contains
        subroutine civil(z, y, m)
            integer, intent(in) :: z
            integer, intent(out) :: y, m
            character(len=10) :: s

            s = vx_iso(z)
            read(s(1:4), *) y
            read(s(6:7), *) m
        end subroutine civil
    end function vix2_market_make

    ! ---------- model ----------
    pure logical function vix2_valid(p)
        type(vix2_model), intent(in) :: p

        vix2_valid = p%kappa1 >= 0 .and. p%kappa2 >= 0 .and. p%sigma1 >= 0 .and. p%sigma2 >= 0 .and. &
            ieee_is_finite(p%c) .and. ieee_is_finite(p%lambda) .and. &
            (p%alpha1 <= 0 .or. abs(p%beta1) < p%alpha1) .and. (p%alpha2 <= 0 .or. abs(p%beta2) < p%alpha2)
    end function vix2_valid

    pure function vix2_vector(p) result(v)
        type(vix2_model), intent(in) :: p
        real(dp) :: v(vix2_nparam)

        v = [p%c, p%kappa1, p%kappa2, p%sigma1, p%sigma2, p%alpha1, p%beta1, p%alpha2, p%beta2, p%lambda]
    end function vix2_vector

    pure function vix2_from_vector(v) result(p)
        real(dp), intent(in) :: v(vix2_nparam)
        type(vix2_model) :: p

        p = vix2_model(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10))
    end function vix2_from_vector

    ! Cumulant per year of driver k (1 or 2) at complex u.
    pure complex(dp) function vix2_psi(p, k, u) result(v)
        type(vix2_model), intent(in) :: p
        integer, intent(in) :: k
        complex(dp), intent(in) :: u
        real(dp) :: al, be, sg, gam, delta

        if (k == 1) then
            al = p%alpha1
            be = p%beta1
            sg = p%sigma1
        else
            al = p%alpha2
            be = p%beta2
            sg = p%sigma2
        end if
        if (al <= 0) then
            v = 0.5_dp*sg*sg*u*u
        else
            gam = sqrt(al*al - be*be)
            delta = sg*sg*gam**3/(al*al)
            v = -delta*be/gam*u + delta*(gam - sqrt(al*al - (be + u)**2))
        end if
    end function vix2_psi

    ! Real cumulant usable at real u (alpha^2 - (beta + u)^2 > 0)?
    pure logical function real_ok(p, k, u)
        type(vix2_model), intent(in) :: p
        integer, intent(in) :: k
        real(dp), intent(in) :: u

        if (k == 1) then
            real_ok = p%alpha1 <= 0 .or. p%alpha1**2 - (p%beta1 + u)**2 > 0
        else
            real_ok = p%alpha2 <= 0 .or. p%alpha2**2 - (p%beta2 + u)**2 > 0
        end if
    end function real_ok

    pure subroutine loadings(p, mk, i, j, a1, a2)
        type(vix2_model), intent(in) :: p
        type(vix2_market), intent(in) :: mk
        integer, intent(in) :: i, j
        real(dp), intent(out) :: a1, a2
        real(dp) :: s

        s = mk%t(mk%expiry(i)) - 0.5_dp*(mk%t(j) + mk%t(j+1))
        a2 = exp(-p%kappa2*s)
        a1 = exp(-p%kappa1*s) + p%lambda*a2
    end subroutine loadings

    ! K_i(u; from step k).
    pure complex(dp) function vix2_cumulant(p, mk, i, k, u) result(v)
        type(vix2_model), intent(in) :: p
        type(vix2_market), intent(in) :: mk
        integer, intent(in) :: i, k
        complex(dp), intent(in) :: u
        real(dp) :: a1, a2
        integer :: j

        v = 0
        do j = k, mk%expiry(i) - 1
            call loadings(p, mk, i, j, a1, a2)
            v = v + (mk%t(j+1) - mk%t(j))*(vix2_psi(p, 1, u*a1) + vix2_psi(p, 2, u*a2))
        end do
    end function vix2_cumulant

    pure function vix2_prepare(p, mk) result(tb)
        type(vix2_model), intent(in) :: p
        type(vix2_market), intent(in) :: mk
        type(vix2_tables) :: tb
        real(dp) :: a1, a2, d
        integer :: i, j

        tb%status = qf_invalid
        if (mk%status /= qf_ok .or. .not. vix2_valid(p)) return
        if (.not. all(mk%future > p%c)) return
        allocate(tb%theta(mk%m), tb%krem(0:mk%n, mk%m))
        tb%krem = 0
        do i = 1, mk%m
            do j = mk%expiry(i) - 1, 0, -1
                call loadings(p, mk, i, j, a1, a2)
                if (.not. (real_ok(p, 1, a1) .and. real_ok(p, 2, a2))) return
                d = mk%t(j+1) - mk%t(j)
                tb%krem(j, i) = tb%krem(j+1, i) + d*real(vix2_psi(p, 1, cmplx(a1, 0.0_dp, dp)) + &
                    vix2_psi(p, 2, cmplx(a2, 0.0_dp, dp)))
            end do
            tb%theta(i) = log(mk%future(i) - p%c) - tb%krem(0, i)
        end do
        tb%status = qf_ok
    end function vix2_prepare

    ! Future i on grid day k given the factors (k <= expiry(i)).
    pure elemental real(dp) function vix2_future(p, mk, tb, i, k, y1, y2) result(f)
        type(vix2_model), intent(in) :: p
        type(vix2_market), intent(in) :: mk
        type(vix2_tables), intent(in) :: tb
        integer, intent(in) :: i, k
        real(dp), intent(in) :: y1, y2
        real(dp) :: s

        s = mk%t(mk%expiry(i)) - mk%t(k)
        f = p%c + exp(tb%theta(i) + exp(-p%kappa1*s)*y1 + exp(-p%kappa2*s)*y2 + tb%krem(k, i))
    end function vix2_future

    ! Undiscounted VIX calls and puts at the expiry of future i.
    pure subroutine vix2_vix_options(p, mk, tb, i, strike, call, put)
        type(vix2_model), intent(in) :: p
        type(vix2_market), intent(in) :: mk
        type(vix2_tables), intent(in) :: tb
        integer, intent(in) :: i
        real(dp), intent(in) :: strike(:)
        real(dp), intent(out) :: call(:), put(:)
        complex(dp) :: cf(0:ncos-1)
        real(dp) :: c2, c4, a1, a2, d, lo, hi, f
        integer :: j, l

        call = ieee_value(0.0_dp, ieee_quiet_nan)
        put = call
        if (tb%status /= qf_ok) return
        f = mk%future(i)
        c2 = 0
        c4 = 0
        do j = 0, mk%expiry(i) - 1
            call loadings(p, mk, i, j, a1, a2)
            d = mk%t(j+1) - mk%t(j)
            c2 = c2 + d*(p%sigma1**2*a1**2 + p%sigma2**2*a2**2)
            c4 = c4 + d*(k4(p%alpha1, p%beta1, p%sigma1)*a1**4 + k4(p%alpha2, p%beta2, p%sigma2)*a2**4)
        end do
        do l = 1, size(strike)
            if (strike(l) <= p%c) then
                put(l) = 0
                call(l) = f - strike(l)
            end if
        end do
        if (c2 < 1.0e-14_dp) then
            do l = 1, size(strike)
                put(l) = max(strike(l) - f, 0.0_dp)
                call(l) = max(f - strike(l), 0.0_dp)
            end do
            return
        end if
        hi = 12*sqrt(c2 + sqrt(c4))
        lo = -hi
        do j = 0, ncos - 1
            cf(j) = exp(vix2_cumulant(p, mk, i, 0, cmplx(0.0_dp, j*pi/(hi - lo), dp)))
        end do
        do l = 1, size(strike)
            if (strike(l) <= p%c) cycle
            put(l) = (strike(l) - p%c)*cos_put(cf, lo, hi, tb%theta(i) - log(strike(l) - p%c))
            call(l) = put(l) + f - strike(l)
        end do
    contains
        pure real(dp) function k4(al, be, sg)
            real(dp), intent(in) :: al, be, sg
            real(dp) :: gam, delta

            k4 = 0
            if (al <= 0) return
            gam = sqrt(al*al - be*be)
            delta = sg*sg*gam**3/(al*al)
            k4 = 3*delta*al*al*(al*al + 4*be*be)/gam**7
        end function k4
    end subroutine vix2_vix_options

    ! E[(1 - e^{y + d})^+] by COS on [a, b].
    pure real(dp) function cos_put(cf, a, b, d) result(total)
        complex(dp), intent(in) :: cf(0:)
        real(dp), intent(in) :: a, b, d
        real(dp) :: m, u, chi, psi, vk, w
        integer :: j

        total = 0
        m = min(b, -d)
        if (m <= a) return
        do j = 0, size(cf) - 1
            u = j*pi/(b - a)
            chi = (cos(u*(m - a))*exp(m) - exp(a) + u*sin(u*(m - a))*exp(m))/(1 + u*u)
            if (j == 0) then
                psi = m - a
            else
                psi = sin(u*(m - a))/u
            end if
            vk = 2/(b - a)*(psi - exp(d)*chi)
            w = merge(0.5_dp, 1.0_dp, j == 0)
            total = total + w*real(cf(j)*exp(cmplx(0.0_dp, -u*a, dp)))*vk
        end do
    end function cos_put

    ! Black implied volatilities of a slice: market (from discounted prices
    ! at rate r) and model. NaN where a price carries no volatility.
    subroutine vix2_slice_vols(p, mk, tb, s, rate, market_vol, model_vol)
        type(vix2_model), intent(in) :: p
        type(vix2_market), intent(in) :: mk
        type(vix2_tables), intent(in) :: tb
        type(vix2_slice), intent(in) :: s
        real(dp), intent(in) :: rate
        real(dp), intent(out) :: market_vol(:), model_vol(:)
        real(dp) :: call(size(s%strike)), put(size(s%strike)), tau, f, df, c
        integer :: l

        tau = mk%t(mk%expiry(s%future))
        f = mk%future(s%future)
        df = exp(-rate*tau)
        call vix2_vix_options(p, mk, tb, s%future, s%strike, call, put)
        do l = 1, size(s%strike)
            ! as a call price (parity), then Black on the future
            c = s%price(l)/df
            if (s%kind(l) == qf_put) c = c + f - s%strike(l)
            market_vol(l) = displaced_implied_vol(c, f, s%strike(l), 0.0_dp, tau)
            model_vol(l) = displaced_implied_vol(call(l), f, s%strike(l), 0.0_dp, tau)
        end do
    end subroutine vix2_slice_vols

    ! Levenberg-Marquardt on implied-volatility residuals. Parameters with
    ! lo == hi are held; free ones move in z with p = lo + (hi - lo)/(1 + e^{-z}).
    function vix2_calibrate(mk, slices, rate, start, lo, hi, limit) result(out)
        type(vix2_market), intent(in) :: mk
        type(vix2_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: rate, start(vix2_nparam), lo(vix2_nparam), hi(vix2_nparam)
        integer, intent(in) :: limit
        type(vix2_fit_result) :: out
        integer, allocatable :: free(:)
        real(dp), allocatable :: z(:), r(:), rt(:), jac(:, :), a(:, :), g(:), step(:), zt(:)
        real(dp) :: cost, tcost, mu, h
        integer :: nf, nr, it, k, info
        logical :: ok

        out%status = qf_invalid
        out%model = vix2_from_vector(start)
        if (any(lo > hi) .or. any(start < lo) .or. any(start > hi)) return
        free = pack([(k, k = 1, vix2_nparam)], hi > lo)
        nf = size(free)
        nr = sum([(size(slices(k)%strike), k = 1, size(slices))])
        if (nr < max(nf, 1)) return
        allocate(r(nr), rt(nr), jac(nr, nf), a(nf, nf), g(nf), step(nf))
        z = [(logit(start(free(k)), lo(free(k)), hi(free(k))), k = 1, nf)]
        call residuals(z, r, ok)
        if (.not. ok) return
        cost = sum(r*r)
        mu = 1.0e-3_dp
        do it = 1, limit
            out%iterations = it
            h = 1.0e-5_dp
            do k = 1, nf
                zt = z
                zt(k) = zt(k) + h
                call residuals(zt, rt, ok)
                if (.not. ok) then
                    zt(k) = z(k) - h
                    call residuals(zt, rt, ok)
                    if (.not. ok) return
                    jac(:, k) = (r - rt)/h
                else
                    jac(:, k) = (rt - r)/h
                end if
            end do
            g = matmul(transpose(jac), r)
            do
                a = matmul(transpose(jac), jac)
                do k = 1, nf
                    a(k, k) = a(k, k)*(1 + mu) + 1.0e-12_dp
                end do
                call solve(a, -g, step, info)
                if (info /= 0) then
                    mu = mu*10
                    if (mu > 1.0e10_dp) exit
                    cycle
                end if
                zt = z + step
                call residuals(zt, rt, ok)
                if (ok) then
                    tcost = sum(rt*rt)
                    if (tcost < cost) exit
                end if
                mu = mu*10
                if (mu > 1.0e10_dp) exit
            end do
            if (mu > 1.0e10_dp) exit
            if (cost - tcost < 1.0e-12_dp*(1 + cost) .and. maxval(abs(step)) < 1.0e-8_dp) then
                z = zt
                r = rt
                cost = tcost
                exit
            end if
            z = zt
            r = rt
            cost = tcost
            mu = max(mu/10, 1.0e-12_dp)
        end do
        out%model = vix2_from_vector(params(z))
        out%used = count(ieee_is_finite(r) .and. r /= 0)
        out%rmse_vol = sqrt(cost/nr)
        out%status = qf_ok
    contains
        pure real(dp) function logit(x, l, u)
            real(dp), intent(in) :: x, l, u
            real(dp) :: q

            q = min(max((x - l)/(u - l), 1.0e-9_dp), 1 - 1.0e-9_dp)
            logit = log(q/(1 - q))
        end function logit

        function params(zz) result(v)
            real(dp), intent(in) :: zz(:)
            real(dp) :: v(vix2_nparam)
            integer :: q

            v = start
            do q = 1, nf
                v(free(q)) = lo(free(q)) + (hi(free(q)) - lo(free(q)))/(1 + exp(-zz(q)))
            end do
        end function params

        subroutine residuals(zz, res, good)
            real(dp), intent(in) :: zz(:)
            real(dp), intent(out) :: res(:)
            logical, intent(out) :: good
            type(vix2_model) :: p
            type(vix2_tables) :: tb
            real(dp), allocatable :: mv(:), pv(:)
            integer :: q, o, ns

            p = vix2_from_vector(params(zz))
            good = .false.
            res = 0
            if (.not. vix2_valid(p)) return
            tb = vix2_prepare(p, mk)
            if (tb%status /= qf_ok) return
            o = 0
            do q = 1, size(slices)
                ns = size(slices(q)%strike)
                allocate(mv(ns), pv(ns))
                call vix2_slice_vols(p, mk, tb, slices(q), rate, mv, pv)
                where (ieee_is_finite(mv) .and. ieee_is_finite(pv))
                    res(o+1:o+ns) = pv - mv
                elsewhere (ieee_is_finite(mv))
                    res(o+1:o+ns) = 1          ! model price outside the volatility range: penalty
                elsewhere
                    res(o+1:o+ns) = 0          ! market quote carries no volatility: ignored
                end where
                o = o + ns
                deallocate(mv, pv)
            end do
            good = .true.
        end subroutine residuals

        ! Gaussian elimination with partial pivoting.
        subroutine solve(m, b, x, flag)
            real(dp), intent(in) :: m(:, :), b(:)
            real(dp), intent(out) :: x(:)
            integer, intent(out) :: flag
            real(dp) :: w(size(b), size(b) + 1), t(size(b) + 1)
            integer :: i, j, piv, q

            q = size(b)
            w(:, 1:q) = m
            w(:, q+1) = b
            flag = 0
            do i = 1, q
                piv = maxloc(abs(w(i:, i)), 1) + i - 1
                if (abs(w(piv, i)) < 1.0e-300_dp) then
                    flag = 1
                    return
                end if
                t = w(i, :)
                w(i, :) = w(piv, :)
                w(piv, :) = t
                do j = i + 1, q
                    w(j, :) = w(j, :) - w(j, i)/w(i, i)*w(i, :)
                end do
            end do
            do i = q, 1, -1
                x(i) = (w(i, q+1) - sum(w(i, i+1:q)*x(i+1:q)))/w(i, i)
            end do
        end subroutine solve
    end function vix2_calibrate
end module qf_vix_two_factor

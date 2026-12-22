! SPX and VIX options under one-factor GARCH models specified under the
! pricing measure, on a daily grid (dt = 1/252, one step a trading day):
!
!   ln(S_t/S_{t-1}) = (r - q) dt - kappa(sqrt h_t) + sqrt(h_t) z_t,
!   NAGARCH:       h_{t+1} = omega + beta h_t + alpha h_t (z_t - theta)^2,
!   Heston-Nandi:  h_{t+1} = omega + beta h_t + alpha (z_t - gamma sqrt h_t)^2,
!   Realized GARCH (log-linear, Hansen, Huang and Shek 2012; Tong and Huang
!   2020): log h_{t+1} = omega + beta log h_t + tau1 z_t + tau2 (z_t^2 - 1)
!                        + eta u_t,
!   with u_t standard normal, independent of z_t: the variance's own noise
!   (eta = gamma sigma of the historical model, whose measurement equation
!   does not otherwise enter prices). In garch_q_parameters, for this kind,
!   omega is the log-scale intercept, alpha holds tau2, asym holds tau1 and
!   eta the noise; tau2 < 0.4 keeps E[h] finite.
!
! z_t i.i.d. with mean 0 and variance 1, standard normal or standardized NIG
! with shape (a, b) (a > |b|; delta = gamma0^3/a^2, mu = -delta b/gamma0,
! gamma0 = sqrt(a^2 - b^2)), and kappa(s) = ln E[e^{s z}] its cumulant
! generating function, so S/F is a martingale. h_1, the variance of the first
! day, is the state. The asymmetry (theta or gamma; garch_q_parameters%asym)
! is the risk-neutral one: under the usual Duan / Heston-Nandi measure
! changes it is the historical one plus the price of risk. A Student t has no
! moment generating function, so it cannot be used here; NIG can.
!
! VIX: with N = 21 trading days (30 calendar days) and tau = N dt,
!   VIX_t^2 = 1e4 (2/tau) E_t[ln F - ln S_{t+N}] = 1e4 (2/tau) sum_{k=1}^N E_t[kappa(sqrt h_{t+k})],
! the log-contract definition, which reduces to (1/tau) sum E[h] for normal
! z. The model is Markov in h, so VIX is a function of the next day's
! variance: G_k(h) = kappa(sqrt h) + E_z[G_{k-1}(h'(h, z))], G_N tabulated on
! a log-spaced grid of h (2% to 400% annual volatility) by quadrature over
! the density of z, interpolated linearly in h (G is nearly affine in h).
! For Realized GARCH the expectation over u is taken first, on the grid:
! Ghat(h) = E_u[G_{k-1}(h e^{eta u})], then E_z[Ghat(h'(h, z, u = 0))].
!
! SPX options: Monte Carlo of ln(S_T/F) with S_T/F as control variate (put-call
! parity is exact). VIX futures and options: the same paths give h after the
! last day, and VIX_T = VIX(h). Maturities round to whole trading days.
! Random numbers are counter-based with a fixed seed, so prices are smooth in
! the parameters (for calibration). For normal Heston-Nandi,
! garch_hn_price_strip gives the semi-closed form (Heston and Nandi 2000):
! E[(S_T/F)^phi] = exp(A + B h_1) with, per day backwards from A = B = 0,
!   A <- A + B omega - ln(1 - 2 alpha B)/2,
!   B <- -phi/2 + beta B + alpha gamma^2 B + (phi - 2 alpha gamma B)^2/(2 (1 - 2 alpha B)),
! priced by the Lewis formula.
module qf_garch_options
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_mc_random, only: counter_normal, counter_uniform
    use qf_lewis, only: lewis_strip
    use qf_cf_models, only: cfm_bessel_kve
    implicit none
    private

    integer, parameter, public :: garch_nagarch = 1, garch_hn = 2, garch_rg = 3
    integer, parameter, public :: garch_q_np = 8      ! h1 omega alpha beta asym nig_alpha nig_beta eta
    real(dp), parameter, public :: garch_dt = 1.0_dp/252
    integer, parameter, public :: garch_vix_days = 21, garch_default_paths = 32768, garch_max_paths = 1048575
    integer, parameter :: ngrid = 241, nz = 4001, nu = 161
    real(dp), parameter :: umax = 8
    real(dp), parameter :: zmax = 40, vol_lo = 0.02_dp, vol_hi = 4.0_dp, pi = acos(-1.0_dp)
    integer(int64), parameter :: default_seed = 20261220_int64

    type, public :: garch_q_parameters
        integer :: kind = garch_nagarch
        real(dp) :: h1 = 0          ! variance of the first day (daily units)
        real(dp) :: omega = 0, alpha = 0, beta = 0
        real(dp) :: asym = 0        ! NAGARCH theta or Heston-Nandi gamma
        real(dp) :: nig_alpha = 0   ! standardized NIG shape a (<= 0: normal z)
        real(dp) :: nig_beta = 0    ! standardized NIG skew b
        real(dp) :: eta = 0         ! Realized GARCH: sd of the variance's own log shock
    end type garch_q_parameters

    type, public :: garch_q_result
        real(dp) :: price, standard_error
        integer :: status
    end type garch_q_result

    type, public :: garch_q_vix_result
        real(dp) :: price, standard_error, future
        integer :: status
    end type garch_q_vix_result

    ! G_N on the grid of h; vix(h) = 100 sqrt(2 G_N(h)/tau).
    type, public :: garch_vix_table
        real(dp) :: h(ngrid) = 0, g(ngrid) = 0
        integer :: status = qf_invalid
    end type garch_vix_table

    public :: garch_q_valid, garch_q_persistence, garch_q_cumulant, garch_q_next, garch_q_vix_table, &
        garch_q_vix, garch_q_price_strip, garch_q_vix_future, garch_q_vix_option_strip, garch_hn_price_strip, &
        garch_q_vector, garch_q_model, garch_q_log_contract
contains
    pure function garch_q_vector(m) result(x)
        type(garch_q_parameters), intent(in) :: m
        real(dp) :: x(garch_q_np)

        x = [m%h1, m%omega, m%alpha, m%beta, m%asym, m%nig_alpha, m%nig_beta, m%eta]
    end function garch_q_vector

    pure type(garch_q_parameters) function garch_q_model(kind, x) result(m)
        integer, intent(in) :: kind
        real(dp), intent(in) :: x(:)      ! seven values, or eight with eta last

        m = garch_q_parameters(kind, x(1), x(2), x(3), x(4), x(5), x(6), x(7))
        if (size(x) >= 8) m%eta = x(8)
    end function garch_q_model

    pure real(dp) function garch_q_persistence(m) result(p)
        type(garch_q_parameters), intent(in) :: m

        if (m%kind == garch_hn) then
            p = m%beta + m%alpha*m%asym**2
        else if (m%kind == garch_rg) then
            p = m%beta                          ! of log h
        else
            p = m%beta + m%alpha*(1 + m%asym**2)
        end if
    end function garch_q_persistence

    pure elemental logical function garch_q_valid(m)
        type(garch_q_parameters), intent(in) :: m

        garch_q_valid = all(ieee_is_finite([m%h1, m%omega, m%alpha, m%beta, m%asym, m%nig_alpha, m%nig_beta, &
            m%eta]))
        if (.not. garch_q_valid) return
        if (m%kind == garch_rg) then
            garch_q_valid = m%h1 > 0 .and. abs(m%beta) < 1 .and. m%alpha < 0.4_dp .and. m%eta >= 0 .and. &
                m%h1 <= (vol_hi**2)*garch_dt
        else
            garch_q_valid = (m%kind == garch_nagarch .or. m%kind == garch_hn) .and. m%h1 > 0 .and. &
                m%omega > 0 .and. m%alpha > 0 .and. m%beta >= 0 .and. garch_q_persistence(m) < 1 .and. &
                m%h1 <= (vol_hi**2)*garch_dt .and. m%eta == 0
        end if
        ! NIG: E[e^{s z}] must exist for s = sqrt(h) up to the grid's largest
        ! variance (sqrt(h) <= 0.26).
        if (garch_q_valid .and. m%nig_alpha > 0) garch_q_valid = m%nig_alpha - abs(m%nig_beta) > 0.3_dp
    end function garch_q_valid

    ! kappa(s) = ln E[e^{s z}].
    pure elemental real(dp) function garch_q_cumulant(m, s) result(k)
        type(garch_q_parameters), intent(in) :: m
        real(dp), intent(in) :: s
        real(dp) :: g0, dl

        if (m%nig_alpha <= 0) then
            k = 0.5_dp*s*s
        else
            g0 = sqrt(m%nig_alpha**2 - m%nig_beta**2)
            dl = g0**3/m%nig_alpha**2
            k = -dl*m%nig_beta/g0*s + dl*(g0 - sqrt(m%nig_alpha**2 - (m%nig_beta + s)**2))
        end if
    end function garch_q_cumulant

    ! The next day's variance after shock z (Realized GARCH: with u = 0).
    pure elemental real(dp) function garch_q_next(m, h, z) result(hn)
        type(garch_q_parameters), intent(in) :: m
        real(dp), intent(in) :: h, z

        if (m%kind == garch_rg) then
            hn = exp(m%omega + m%beta*log(h) + m%asym*z + m%alpha*(z*z - 1))
        else if (m%kind == garch_hn) then
            hn = m%omega + m%beta*h + m%alpha*(z - m%asym*sqrt(h))**2
        else
            hn = m%omega + m%beta*h + m%alpha*h*(z - m%asym)**2
        end if
    end function garch_q_next

    ! Quadrature nodes and weights for z: a uniform grid on [-zmax, zmax]
    ! weighted by the density, normalized to total 1.
    pure subroutine z_rule(m, z, w)
        type(garch_q_parameters), intent(in) :: m
        real(dp), intent(out) :: z(nz), w(nz)
        real(dp) :: g0, dl, mu, q
        integer :: j

        z = [(-zmax + 2*zmax*(j - 1)/real(nz - 1, dp), j = 1, nz)]
        if (m%nig_alpha <= 0) then
            w = exp(-0.5_dp*z*z)
        else
            g0 = sqrt(m%nig_alpha**2 - m%nig_beta**2)
            dl = g0**3/m%nig_alpha**2
            mu = -dl*m%nig_beta/g0
            do j = 1, nz
                q = sqrt(dl*dl + (z(j) - mu)**2)
                ! a delta K1(a q)/(pi q) e^{delta g0 + b (z - mu)}, K1 = kve e^{-x}
                w(j) = exp(log(m%nig_alpha*dl/(pi*q)) + log(real(cfm_bessel_kve(1.0_dp, cmplx(m%nig_alpha*q, &
                    0.0_dp, dp)), dp)) - m%nig_alpha*q + dl*g0 + m%nig_beta*(z(j) - mu))
            end do
        end if
        w = w/sum(w)
    end subroutine z_rule

    pure function garch_q_vix_table(m) result(t)
        type(garch_q_parameters), intent(in) :: m
        type(garch_vix_table) :: t
        real(dp) :: z(nz), w(nz), gprev(ngrid), lo, hi, cut, uq(nu), wu(nu)
        integer :: i, j, k

        if (.not. garch_q_valid(m)) return
        call z_rule(m, z, w)
        cut = 1.0e-16_dp*maxval(w)
        lo = log(vol_lo**2*garch_dt)
        hi = log(vol_hi**2*garch_dt)
        t%h = [(exp(lo + (hi - lo)*(i - 1)/real(ngrid - 1, dp)), i = 1, ngrid)]
        t%g = garch_q_cumulant(m, sqrt(t%h))
        if (m%kind == garch_rg .and. m%eta > 0) then
            uq = [(-umax + 2*umax*(j - 1)/real(nu - 1, dp), j = 1, nu)]
            wu = exp(-0.5_dp*uq*uq)
            wu = wu/sum(wu)
        end if
        do k = 2, garch_vix_days
            gprev = t%g
            if (m%kind == garch_rg .and. m%eta > 0) then
                ! Ghat(h) = E_u[G(h e^{eta u})], so that E_{z,u}[G(h')] = E_z[Ghat(h'(z, u = 0))]
                do i = 1, ngrid
                    t%g(i) = 0
                    do j = 1, nu
                        t%g(i) = t%g(i) + wu(j)*interp(t%h, gprev, t%h(i)*exp(m%eta*uq(j)))
                    end do
                end do
                gprev = t%g
            end if
            do i = 1, ngrid
                t%g(i) = garch_q_cumulant(m, sqrt(t%h(i)))
                do j = 1, nz
                    if (w(j) < cut) cycle
                    t%g(i) = t%g(i) + w(j)*interp(t%h, gprev, garch_q_next(m, t%h(i), z(j)))
                end do
            end do
        end do
        t%status = qf_ok
        if (.not. all(ieee_is_finite(t%g))) t%status = qf_invalid
    end function garch_q_vix_table

    ! Linear interpolation in h, linear extrapolation beyond the ends.
    pure real(dp) function interp(x, y, v) result(r)
        real(dp), intent(in) :: x(:), y(:), v
        integer :: lo, hi, mid

        if (v <= x(1)) then
            r = y(1) + (y(2) - y(1))*(v - x(1))/(x(2) - x(1))
        else if (v >= x(size(x))) then
            r = y(size(x)) + (y(size(x)) - y(size(x)-1))*(v - x(size(x)))/(x(size(x)) - x(size(x)-1))
        else
            lo = 1
            hi = size(x)
            do while (hi - lo > 1)
                mid = (lo + hi)/2
                if (x(mid) <= v) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            r = y(lo) + (y(hi) - y(lo))*(v - x(lo))/(x(hi) - x(lo))
        end if
    end function interp

    ! VIX (points) when the next day's variance is h.
    pure elemental real(dp) function garch_q_vix(t, h) result(v)
        type(garch_vix_table), intent(in) :: t
        real(dp), intent(in) :: h

        v = 100*sqrt(max(2*interp(t%h, t%g, h)/(garch_vix_days*garch_dt), 0.0_dp))
    end function garch_q_vix

    ! One standardized shock.
    pure real(dp) function draw(m, idx, seed) result(z)
        type(garch_q_parameters), intent(in) :: m
        integer(int64), intent(in) :: idx, seed
        real(dp) :: g0, dl, mig, lig, y, xi, u, v

        if (m%nig_alpha <= 0) then
            z = counter_normal(idx, 71_int64, seed)
            return
        end if
        ! NIG(a, b, delta, mu) = mu + b V + sqrt(V) N, V inverse Gaussian with
        ! mean delta/g0 and shape delta^2 (Michael-Schucany-Haas).
        g0 = sqrt(m%nig_alpha**2 - m%nig_beta**2)
        dl = g0**3/m%nig_alpha**2
        mig = dl/g0
        lig = dl*dl
        y = counter_normal(idx, 71_int64, seed)**2
        xi = mig + mig*mig*y/(2*lig) - mig/(2*lig)*sqrt(4*mig*lig*y + (mig*y)**2)
        u = counter_uniform(idx, 72_int64, seed)
        v = merge(xi, mig*mig/xi, u <= mig/(mig + xi))
        z = -dl*m%nig_beta/g0 + m%nig_beta*v + sqrt(v)*counter_normal(idx, 73_int64, seed)
    end function draw

    ! Paths over n days: x = ln(S_n/F) and the variance of day n + 1.
    pure subroutine simulate(m, n, paths, seed, x, hlast, ksum)
        type(garch_q_parameters), intent(in) :: m
        integer, intent(in) :: n, paths
        integer(int64), intent(in) :: seed
        real(dp), intent(out) :: x(paths), hlast(paths)
        real(dp), intent(out), optional :: ksum(paths)     ! sum of kappa(sqrt h) over the n days
        real(dp) :: h, z, hmax, kk
        integer :: p, k

        hmax = vol_hi**2*garch_dt
        if (present(ksum)) ksum = 0
        do p = 1, paths
            h = m%h1
            x(p) = 0
            do k = 1, n
                ! Philox2x32 counters are 32-bit: path*4096 + day < 2^32
                z = draw(m, int(p - 1, int64)*4096_int64 + k, seed)
                kk = garch_q_cumulant(m, sqrt(h))
                if (present(ksum)) ksum(p) = ksum(p) + kk
                x(p) = x(p) - kk + sqrt(h)*z
                if (m%kind == garch_rg) then
                    h = min(garch_q_next(m, h, z)*exp(m%eta*counter_normal(int(p - 1, int64)*4096_int64 + k, &
                        74_int64, seed)), hmax)
                else
                    h = min(garch_q_next(m, h, z), hmax)
                end if
            end do
            hlast(p) = h
        end do
    end subroutine simulate

    ! European SPX options (present values); paths default garch_default_paths.
    pure subroutine garch_q_price_strip(side, spot, strike, maturity, rate, dividend_yield, m, out, paths, seed)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(garch_q_parameters), intent(in) :: m
        type(garch_q_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: x(:), hl(:), s(:), pay(:)
        real(dp) :: f, df, b, ms, mp, vs
        integer :: np, n, j
        integer(int64) :: sd

        out = garch_q_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (.not. garch_q_valid(m) .or. .not. (spot > 0) .or. .not. (maturity >= 0)) return
        np = garch_default_paths
        if (present(paths)) np = paths
        sd = default_seed
        if (present(seed)) sd = seed
        if (np < 2 .or. np > garch_max_paths) return
        f = spot*exp((rate - dividend_yield)*maturity)
        df = exp(-rate*maturity)
        n = nint(maturity/garch_dt)
        if (n > 4095) return
        if (n == 0) then
            do j = 1, size(strike)
                if (side(j) == qf_call) out(j) = garch_q_result(df*max(f - strike(j), 0.0_dp), 0.0_dp, qf_ok)
                if (side(j) == qf_put) out(j) = garch_q_result(df*max(strike(j) - f, 0.0_dp), 0.0_dp, qf_ok)
            end do
            return
        end if
        allocate(x(np), hl(np))
        call simulate(m, n, np, sd, x, hl)
        s = f*exp(x)
        ms = sum(s)/np
        vs = sum((s - ms)**2)
        do j = 1, size(strike)
            if (side(j) /= qf_call .and. side(j) /= qf_put) cycle
            pay = max(side(j)*(s - strike(j)), 0.0_dp)
            mp = sum(pay)/np
            b = 0
            if (vs > 0) b = sum((pay - mp)*(s - ms))/vs
            pay = pay - b*(s - f)
            mp = sum(pay)/np
            out(j) = garch_q_result(df*mp, df*sqrt(sum((pay - mp)**2)/(np - 1)/np), qf_ok)
        end do
    end subroutine garch_q_price_strip

    ! VIX option present values at expiry maturity (0: spot VIX); out%future
    ! is the model VIX future.
    pure subroutine garch_q_vix_option_strip(side, m, strike, maturity, rate, out, paths, seed)
        integer, intent(in) :: side(:)
        type(garch_q_parameters), intent(in) :: m
        real(dp), intent(in) :: strike(:), maturity, rate
        type(garch_q_vix_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths
        integer(int64), intent(in), optional :: seed
        type(garch_vix_table) :: t
        real(dp), allocatable :: x(:), hl(:), v(:), pay(:)
        real(dp) :: df, fut, mp
        integer :: np, n, j
        integer(int64) :: sd

        out = garch_q_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (.not. garch_q_valid(m) .or. .not. (maturity >= 0)) return
        np = garch_default_paths
        if (present(paths)) np = paths
        sd = default_seed
        if (present(seed)) sd = seed
        if (np < 2 .or. np > garch_max_paths) return
        n = nint(maturity/garch_dt)
        if (n > 4095) return
        t = garch_q_vix_table(m)
        if (t%status /= qf_ok) return
        df = exp(-rate*maturity)
        if (n == 0) then
            fut = garch_q_vix(t, m%h1)
            do j = 1, size(strike)
                if (side(j) == qf_call .or. side(j) == qf_put) &
                    out(j) = garch_q_vix_result(df*max(side(j)*(fut - strike(j)), 0.0_dp), 0.0_dp, fut, qf_ok)
            end do
            return
        end if
        allocate(x(np), hl(np))
        call simulate(m, n, np, sd, x, hl)
        v = garch_q_vix(t, hl)
        fut = sum(v)/np
        do j = 1, size(strike)
            if (side(j) /= qf_call .and. side(j) /= qf_put) cycle
            pay = max(side(j)*(v - strike(j)), 0.0_dp)
            mp = sum(pay)/np
            out(j) = garch_q_vix_result(df*mp, df*sqrt(sum((pay - mp)**2)/(np - 1)/np), fut, qf_ok)
        end do
    end subroutine garch_q_vix_option_strip

    pure function garch_q_vix_future(m, maturity, paths, seed) result(out)
        type(garch_q_parameters), intent(in) :: m
        real(dp), intent(in) :: maturity
        integer, intent(in), optional :: paths
        integer(int64), intent(in), optional :: seed
        type(garch_q_vix_result) :: out
        type(garch_q_vix_result) :: o(1)

        call garch_q_vix_option_strip([qf_call], m, [0.0_dp], maturity, 0.0_dp, o, paths, seed)
        out = o(1)
        out%price = out%future
    end function garch_q_vix_future

    ! Monte Carlo diagnostics over n days: the means and standard errors of
    ! S_n/F (1 for a martingale), of -ln(S_n/F) (the log contract, whose
    ! mean over 21 days is VIX^2 tau/2e4), and of sum kappa(sqrt h_k), the
    ! log contract's conditional mean, without the return noise.
    pure subroutine garch_q_log_contract(m, n, paths, ratio, ratio_se, logc, logc_se, seed, kmean, kmean_se)
        type(garch_q_parameters), intent(in) :: m
        integer, intent(in) :: n, paths
        real(dp), intent(out) :: ratio, ratio_se, logc, logc_se
        integer(int64), intent(in), optional :: seed
        real(dp), intent(out), optional :: kmean, kmean_se
        real(dp), allocatable :: x(:), hl(:), e(:), ks(:)
        real(dp) :: km
        integer(int64) :: sd

        ratio = ieee_value(0.0_dp, ieee_quiet_nan)
        ratio_se = ratio
        logc = ratio
        logc_se = ratio
        if (present(kmean)) kmean = ratio
        if (present(kmean_se)) kmean_se = ratio
        if (paths < 2 .or. paths > garch_max_paths .or. n < 1 .or. n > 4095 .or. .not. garch_q_valid(m)) return
        allocate(x(paths), hl(paths), ks(paths))
        sd = default_seed
        if (present(seed)) sd = seed
        call simulate(m, n, paths, sd, x, hl, ks)
        km = sum(ks)/paths
        if (present(kmean)) kmean = km
        if (present(kmean_se)) kmean_se = sqrt(sum((ks - km)**2)/(paths - 1)/paths)
        e = exp(x)
        ratio = sum(e)/paths
        ratio_se = sqrt(sum((e - ratio)**2)/(paths - 1)/paths)
        logc = -sum(x)/paths
        logc_se = sqrt(sum((x + logc)**2)/(paths - 1)/paths)
    end subroutine garch_q_log_contract

    ! Normal Heston-Nandi European options by the semi-closed form.
    pure subroutine garch_hn_price_strip(side, spot, strike, maturity, rate, dividend_yield, m, out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(garch_q_parameters), intent(in) :: m
        type(garch_q_result), intent(out) :: out(:)
        real(dp) :: f, df, pr(size(strike)), er(size(strike))
        integer :: n, st(size(strike)), nev

        out = garch_q_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (m%kind /= garch_hn .or. m%nig_alpha > 0 .or. .not. garch_q_valid(m)) return
        if (.not. (spot > 0) .or. .not. (maturity > 0)) return
        n = max(1, nint(maturity/garch_dt))
        f = spot*exp((rate - dividend_yield)*maturity)
        df = exp(-rate*maturity)
        call lewis_strip(cf, side, f, df, strike, 1/sqrt(n*m%h1), 1.0e-10_dp, pr, er, st, nev)
        out%price = pr
        out%standard_error = 0
        out%status = st
    contains
        pure subroutine cf(u, phi, status)
            complex(dp), intent(in) :: u
            complex(dp), intent(out) :: phi
            integer, intent(out) :: status
            complex(dp) :: a, b, ph, c
            integer :: k

            ph = (0.0_dp, 1.0_dp)*u
            a = 0
            b = 0
            do k = 1, n
                c = m%alpha*b
                a = a + b*m%omega - 0.5_dp*log(1 - 2*c)
                b = -0.5_dp*ph + m%beta*b + c*m%asym**2 + (ph - 2*c*m%asym)**2/(2*(1 - 2*c))
            end do
            phi = exp(a + b*m%h1)
            status = qf_ok
            if (.not. (ieee_is_finite(real(phi)) .and. ieee_is_finite(aimag(phi)))) status = qf_invalid
        end subroutine cf
    end subroutine garch_hn_price_strip
end module qf_garch_options

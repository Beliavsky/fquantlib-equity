! Gatheral's double-mean-reverting (DMR) model (Gatheral 2008, "Consistent
! modeling of SPX and VIX options"):
!   dS/S = (r - q) dt + sqrt(v) dZ,
!   dv   = kappa1 (v' - v) dt + eta1 v^alpha dW1,
!   dv'  = kappa2 (theta - v') dt + eta2 v'^beta dW2,
! with d<Z, W1> = rho1 dt, d<Z, W2> = rho2 dt, d<W1, W2> = rho12 dt and
! alpha, beta in [1/2, 3/2]. v reverts fast to a level v' that itself
! reverts slowly to theta. alpha = beta = 1/2 is a double Heston-type
! square-root model; alpha = beta = 1 is double lognormal, Gatheral's choice
! for the upward VIX smile (with eta2 = 0 and v'0 = theta, the mean-reverting
! lognormal "GARCH diffusion" variance of Hull-White type); alpha up to 3/2
! makes the volatility of log v rise with v, as 3/2-type models do. Gatheral
! took [1/2, 1]; the wider range lets a fit choose the elasticity, which on
! VIX history is close to 1 from weekly changes (qf_cev_elasticity).
!
! VIX: the drifts are linear, so E_T[v_{T+s}] is linear in (v_T, v'_T) for
! any alpha and beta, and
!   VIX_T^2 = 1e4 (c0 + c1 v_T + c2 v'_T),
!   c1 = (1 - e^{-kappa1 tau})/(kappa1 tau),
!   c2 = (1/tau) int_0^tau kappa1 (e^{-kappa2 s} - e^{-kappa1 s})/(kappa1 - kappa2) ds,
!   c0 = theta (1 - c1 - c2).
! VIX futures and options need only the joint law of (v_T, v'_T), which
! comes from Monte Carlo to T. The control variate is VIX^2, whose mean is
! known exactly for the scheme.
!
! The scheme. Each variance moves by a lognormal step whose mean is the
! drift-implicit Euler mean and whose variance is the Euler variance:
!   m = (v + kappa1 v' dt)/(1 + kappa1 dt),  s^2 = ln(1 + eta1^2 v^(2 alpha) dt/m^2),
!   v_next = m exp(s e1 - s^2/2),  e1 = dW1/sqrt(dt),
! and the same for v'. Variances stay positive for every alpha and beta,
! and the discrete means follow a linear recursion exactly, so the controls
! have exact means.
!
! SPX: Monte Carlo conditioned on (W1, W2). With a = R^{-1} (rho1, rho2),
! R the correlation matrix of (W1, W2), and rho_e^2 = a . (rho1, rho2),
!   Z = a1 W1 + a2 W2 + sqrt(1 - rho_e^2) W',
! so each path gives a Black-Scholes price with forward F exp(I - rho_e^2 V/2)
! and total variance (1 - rho_e^2) V, I = sum sqrt(v_n)(a1 dW1 + a2 dW2) and
! V = sum v_n dt (left points: exp(I - rho_e^2 V/2) is then an exact discrete
! martingale). Antithetic pairs and regression on the conditional forward
! and on V (known means) reduce the variance; the forward control makes
! put-call parity exact. Philox random numbers with a fixed seed keep prices
! smooth in the parameters, and the SPX and VIX of the same maturity see the
! same variance paths.
module qf_dmr
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_mc_random, only: counter_pair
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: nt = 12                     ! Gauss-Legendre nodes per panel for c2
    integer, parameter, public :: dmr_default_paths = 32768, dmr_default_steps = 1000
    integer(int64), parameter :: domain = 7433_int64, default_seed = 20251217_int64

    type, public :: dmr_parameters
        real(dp) :: v0, vp0, kappa1, kappa2, theta, eta1, eta2, alpha, beta, rho1, rho2, rho12
    end type dmr_parameters

    type, public :: dmr_result
        real(dp) :: price, standard_error
        integer :: status
    end type dmr_result

    ! price: option present value; future: model VIX future; expected_square:
    ! E[VIX^2] for the scheme (exact); standard_error: of price (of future for
    ! dmr_vix_future).
    type, public :: dmr_vix_result
        real(dp) :: price, future, expected_square, standard_error
        integer :: status
    end type dmr_vix_result

    public :: dmr_valid, dmr_forward_variance, dmr_vix_coefficients, dmr_vix_future, dmr_vix_option_strip, &
        dmr_price_strip
contains
    pure elemental logical function dmr_valid(m)
        type(dmr_parameters), intent(in) :: m
        real(dp) :: det

        dmr_valid = all(ieee_is_finite([m%v0, m%vp0, m%kappa1, m%kappa2, m%theta, m%eta1, m%eta2, m%alpha, m%beta, &
            m%rho1, m%rho2, m%rho12]))
        if (.not. dmr_valid) return
        det = 1 - m%rho12**2 - m%rho1**2 - m%rho2**2 + 2*m%rho12*m%rho1*m%rho2
        dmr_valid = m%v0 > 0 .and. m%vp0 > 0 .and. m%theta > 0 .and. m%kappa1 > 1.0e-6_dp .and. &
            m%kappa1 < 1.0e4_dp .and. m%kappa2 > 1.0e-6_dp .and. m%kappa2 < 1.0e4_dp .and. m%eta1 >= 0 .and. &
            m%eta1 < 100 .and. m%eta2 >= 0 .and. m%eta2 < 100 .and. m%alpha >= 0.5_dp .and. m%alpha <= 1.5_dp &
            .and. m%beta >= 0.5_dp .and. m%beta <= 1.5_dp .and. abs(m%rho1) <= 1 .and. abs(m%rho2) <= 1 .and. &
            abs(m%rho12) < 1 .and. det >= -1.0e-12_dp
    end function dmr_valid

    ! E[v_t] in continuous time.
    pure elemental real(dp) function dmr_forward_variance(m, t)
        type(dmr_parameters), intent(in) :: m
        real(dp), intent(in) :: t

        dmr_forward_variance = m%theta + (m%v0 - m%theta)*exp(-m%kappa1*t) + &
            (m%vp0 - m%theta)*m%kappa1*exp(-m%kappa2*t)*phi1(m%kappa1 - m%kappa2, t)
    end function dmr_forward_variance

    ! VIX_T^2 = 1e4 (c0 + c1 v_T + c2 v'_T) for the window tau.
    pure subroutine dmr_vix_coefficients(m, tau, c0, c1, c2)
        type(dmr_parameters), intent(in) :: m
        real(dp), intent(in) :: tau
        real(dp), intent(out) :: c0, c1, c2
        real(dp) :: x(nt), w(nt), lo, hi, s
        integer :: panels, p, i

        c1 = phi1(m%kappa1, tau)/tau
        call gauss_legendre(x, w)
        panels = max(1, ceiling(max(m%kappa1, m%kappa2)*tau/2))
        c2 = 0
        do p = 1, panels
            lo = tau*real(p - 1, dp)/panels
            hi = tau*real(p, dp)/panels
            do i = 1, nt
                s = 0.5_dp*(lo + hi) + 0.5_dp*(hi - lo)*x(i)
                c2 = c2 + 0.5_dp*(hi - lo)*w(i)*m%kappa1*exp(-m%kappa2*s)*phi1(m%kappa1 - m%kappa2, s)
            end do
        end do
        c2 = c2/tau
        c0 = m%theta*max(1 - c1 - c2, 0.0_dp)
    end subroutine dmr_vix_coefficients

    pure function dmr_vix_future(model, maturity, horizon, paths, steps_per_year, seed) result(out)
        type(dmr_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        type(dmr_vix_result) :: out
        type(dmr_vix_result) :: o(1)

        call dmr_vix_option_strip([qf_call], model, [1.0e-300_dp], maturity, 0.0_dp, o, horizon, paths, &
            steps_per_year, seed, future_error=out%standard_error)
        out%price = o(1)%future
        out%future = o(1)%future
        out%expected_square = o(1)%expected_square
        out%status = o(1)%status
    end function dmr_vix_future

    ! VIX option present values. One simulation serves all strikes; every
    ! entry of out carries the model future and E[VIX^2].
    pure subroutine dmr_vix_option_strip(side, model, strike, maturity, rate, out, horizon, paths, &
            steps_per_year, seed, future_error)
        integer, intent(in) :: side(:)
        type(dmr_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(dmr_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), intent(out), optional :: future_error
        real(dp), allocatable :: vx(:,:), ctl(:)
        real(dp) :: tau, c0, c1, c2, dt, ev, evp, e2, df, a(2), vt(2), vpt(2), ii(2), vv(2), fut, se
        integer :: npairs, n, jj, l, sps
        integer(int64) :: sd

        out = dmr_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (present(future_error)) future_error = ieee_value(0.0_dp, ieee_quiet_nan)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. dmr_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. (tau > 0)) return
        call mc_settings(paths, steps_per_year, seed, npairs, sps, sd)
        if (npairs < 1 .or. sps < 1) return
        n = max(8, ceiling(maturity*sps))
        dt = maturity/n
        call dmr_vix_coefficients(model, tau, c0, c1, c2)
        call discrete_means(model, n, dt, ev, evp)
        e2 = 1.0e4_dp*(c0 + c1*ev + c2*evp)
        a = 0
        allocate(vx(2, npairs), ctl(npairs))
        do jj = 1, npairs
            call simulate(model, jj, n, dt, sd, a, vt, vpt, ii, vv)
            vx(:, jj) = 1.0e4_dp*(c0 + c1*vt + c2*vpt)          ! VIX^2 of the two antithetic paths
            ctl(jj) = 0.5_dp*sum(vx(:, jj)) - e2
            vx(:, jj) = sqrt(max(vx(:, jj), 0.0_dp))
        end do
        call controlled_mean(0.5_dp*(vx(1,:) + vx(2,:)), ctl, fut, se)
        if (present(future_error)) future_error = se
        df = exp(-rate*maturity)
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            call controlled_mean(0.5_dp*(max(side(l)*(vx(1,:) - strike(l)), 0.0_dp) + &
                max(side(l)*(vx(2,:) - strike(l)), 0.0_dp)), ctl, out(l)%price, out(l)%standard_error)
            out(l)%price = df*out(l)%price
            out(l)%standard_error = df*out(l)%standard_error
            out(l)%future = fut
            out(l)%expected_square = e2
            out(l)%status = qf_ok
        end do
    end subroutine dmr_vix_option_strip

    ! SPX options by conditional Monte Carlo; arguments as bergomi2f_price_strip.
    pure subroutine dmr_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, paths, &
            steps_per_year, seed)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(dmr_parameters), intent(in) :: model
        type(dmr_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: fwd(:), var(:), pay2(:), ctl(:,:)
        real(dp) :: dt, a(2), re2, det, ev, evp, fwd0, df, mx(2), cxx(2,2), cxy(2), coef(2), my, mean, ssq, pay, &
            f, s1, s2, vt(2), vpt(2), ii(2), vv(2), evar
        integer :: npairs, n, jj, l, k, sps, side_
        integer(int64) :: sd

        out = dmr_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. dmr_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        call mc_settings(paths, steps_per_year, seed, npairs, sps, sd)
        if (npairs < 1 .or. sps < 1) return
        det = 1 - model%rho12**2
        a(1) = (model%rho1 - model%rho12*model%rho2)/det
        a(2) = (model%rho2 - model%rho12*model%rho1)/det
        re2 = min(max(a(1)*model%rho1 + a(2)*model%rho2, 0.0_dp), 1.0_dp)
        n = max(8, ceiling(maturity*sps))
        dt = maturity/n
        call discrete_means(model, n, dt, ev, evp, evar)
        allocate(fwd(2*npairs), var(2*npairs))
        do jj = 1, npairs
            call simulate(model, jj, n, dt, sd, a, vt, vpt, ii, vv)
            do k = 1, 2
                fwd(2*jj-2+k) = exp(ii(k) - 0.5_dp*re2*vv(k))
                var(2*jj-2+k) = vv(k)
            end do
        end do
        fwd0 = spot*exp((rate - dividend_yield)*maturity)
        fwd = fwd*fwd0
        df = exp(-rate*maturity)
        allocate(pay2(npairs), ctl(2, npairs))
        do jj = 1, npairs
            ctl(1, jj) = 0.5_dp*(fwd(2*jj-1) + fwd(2*jj)) - fwd0
            ctl(2, jj) = 0.5_dp*(var(2*jj-1) + var(2*jj)) - evar
        end do
        mx = sum(ctl, dim=2)/npairs
        cxx(1,1) = sum((ctl(1,:) - mx(1))**2)
        cxx(2,2) = sum((ctl(2,:) - mx(2))**2)
        cxx(1,2) = sum((ctl(1,:) - mx(1))*(ctl(2,:) - mx(2)))
        cxx(2,1) = cxx(1,2)
        det = cxx(1,1)*cxx(2,2) - cxx(1,2)**2
        do l = 1, size(out)
            side_ = side(l)
            if ((side_ /= qf_call .and. side_ /= qf_put) .or. .not. (strike(l) > 0)) cycle
            do jj = 1, npairs
                k = 2*jj - 1
                s1 = black(side_, fwd(k), strike(l), (1 - re2)*var(k))
                s2 = black(side_, fwd(k+1), strike(l), (1 - re2)*var(k+1))
                pay2(jj) = 0.5_dp*(s1 + s2)
            end do
            my = sum(pay2)/npairs
            coef = 0
            if (npairs > 2 .and. det > 1.0e-14_dp*cxx(1,1)*cxx(2,2) .and. det > 0) then
                cxy(1) = sum((ctl(1,:) - mx(1))*(pay2 - my))
                cxy(2) = sum((ctl(2,:) - mx(2))*(pay2 - my))
                coef(1) = (cxx(2,2)*cxy(1) - cxx(1,2)*cxy(2))/det
                coef(2) = (cxx(1,1)*cxy(2) - cxx(1,2)*cxy(1))/det
            else if (npairs > 2 .and. cxx(1,1) > 0) then
                coef(1) = sum((ctl(1,:) - mx(1))*(pay2 - my))/cxx(1,1)
            end if
            mean = 0
            ssq = 0
            do jj = 1, npairs
                pay = pay2(jj) - coef(1)*ctl(1,jj) - coef(2)*ctl(2,jj)
                f = pay - mean
                mean = mean + f/jj
                ssq = ssq + f*(pay - mean)
            end do
            out(l)%price = df*mean
            out(l)%standard_error = df*sqrt(ssq/max(npairs - 3, 1)/npairs)
            out(l)%status = qf_ok
        end do
    end subroutine dmr_price_strip

    pure subroutine mc_settings(paths, steps_per_year, seed, npairs, sps, sd)
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        integer, intent(out) :: npairs, sps
        integer(int64), intent(out) :: sd

        npairs = dmr_default_paths/2
        if (present(paths)) npairs = paths/2
        sps = dmr_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = default_seed
        if (present(seed)) sd = seed
    end subroutine mc_settings

    ! Means of the scheme: E[v_n], E[v'_n] follow the drift-implicit recursion
    ! exactly. ev, evp at step n; evar = sum_{i<n} E[v_i] dt.
    pure subroutine discrete_means(m, n, dt, ev, evp, evar)
        type(dmr_parameters), intent(in) :: m
        integer, intent(in) :: n
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: ev, evp
        real(dp), intent(out), optional :: evar
        real(dp) :: acc
        integer :: i

        ev = m%v0
        evp = m%vp0
        acc = 0
        do i = 1, n
            acc = acc + ev*dt
            ev = (ev + m%kappa1*evp*dt)/(1 + m%kappa1*dt)
            evp = (evp + m%kappa2*m%theta*dt)/(1 + m%kappa2*dt)
        end do
        if (present(evar)) evar = acc
    end subroutine discrete_means

    ! One antithetic pair of paths to step n: terminal variances, the spot
    ! integral I along a = (a1, a2) and V = sum v dt.
    pure subroutine simulate(m, jj, n, dt, sd, a, vt, vpt, ii, vv)
        type(dmr_parameters), intent(in) :: m
        integer, intent(in) :: jj, n
        real(dp), intent(in) :: dt, a(2)
        integer(int64), intent(in) :: sd
        real(dp), intent(out) :: vt(2), vpt(2), ii(2), vv(2)
        real(dp) :: z1, z2, e1, e2, sq, rdt, sgn, v, vp
        integer :: i, k

        sq = sqrt(1 - m%rho12**2)
        rdt = sqrt(dt)
        vt = m%v0
        vpt = m%vp0
        ii = 0
        vv = 0
        do i = 0, n - 1
            call counter_pair(int(jj - 1, int64)*n + i, domain, sd, z1, z2)
            do k = 1, 2
                sgn = merge(1.0_dp, -1.0_dp, k == 1)
                e1 = sgn*z1
                e2 = sgn*(m%rho12*z1 + sq*z2)
                v = vt(k)
                vp = vpt(k)
                ii(k) = ii(k) + sqrt(v)*rdt*(a(1)*e1 + a(2)*e2)
                vv(k) = vv(k) + v*dt
                vt(k) = lognormal_step((v + m%kappa1*vp*dt)/(1 + m%kappa1*dt), m%eta1**2*v**(2*m%alpha)*dt, e1)
                vpt(k) = lognormal_step((vp + m%kappa2*m%theta*dt)/(1 + m%kappa2*dt), &
                    m%eta2**2*vp**(2*m%beta)*dt, e2)
            end do
        end do
    end subroutine simulate

    ! A lognormal draw with mean mu and variance var, driven by the normal e.
    pure real(dp) function lognormal_step(mu, var, e)
        real(dp), intent(in) :: mu, var, e
        real(dp) :: x, s2

        x = var/(mu*mu)
        if (x < 1.0e-8_dp) then
            s2 = x*(1 - 0.5_dp*x)
        else
            s2 = log(1 + x)
        end if
        lognormal_step = mu*exp(sqrt(s2)*e - 0.5_dp*s2)
    end function lognormal_step

    ! Mean of y with the control x (mean zero) by regression, and its standard error.
    pure subroutine controlled_mean(y, x, mean, se)
        real(dp), intent(in) :: y(:), x(:)
        real(dp), intent(out) :: mean, se
        real(dp) :: mx, my, sxx, sxy, coef, pay, f, ssq
        integer :: n, j

        n = size(y)
        mx = sum(x)/n
        my = sum(y)/n
        sxx = sum((x - mx)**2)
        sxy = sum((x - mx)*(y - my))
        coef = 0
        if (n > 2 .and. sxx > 0) coef = sxy/sxx
        mean = 0
        ssq = 0
        do j = 1, n
            pay = y(j) - coef*x(j)
            f = pay - mean
            mean = mean + f/j
            ssq = ssq + f*(pay - mean)
        end do
        se = sqrt(ssq/max(n - 2, 1)/n)
    end subroutine controlled_mean

    ! (1 - e^{-k t})/k for any sign of k, accurate for small k t.
    pure elemental real(dp) function phi1(k, t)
        real(dp), intent(in) :: k, t

        if (abs(k*t) < 1.0e-6_dp) then
            phi1 = t*(1 - 0.5_dp*k*t)
        else
            phi1 = -expm1_(-k*t)/k
        end if
    end function phi1

    pure elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            expm1_ = x*(1 + x*(0.5_dp + x/6))
        else
            expm1_ = exp(x) - 1
        end if
    end function expm1_

    ! Undiscounted Black price on forward fw with total variance v.
    pure real(dp) function black(side, fw, k, v)
        integer, intent(in) :: side
        real(dp), intent(in) :: fw, k, v
        real(dp) :: sv, d1

        if (v <= 1.0e-300_dp) then
            black = max(side*(fw - k), 0.0_dp)
            return
        end if
        sv = sqrt(v)
        d1 = (log(fw/k) + 0.5_dp*v)/sv
        black = side*(fw*0.5_dp*erfc(-side*d1/sqrt(2.0_dp)) - k*0.5_dp*erfc(-side*(d1 - sv)/sqrt(2.0_dp)))
    end function black

    ! Gauss-Legendre nodes and weights on [-1, 1] (Newton on P_n).
    pure subroutine gauss_legendre(x, w)
        real(dp), intent(out) :: x(:), w(:)
        real(dp) :: z, p0, p1, p2, dp1
        integer :: n, i, j, it

        n = size(x)
        do i = 1, n
            z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
            do it = 1, 100
                p0 = 1
                p1 = z
                do j = 2, n
                    p2 = ((2*j - 1)*z*p1 - (j - 1)*p0)/j
                    p0 = p1
                    p1 = p2
                end do
                dp1 = n*(z*p1 - p0)/(z*z - 1)
                if (abs(p1/dp1) < 1.0e-16_dp) exit
                z = z - p1/dp1
            end do
            x(i) = -z
            w(i) = 2/((1 - z*z)*dp1*dp1)
        end do
    end subroutine gauss_legendre
end module qf_dmr

! The Cont-Kokholm model (Cont and Kokholm 2013, "A consistent pricing model
! for index options and volatility derivatives"): forward variances driven by
! a Levy process, and an index that is a Levy process run at the clock those
! forward variances set.
!
! Forward variance. V^T_t is the forward variance of the 30-day window
! [T, T + tau] (tau = 30/365) seen at t <= T, a positive martingale:
!   V^T_t = V^T_0 exp(A^T_t - Phi_{T}(1) + Phi_{T-t}(1)),
!   A^T_t = int_0^t e^{-k (T - s)} dZ_s,
!   Z_t = sigma_z W_t + sum of jumps, jumps at rate lambda_j, exponential
!         with mean eta_j (eta_j < 1),
!   Phi_T(w) = ln E[e^{w A^T_T}]
!            = sigma_z^2 w^2 (1 - e^{-2kT})/(4k)
!              + (lambda_j/k) [ln(1 - eta_j w e^{-kT}) - ln(1 - eta_j w)].
! A shock moves near windows by its full size and far ones by e^{-k(T - t)}
! of it (the Samuelson effect); upward jumps give the upward VIX skew. The
! initial curve: V^T_0 = (1/tau) int_T^{T+tau} xi0(u) du, xi0(u) = xi_inf +
! (xi0 - xi_inf) e^{-xi_kappa u}.
!
! VIX. VIX_T^2 = 1e4 V^T_T, so VIX_T = K0 e^{A/2}, A = A^T_T, with K0 =
! 100 sqrt(V^T_0) e^{-Phi_T(1)/2}: the future is K0 e^{Phi_T(1/2)} in closed
! form and options come from the COS method on the characteristic function
! exp(Phi_T(iu/2)) of A/2. E[VIX^2] = 1e4 V^T_0.
!
! Index. Time runs in 30-day periods [j tau, (j+1) tau) from 0 (the last one
! cut at the option maturity). On period j the index is an exponential Levy
! process run at the clock V_j = V^{j tau}_{j tau}, the forward variance of
! that period fixed at its start:
!   d ln S = sigma_l sqrt(V_j) dB + Merton jumps at rate lambda_s V_j with
!            N(mu_s, delta_s^2) log sizes, compensated,
!   B = rho W + sqrt(1 - rho^2) W',
! with sigma_l^2 = 1 - 2 lambda_s (e^{mu_s + delta_s^2/2} - 1 - mu_s), so that
! one unit of clock carries one unit of log-contract variance: the 30-day
! log contract at a period start is V_j, the model's VIX^2/1e4, and the index
! and VIX agree there. (A VIX expiry between period starts sees its own
! window V^T, which the index periods only approximate.) Jump intensity
! scales with variance, and rho is the correlation of the index's Brownian
! part with the variance driver's.
!
! SPX by Monte Carlo over the variance driver, exact in law: per period, the
! Brownian increment of W and its weighted integral to the next period start
! are drawn jointly, and the variance jumps with their times. Conditional on
! the path, with C = sum V_j dt_j and I = sum rho sigma_l sqrt(V_j) dW_j, the
! log return is Gaussian given the number n of index jumps, so the price is
! a Poisson series of Black-Scholes prices:
!   forward F exp(I - rho^2 sigma_l^2 C/2 + n(mu_s + delta_s^2/2) - lambda_s C k_j),
!   variance (1 - rho^2) sigma_l^2 C + n delta_s^2, weight Poisson(lambda_s C).
! Variance jumps are drawn at a fixed reference intensity and reweighted by
! the likelihood ratio, so prices are smooth in lambda_j as well; the
! Philox random numbers are fixed. Antithetic pairs (Gaussian signs) and
! regression on the likelihood ratio, the clock and the conditional forward
! (all with known means) reduce the variance; put-call parity is exact.
module qf_cont_kokholm
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_mc_random, only: counter_pair
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: ncos = 512, max_jumps = 40
    integer, parameter, public :: ck_default_paths = 32768
    integer(int64), parameter :: domain = 7451_int64, default_seed = 20251218_int64

    type, public :: ck_parameters
        real(dp) :: xi0, xi_inf, xi_kappa          ! initial forward-variance curve
        real(dp) :: sigma_z, k, lambda_j, eta_j    ! variance driver and its decay
        real(dp) :: rho                            ! index-variance Brownian correlation
        real(dp) :: lambda_s, mu_s, delta_s        ! index jumps per unit clock
    end type ck_parameters

    type, public :: ck_result
        real(dp) :: price, standard_error
        integer :: status
    end type ck_result

    type, public :: ck_vix_result
        real(dp) :: price, future, expected_square
        integer :: status
    end type ck_vix_result

    public :: ck_valid, ck_forward_variance, ck_index_sigma2, ck_log_mgf, ck_vix_future, ck_vix_option_strip, &
        ck_price_strip
contains
    pure elemental logical function ck_valid(m)
        type(ck_parameters), intent(in) :: m

        ck_valid = all(ieee_is_finite([m%xi0, m%xi_inf, m%xi_kappa, m%sigma_z, m%k, m%lambda_j, m%eta_j, m%rho, &
            m%lambda_s, m%mu_s, m%delta_s]))
        if (.not. ck_valid) return
        ck_valid = m%xi0 > 0 .and. m%xi_inf > 0 .and. m%xi_kappa >= 0 .and. m%sigma_z >= 0 .and. m%sigma_z < 50 &
            .and. m%k > 1.0e-4_dp .and. m%k < 1.0e4_dp .and. m%lambda_j >= 0 .and. m%lambda_j < 1.0e4_dp .and. &
            m%eta_j >= 0 .and. m%eta_j < 0.99_dp .and. abs(m%rho) <= 1 .and. m%lambda_s >= 0 .and. &
            m%lambda_s < 1.0e5_dp .and. abs(m%mu_s) < 2 .and. m%delta_s >= 0 .and. m%delta_s < 2
        if (ck_valid) ck_valid = ck_index_sigma2(m) >= 0
    end function ck_valid

    ! sigma_l^2: the index's Brownian variance per unit clock.
    pure elemental real(dp) function ck_index_sigma2(m)
        type(ck_parameters), intent(in) :: m

        ck_index_sigma2 = 1 - 2*m%lambda_s*(expm1_(m%mu_s + 0.5_dp*m%delta_s**2) - m%mu_s)
    end function ck_index_sigma2

    ! V^T_0: the initial forward variance of the window [T, T + tau].
    pure elemental real(dp) function ck_forward_variance(m, t, horizon)
        type(ck_parameters), intent(in) :: m
        real(dp), intent(in) :: t
        real(dp), intent(in), optional :: horizon
        real(dp) :: tau

        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        ck_forward_variance = m%xi_inf + (m%xi0 - m%xi_inf)*exp(-m%xi_kappa*t)*phi1(m%xi_kappa, tau)/tau
    end function ck_forward_variance

    ! Phi_T(w) = ln E[exp(w A^T_T)] for complex w with Re(eta_j w) < 1.
    pure elemental complex(dp) function ck_log_mgf(m, t, w)
        type(ck_parameters), intent(in) :: m
        real(dp), intent(in) :: t
        complex(dp), intent(in) :: w
        complex(dp) :: c

        c = m%eta_j*w
        ck_log_mgf = 0.5_dp*m%sigma_z**2*w*w*phi1(2*m%k, t)
        if (m%lambda_j > 0) ck_log_mgf = ck_log_mgf + m%lambda_j/m%k*(log(1 - c*exp(-m%k*t)) - log(1 - c))
    end function ck_log_mgf

    pure function ck_vix_future(model, maturity) result(out)
        type(ck_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        type(ck_vix_result) :: out
        type(ck_vix_result) :: o(1)

        call ck_vix_option_strip([qf_call], model, [1.0e-300_dp], maturity, 0.0_dp, o)
        out = o(1)
        out%price = out%future
    end function ck_vix_future

    ! VIX options by COS on y = A/2: put = K E[(1 - e^{y + d})^+], d = ln(K0/K);
    ! calls by parity on the closed-form future.
    pure subroutine ck_vix_option_strip(side, model, strike, maturity, rate, out)
        integer, intent(in) :: side(:)
        type(ck_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(ck_vix_result), intent(out) :: out(:)
        complex(dp) :: cf(0:ncos-1)
        real(dp) :: v0, k0, fut, c1, c2, c4, a, b, put, df, t
        integer :: l, j

        out = ck_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. ck_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        t = maturity
        v0 = ck_forward_variance(model, t)
        k0 = 100*sqrt(v0)*exp(-0.5_dp*real(ck_log_mgf(model, t, (1.0_dp, 0.0_dp))))
        fut = k0*exp(real(ck_log_mgf(model, t, (0.5_dp, 0.0_dp))))
        ! Cumulants of y = A/2.
        c1 = 0.5_dp*model%lambda_j*model%eta_j*phi1(model%k, t)
        c2 = 0.25_dp*(model%sigma_z**2 + 2*model%lambda_j*model%eta_j**2)*phi1(2*model%k, t)
        c4 = 24*model%lambda_j*model%eta_j**4*phi1(4*model%k, t)/16
        df = exp(-rate*t)
        if (c2 > 1.0e-14_dp) then
            a = c1 - 12*sqrt(c2 + sqrt(c4))
            b = c1 + 12*sqrt(c2 + sqrt(c4))
            do j = 0, ncos - 1
                cf(j) = exp(ck_log_mgf(model, t, cmplx(0.0_dp, 0.5_dp*j*pi/(b - a), dp)))
            end do
        end if
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            if (c2 > 1.0e-14_dp) then
                put = strike(l)*cos_put(cf, a, b, log(k0/strike(l)))
            else
                put = max(strike(l) - fut, 0.0_dp)
            end if
            if (side(l) == qf_call) then
                out(l)%price = df*(put + fut - strike(l))
            else
                out(l)%price = df*put
            end if
            out(l)%future = fut
            out(l)%expected_square = 1.0e4_dp*v0
            out(l)%status = qf_ok
        end do
    end subroutine ck_vix_option_strip

    ! E[(1 - e^{y + d})^+] by COS on [a, b], cf(j) the characteristic function
    ! of y at u_j = j pi/(b - a).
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

    ! SPX options by Monte Carlo over the variance driver with a Poisson series
    ! of Black-Scholes prices per path. reference_intensity is the rate at
    ! which variance jumps are drawn (default lambda_j); the likelihood ratio
    ! corrects to lambda_j.
    pure subroutine ck_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, paths, seed, &
            reference_intensity)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(ck_parameters), intent(in) :: model
        type(ck_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths
        integer(int64), intent(in), optional :: seed
        real(dp), intent(in), optional :: reference_intensity
        real(dp), allocatable :: v0(:), psi(:), dt(:), clock(:,:), shift(:,:), wt(:), ctl(:,:), pay(:)
        real(dp) :: tau, lref, s2l, kj, ec, fwd0, df, decay, cov, var, cg, sg, z1, z2, za, zb, u, a, aa(2), &
            vj, dw, g, jumps, ratio, c, ii(2), cc(2), lam_pois
        integer :: npairs, nper, p, j, n, nj, l, k
        integer(int64) :: sd, base

        out = ck_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. ck_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        npairs = ck_default_paths/2
        if (present(paths)) npairs = paths/2
        sd = default_seed
        if (present(seed)) sd = seed
        lref = model%lambda_j
        if (present(reference_intensity)) lref = reference_intensity
        if (npairs < 1 .or. .not. (lref >= 0) .or. (lref == 0 .and. model%lambda_j > 0)) return
        tau = vix_term_30d
        nper = max(1, ceiling(maturity/tau - 1.0e-12_dp))
        allocate(v0(0:nper-1), psi(0:nper-1), dt(0:nper-1))
        do j = 0, nper - 1
            v0(j) = ck_forward_variance(model, j*tau)
            psi(j) = real(ck_log_mgf(model, j*tau, (1.0_dp, 0.0_dp)))
            dt(j) = min(tau, maturity - j*tau)
        end do
        ec = sum(v0*dt)
        s2l = ck_index_sigma2(model)
        kj = expm1_(model%mu_s + 0.5_dp*model%delta_s**2)
        ! Joint law over a full period of (dW, int e^{-k(end - s)} dW).
        decay = exp(-model%k*tau)
        cov = phi1(model%k, tau)
        var = phi1(2*model%k, tau)
        cg = cov/sqrt(tau)
        sg = sqrt(max(var - cg*cg, 0.0_dp))
        allocate(clock(2, npairs), shift(2, npairs), wt(npairs))
        do p = 1, npairs
            a = 0              ! A at the next period start, without its Brownian part
            aa = 0             ! the Brownian parts, per antithetic path
            ii = 0
            cc = 0
            wt(p) = 1
            do j = 0, nper - 1
                base = (int(p - 1, int64)*nper + j)*(max_jumps + 2)
                call counter_pair(base, domain, sd, z1, z2)
                do k = 1, 2
                    if (j == 0) then
                        vj = v0(0)
                    else
                        vj = v0(j)*exp(a + aa(k) - psi(j))
                    end if
                    dw = merge(1.0_dp, -1.0_dp, k == 1)*sqrt(dt(j))*z1
                    cc(k) = cc(k) + vj*dt(j)
                    ii(k) = ii(k) + model%rho*sqrt(s2l*vj)*dw
                end do
                if (j == nper - 1) exit
                ! Advance A to the next period start: decay, Brownian part, jumps.
                do k = 1, 2
                    g = merge(1.0_dp, -1.0_dp, k == 1)*model%sigma_z*(cg*z1 + sg*z2)
                    aa(k) = decay*aa(k) + g
                end do
                jumps = 0
                nj = 0
                if (lref > 0) then
                    call counter_pair(base + 1, domain, sd, za, zb)
                    u = 0.5_dp*erfc(-za/sqrt(2.0_dp))
                    nj = poisson_inverse(lref*tau, u)
                    do n = 1, nj
                        call counter_pair(base + 1 + n, domain, sd, za, zb)
                        ! time to the period end, uniform; size eta_j times Exp(1)
                        jumps = jumps + model%eta_j*(-log(0.5_dp*erfc(-zb/sqrt(2.0_dp))))* &
                            exp(-model%k*tau*0.5_dp*erfc(-za/sqrt(2.0_dp)))
                    end do
                    ratio = model%lambda_j/lref
                    wt(p) = wt(p)*ratio**nj*exp(-(model%lambda_j - lref)*tau)
                end if
                a = decay*a + jumps
            end do
            clock(:, p) = cc
            shift(:, p) = ii - 0.5_dp*model%rho**2*s2l*cc
        end do
        fwd0 = spot*exp((rate - dividend_yield)*maturity)
        df = exp(-rate*maturity)
        ! Controls, per pair: likelihood ratio, clock and conditional forward.
        allocate(ctl(3, npairs), pay(npairs))
        ctl(1, :) = wt - 1
        ctl(2, :) = wt*0.5_dp*(clock(1, :) + clock(2, :)) - ec
        ctl(3, :) = wt*0.5_dp*(exp(shift(1, :)) + exp(shift(2, :))) - 1
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            do p = 1, npairs
                c = 0
                do k = 1, 2
                    lam_pois = model%lambda_s*clock(k, p)
                    c = c + merton(side(l), fwd0*exp(shift(k, p) - lam_pois*kj), strike(l), &
                        (1 - model%rho**2)*s2l*clock(k, p), lam_pois, model%mu_s + 0.5_dp*model%delta_s**2, &
                        model%delta_s**2)
                end do
                pay(p) = wt(p)*0.5_dp*c
            end do
            call regress(pay, ctl, out(l)%price, out(l)%standard_error)
            out(l)%price = df*out(l)%price
            out(l)%standard_error = df*out(l)%standard_error
            out(l)%status = qf_ok
        end do
    end subroutine ck_price_strip

    ! sum_n Poisson(n; lam) Black(side, f e^{n g}, k, v + n h).
    pure real(dp) function merton(side, f, k, v, lam, g, h) result(total)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, v, lam, g, h
        real(dp) :: pw, cum
        integer :: n

        pw = exp(-lam)
        cum = pw
        total = pw*black(side, f, k, v)
        do n = 1, 400
            if (1 - cum < 1.0e-14_dp .or. lam <= 0) exit
            pw = pw*lam/n
            cum = cum + pw
            total = total + pw*black(side, f*exp(n*g), k, v + n*h)
        end do
    end function merton

    ! Inverse of the Poisson distribution function, capped at max_jumps.
    pure integer function poisson_inverse(lam, u) result(n)
        real(dp), intent(in) :: lam, u
        real(dp) :: pw, cum

        pw = exp(-lam)
        cum = pw
        n = 0
        do while (cum < u .and. n < max_jumps)
            n = n + 1
            pw = pw*lam/n
            cum = cum + pw
        end do
    end function poisson_inverse

    ! Mean of y with controls x (known mean zero) by least squares; controls
    ! without variance are dropped. Standard error of the controlled mean.
    pure subroutine regress(y, x, mean, se)
        real(dp), intent(in) :: y(:), x(:,:)
        real(dp), intent(out) :: mean, se
        real(dp) :: mx(size(x, 1)), my, s(size(x, 1), size(x, 1)), r(size(x, 1)), coef(size(x, 1)), f, pay, ssq
        logical :: use(size(x, 1))
        integer :: n, nc, i, j

        n = size(y)
        nc = size(x, 1)
        my = sum(y)/n
        mx = sum(x, dim=2)/n
        do i = 1, nc
            do j = 1, nc
                s(i, j) = sum((x(i, :) - mx(i))*(x(j, :) - mx(j)))
            end do
            r(i) = sum((x(i, :) - mx(i))*(y - my))
        end do
        use = [(s(i, i) > 1.0e-28_dp*max(1.0_dp, maxval([(s(j, j), j = 1, nc)])), i = 1, nc)]
        do i = 1, nc
            if (use(i)) cycle
            s(i, :) = 0
            s(:, i) = 0
            s(i, i) = 1
            r(i) = 0
        end do
        coef = 0
        if (n > nc + 1) call solve_spd(s, r, coef)
        mean = 0
        ssq = 0
        do i = 1, n
            pay = y(i) - dot_product(coef, x(:, i))
            f = pay - mean
            mean = mean + f/i
            ssq = ssq + f*(pay - mean)
        end do
        se = sqrt(ssq/max(n - nc - 1, 1)/n)
    end subroutine regress

    ! Least-squares solve of s x = r for symmetric positive semidefinite s by
    ! Cholesky: a column (nearly) dependent on the earlier ones is dropped
    ! (its coefficient is 0), as when two controls coincide.
    pure subroutine solve_spd(s, r, x)
        real(dp), intent(in) :: s(:,:), r(:)
        real(dp), intent(out) :: x(:)
        real(dp) :: l(size(r), size(r)), y(size(r)), d
        logical :: dropped(size(r))
        integer :: n, i, j

        n = size(r)
        x = 0
        l = 0
        dropped = .false.
        do j = 1, n
            d = s(j, j) - sum(l(j, :j-1)**2)
            if (.not. (d > 1.0e-10_dp*s(j, j)) .or. .not. (s(j, j) > 0)) then
                dropped(j) = .true.
                l(j, j) = 1
                cycle
            end if
            l(j, j) = sqrt(d)
            do i = j + 1, n
                l(i, j) = (s(i, j) - sum(l(i, :j-1)*l(j, :j-1)))/l(j, j)
            end do
        end do
        do i = 1, n
            if (dropped(i)) then
                y(i) = 0
            else
                y(i) = (r(i) - sum(l(i, :i-1)*y(:i-1)))/l(i, i)
            end if
        end do
        do i = n, 1, -1
            if (dropped(i)) cycle
            x(i) = (y(i) - sum(l(i+1:, i)*x(i+1:)))/l(i, i)
        end do
    end subroutine solve_spd

    ! (1 - e^{-k t})/k, accurate for small k t.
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
end module qf_cont_kokholm

! The two-factor Bergomi model (Bergomi 2005, 2008): forward variances are
! driven by two Ornstein-Uhlenbeck factors,
!   xi_t(u) = xi0(u) exp(2 nu x_t^u - 2 nu^2 chi(t, u)),
!   x_t^u = alpha [(1 - theta) e^{-k1 (u - t)} X1_t + theta e^{-k2 (u - t)} X2_t],
!   dXi = -ki Xi dt + dWi, Xi_0 = 0, d<W1, W2> = rho12 dt,
!   alpha = 1/sqrt((1 - theta)^2 + theta^2 + 2 rho12 theta (1 - theta)),
! chi(t, u) = Var x_t^u, so each xi_t(u) is a martingale with mean xi0(u).
! 2 nu is the lognormal volatility of a very short forward variance. The spot
! follows dS/S = (r - q) dt + sqrt(xi_t(t)) dZ, with d<Z, Wi> = rho_si dt.
! The initial curve is xi0(u) = xi_inf + (xi0 - xi_inf) e^{-xi_kappa u}.
!
! VIX: VIX_T^2 = 1e4/tau int_T^{T+tau} xi_T(u) du. With (X1_T, X2_T) = L z, z
! standard normal in R^2, and Gauss-Legendre nodes s_j in [0, tau],
!   VIX_T^2 = sum_j c_j exp(a_j z1 + b_j z2),
! so futures and options are two-dimensional Gaussian integrals: an outer
! Gauss-Legendre rule in z2 and, for each z2, an inner rule in z1 split at the
! roots of VIX = K (bisection where the sampled payoff changes sign). The
! exponentials factor, e^{a z1} e^{b z2}, so the grid costs one dot product
! per point.
!
! SPX: Monte Carlo conditioned on (W1, W2), as in qf_quintic_ou. With
! a = R^{-1} (rho_s1, rho_s2) and rho_e^2 = a . (rho_s1, rho_s2), Z = a1 W1 +
! a2 W2 + sqrt(1 - rho_e^2) W', so each path contributes a Black-Scholes price
! with forward F exp(I - rho_e^2 V/2) and total variance (1 - rho_e^2) V,
! I = int sigma (a1 dW1 + a2 dW2), V = int sigma^2 dt. sigma_t = g(t) e^{nu y_t}
! with y_t = x_t^t, whose martingale part B_y is a standard Brownian motion.
! The part of I along B_y comes from Ito's formula,
!   int sigma dB_y = (sigma_T - sigma_0 - int (g'/g + nu^2/2) sigma dt)/nu - int sigma mu_y dt,
! and only the orthogonal remainder is an Euler sum (zero when the spot
! correlations lie along y). The factors move by their exact joint Gaussian
! transitions. Antithetic pairs and regression on the conditional forward and
! V (known means) reduce the variance; the forward control makes put-call
! parity exact. Philox random numbers with a fixed seed keep prices smooth in
! the parameters.
module qf_bergomi2f
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_mc_random, only: counter_pair
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp), zmax = 10
    integer, parameter :: nz = 12, npz = 20           ! z rule: 20 panels of 12 nodes on [-10, 10]
    integer, parameter :: nt = 12                     ! time nodes per panel
    integer, parameter, public :: bergomi2f_default_paths = 32768, bergomi2f_default_steps = 1000
    integer(int64), parameter :: domain = 7411_int64

    type, public :: bergomi2f_parameters
        real(dp) :: nu, theta, k1, k2, rho12, rho_s1, rho_s2
        real(dp) :: xi0, xi_inf, xi_kappa
    end type bergomi2f_parameters

    type, public :: bergomi2f_result
        real(dp) :: price, standard_error
        integer :: status
    end type bergomi2f_result

    type, public :: bergomi2f_vix_result
        real(dp) :: price, future, expected_square
        integer :: status
    end type bergomi2f_vix_result

    public :: bergomi2f_valid, bergomi2f_forward_variance, bergomi2f_vix_future, bergomi2f_vix_option_strip, &
        bergomi2f_price_strip
contains
    pure elemental logical function bergomi2f_valid(m)
        type(bergomi2f_parameters), intent(in) :: m
        real(dp) :: det

        bergomi2f_valid = all(ieee_is_finite([m%nu, m%theta, m%k1, m%k2, m%rho12, m%rho_s1, m%rho_s2, m%xi0, &
            m%xi_inf, m%xi_kappa]))
        if (.not. bergomi2f_valid) return
        det = 1 - m%rho12**2 - m%rho_s1**2 - m%rho_s2**2 + 2*m%rho12*m%rho_s1*m%rho_s2
        bergomi2f_valid = m%nu >= 0 .and. m%nu < 20 .and. m%theta >= 0 .and. m%theta <= 1 .and. &
            m%k1 > 1.0e-6_dp .and. m%k1 < 1.0e3_dp .and. m%k2 > 1.0e-6_dp .and. m%k2 < 1.0e3_dp .and. &
            abs(m%rho12) < 1 .and. abs(m%rho_s1) <= 1 .and. abs(m%rho_s2) <= 1 .and. det >= -1.0e-12_dp .and. &
            m%xi0 > 0 .and. m%xi_inf > 0 .and. m%xi_kappa >= 0
    end function bergomi2f_valid

    pure elemental real(dp) function bergomi2f_forward_variance(m, t)
        type(bergomi2f_parameters), intent(in) :: m
        real(dp), intent(in) :: t

        bergomi2f_forward_variance = m%xi_inf + (m%xi0 - m%xi_inf)*exp(-m%xi_kappa*t)
    end function bergomi2f_forward_variance

    pure real(dp) function alpha_of(m)
        type(bergomi2f_parameters), intent(in) :: m

        alpha_of = 1/sqrt((1 - m%theta)**2 + m%theta**2 + 2*m%rho12*m%theta*(1 - m%theta))
    end function alpha_of

    ! (1 - e^{-k t})/k, accurate for small k t.
    pure elemental real(dp) function phi1(k, t)
        real(dp), intent(in) :: k, t

        if (abs(k*t) < 1.0e-6_dp) then
            phi1 = t*(1 - 0.5_dp*k*t)
        else
            phi1 = -expm1_(-k*t)/k
        end if
    end function phi1

    ! Covariance of (X1_t, X2_t): v1, v2, c12.
    pure subroutine factor_cov(m, t, v1, v2, c12)
        type(bergomi2f_parameters), intent(in) :: m
        real(dp), intent(in) :: t
        real(dp), intent(out) :: v1, v2, c12

        v1 = phi1(2*m%k1, t)
        v2 = phi1(2*m%k2, t)
        c12 = m%rho12*phi1(m%k1 + m%k2, t)
    end subroutine factor_cov

    ! chi(t, t + s) = Var x_t^{t+s}.
    pure real(dp) function chi(m, t, s)
        type(bergomi2f_parameters), intent(in) :: m
        real(dp), intent(in) :: t, s
        real(dp) :: v1, v2, c12, th

        call factor_cov(m, t, v1, v2, c12)
        th = m%theta
        chi = alpha_of(m)**2*((1 - th)**2*exp(-2*m%k1*s)*v1 + th**2*exp(-2*m%k2*s)*v2 + &
            2*th*(1 - th)*exp(-(m%k1 + m%k2)*s)*c12)
    end function chi

    ! VIX_T^2 = sum_j c(j) exp(a(j) z1 + b(j) z2).
    pure subroutine vix_terms(m, maturity, tau, a, b, c, n)
        type(bergomi2f_parameters), intent(in) :: m
        real(dp), intent(in) :: maturity, tau
        real(dp), intent(out) :: a(:), b(:), c(:)
        integer, intent(out) :: n
        real(dp) :: x(nt), w(nt), v1, v2, c12, l11, l21, l22, lo, hi, s, e1, e2, al
        integer :: panels, p, i

        call gauss_legendre(x, w)
        call factor_cov(m, maturity, v1, v2, c12)
        l11 = sqrt(v1)
        l21 = 0
        if (l11 > 0) l21 = c12/l11
        l22 = sqrt(max(v2 - l21*l21, 0.0_dp))
        al = alpha_of(m)
        panels = min(size(a)/nt, max(1, ceiling(max(m%k1, m%k2)*tau/2)))
        n = 0
        do p = 1, panels
            lo = tau*real(p - 1, dp)/panels
            hi = tau*real(p, dp)/panels
            do i = 1, nt
                s = 0.5_dp*(lo + hi) + 0.5_dp*(hi - lo)*x(i)
                e1 = 2*m%nu*al*(1 - m%theta)*exp(-m%k1*s)
                e2 = 2*m%nu*al*m%theta*exp(-m%k2*s)
                n = n + 1
                a(n) = e1*l11 + e2*l21
                b(n) = e2*l22
                c(n) = 1.0e4_dp/tau*0.5_dp*(hi - lo)*w(i)*bergomi2f_forward_variance(m, maturity + s)* &
                    exp(-2*m%nu**2*chi(m, maturity, s))
            end do
        end do
    end subroutine vix_terms

    pure function bergomi2f_vix_future(model, maturity, horizon) result(out)
        type(bergomi2f_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(bergomi2f_vix_result) :: out
        type(bergomi2f_vix_result) :: o(1)

        call bergomi2f_vix_option_strip([qf_call], model, [1.0e-300_dp], maturity, 0.0_dp, o, horizon)
        out = o(1)
        out%price = out%future
    end function bergomi2f_vix_future

    ! VIX option present values; out%future is the model future and
    ! out%expected_square E[VIX^2] (closed form). One grid serves all strikes.
    pure subroutine bergomi2f_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(bergomi2f_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(bergomi2f_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        integer, parameter :: maxt = 8*nt, ng = npz*nz
        real(dp) :: a(maxt), b(maxt), c(maxt), tau, x(nz), w(nz), zg(ng), wg(ng), ze(npz+1), df, fut, e2
        real(dp), allocatable :: ea(:,:), eb(:,:), ee(:,:), v(:,:), ve(:,:)
        integer :: n, i, j, l

        out = bergomi2f_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. bergomi2f_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. (tau > 0)) return
        call vix_terms(model, maturity, tau, a, b, c, n)
        e2 = sum(c(:n)*exp(0.5_dp*(a(:n)**2 + b(:n)**2)))
        ! Composite Gauss-Legendre nodes, weights including the normal density.
        call gauss_legendre(x, w)
        do i = 1, npz
            ze(i) = -zmax + 2*zmax*real(i - 1, dp)/npz
        end do
        ze(npz+1) = zmax
        do i = 1, npz
            do j = 1, nz
                zg((i-1)*nz + j) = 0.5_dp*(ze(i) + ze(i+1)) + 0.5_dp*(ze(i+1) - ze(i))*x(j)
                wg((i-1)*nz + j) = 0.5_dp*(ze(i+1) - ze(i))*w(j)
            end do
        end do
        wg = wg*exp(-0.5_dp*zg*zg)/sqrt(2*pi)
        allocate(ea(n, ng), eb(n, ng), ee(n, npz+1), v(ng, ng), ve(npz+1, ng))
        do i = 1, ng
            ea(:, i) = exp(a(:n)*zg(i))
            eb(:, i) = c(:n)*exp(b(:n)*zg(i))
        end do
        do i = 1, npz + 1
            ee(:, i) = exp(a(:n)*ze(i))
        end do
        ! v(i1, i2) = VIX at (zg(i1), zg(i2)); ve at the panel ends in z1.
        do j = 1, ng
            do i = 1, ng
                v(i, j) = sqrt(max(dot_product(ea(:, i), eb(:, j)), 0.0_dp))
            end do
            do i = 1, npz + 1
                ve(i, j) = sqrt(max(dot_product(ee(:, i), eb(:, j)), 0.0_dp))
            end do
        end do
        fut = 0
        do j = 1, ng
            fut = fut + wg(j)*dot_product(wg, v(:, j))
        end do
        df = exp(-rate*maturity)
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            out(l)%price = df*payoff(side(l), strike(l))
            out(l)%future = fut
            out(l)%expected_square = e2
            out(l)%status = qf_ok
        end do
    contains
        ! E[(side (VIX - k))^+].
        pure real(dp) function payoff(sd, k) result(total)
            integer, intent(in) :: sd
            real(dp), intent(in) :: k
            real(dp) :: row, pts(nz+2), vals(nz+2), cuts(nz+3), za, zb, fa, zm, fm, zz, vv
            integer :: i1, i2, p, q, nc, it

            total = 0
            do i2 = 1, ng
                row = 0
                do p = 1, npz
                    pts(1) = ze(p)
                    vals(1) = ve(p, i2)
                    pts(2:nz+1) = zg((p-1)*nz+1:p*nz)
                    vals(2:nz+1) = v((p-1)*nz+1:p*nz, i2)
                    pts(nz+2) = ze(p+1)
                    vals(nz+2) = ve(p+1, i2)
                    if (all(sd*(vals - k) >= 0)) then
                        row = row + dot_product(wg((p-1)*nz+1:p*nz), sd*(vals(2:nz+1) - k))
                        cycle
                    end if
                    if (all(sd*(vals - k) <= 0)) cycle
                    ! A kink in this panel: bisect each sign change, then integrate
                    ! the pieces where the payoff is positive.
                    nc = 1
                    cuts(1) = ze(p)
                    do q = 1, nz + 1
                        if ((vals(q) < k) .neqv. (vals(q+1) < k)) then
                            za = pts(q)
                            zb = pts(q+1)
                            fa = vals(q) - k
                            do it = 1, 60
                                zm = 0.5_dp*(za + zb)
                                fm = vix_at(zm, i2) - k
                                if ((fm < 0) .eqv. (fa < 0)) then
                                    za = zm
                                    fa = fm
                                else
                                    zb = zm
                                end if
                                if (zb - za < 1.0e-14_dp) exit
                            end do
                            nc = nc + 1
                            cuts(nc) = 0.5_dp*(za + zb)
                        end if
                    end do
                    nc = nc + 1
                    cuts(nc) = ze(p+1)
                    do q = 1, nc - 1
                        za = cuts(q)
                        zb = cuts(q+1)
                        if (zb - za <= 0) cycle
                        if (sd*(vix_at(0.5_dp*(za + zb), i2) - k) <= 0) cycle
                        do i1 = 1, nz
                            zz = 0.5_dp*(za + zb) + 0.5_dp*(zb - za)*x(i1)
                            vv = max(sd*(vix_at(zz, i2) - k), 0.0_dp)
                            row = row + 0.5_dp*(zb - za)*w(i1)*vv*exp(-0.5_dp*zz*zz)/sqrt(2*pi)
                        end do
                    end do
                end do
                total = total + wg(i2)*row
            end do
        end function payoff

        pure real(dp) function vix_at(z1, i2)
            real(dp), intent(in) :: z1
            integer, intent(in) :: i2

            vix_at = sqrt(max(dot_product(exp(a(:n)*z1), eb(:, i2)), 0.0_dp))
        end function vix_at
    end subroutine bergomi2f_vix_option_strip

    ! SPX options by conditional Monte Carlo; arguments as quintic_price_strip.
    pure subroutine bergomi2f_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, paths, &
            steps_per_year, seed)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(bergomi2f_parameters), intent(in) :: model
        type(bergomi2f_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: fwd(:), var(:), g(:), h(:), pay2(:), ctl(:,:)
        real(dp) :: dt, e1, e2, s11, s21, s22, v1, v2, c12, al, th, nu, ra(2), re2, beta, rr(2), cy(2), z(2)
        real(dp) :: fwd0, df, ev, t, mx(2), cxx(2,2), cxy(2), coef(2), det, my, mean, ssq, pay, f, s1, s2
        real(dp) :: x(2,2), xn(2,2), sig(2), sn(2), j1(2), rem(2), vv(2), dw(2,2), mu(2), sgn, w1, w2
        logical :: ito
        integer :: npairs, n, i, jj, l, k, sps, side_
        integer(int64) :: sd

        out = bergomi2f_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. bergomi2f_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        npairs = bergomi2f_default_paths/2
        if (present(paths)) npairs = paths/2
        sps = bergomi2f_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = 20240611_int64
        if (present(seed)) sd = seed
        if (npairs < 1 .or. sps < 1) return
        th = model%theta
        nu = model%nu
        al = alpha_of(model)
        ! Spot loadings a on (W1, W2), and the part along B_y = alpha((1 - theta) W1 + theta W2).
        det = 1 - model%rho12**2
        ra(1) = (model%rho_s1 - model%rho12*model%rho_s2)/det
        ra(2) = (model%rho_s2 - model%rho12*model%rho_s1)/det
        re2 = min(ra(1)*model%rho_s1 + ra(2)*model%rho_s2, 1.0_dp)
        beta = al*(ra(1)*((1 - th) + th*model%rho12) + ra(2)*((1 - th)*model%rho12 + th))
        rr = ra - beta*al*[1 - th, th]
        ito = nu > 1.0e-3_dp
        n = max(8, ceiling(maturity*sps))
        dt = maturity/n
        ! Exact joint transition of (X1, X2) over dt: decay e1, e2 and Cholesky s.
        e1 = exp(-model%k1*dt)
        e2 = exp(-model%k2*dt)
        call factor_cov(model, dt, v1, v2, c12)
        s11 = sqrt(v1)
        s21 = c12/s11
        s22 = sqrt(max(v2 - s21*s21, 0.0_dp))
        ! g(t) = sqrt(xi0(t)) exp(-nu^2 chi(t, t)), h = (ln g)'.
        allocate(g(0:n), h(0:n), fwd(2*npairs), var(2*npairs))
        ev = 0
        do i = 0, n
            t = i*dt
            g(i) = sqrt(bergomi2f_forward_variance(model, t))*exp(-nu*nu*chi(model, t, 0.0_dp))
            h(i) = -0.5_dp*model%xi_kappa*(model%xi0 - model%xi_inf)*exp(-model%xi_kappa*t)/ &
                bergomi2f_forward_variance(model, t) - nu*nu*al*al*((1 - th)**2*exp(-2*model%k1*t) + &
                th**2*exp(-2*model%k2*t) + 2*th*(1 - th)*model%rho12*exp(-(model%k1 + model%k2)*t))
            ev = ev + merge(0.5_dp, 1.0_dp, i == 0 .or. i == n)*bergomi2f_forward_variance(model, t)*dt
        end do
        do jj = 1, npairs
            x = 0
            sig = g(0)
            j1 = 0
            rem = 0
            vv = 0
            do i = 0, n - 1
                call counter_pair(int(jj - 1, int64)*n + i, domain, sd, z(1), z(2))
                do k = 1, 2
                    sgn = merge(1.0_dp, -1.0_dp, k == 1)
                    w1 = sgn*s11*z(1)
                    w2 = sgn*(s21*z(1) + s22*z(2))
                    xn(1, k) = e1*x(1, k) + w1
                    xn(2, k) = e2*x(2, k) + w2
                    ! Brownian increments matched to the factor noise.
                    dw(1, k) = w1*sqrt(dt/v1)
                    dw(2, k) = w2*sqrt(dt/v2)
                    sn(k) = g(i+1)*exp(nu*al*((1 - th)*xn(1, k) + th*xn(2, k)))
                    rem(k) = rem(k) + sig(k)*(rr(1)*dw(1, k) + rr(2)*dw(2, k))
                    vv(k) = vv(k) + 0.5_dp*(sig(k)**2 + sn(k)**2)*dt
                    if (ito) then
                        ! -int (h + nu^2/2) sigma dt - nu int sigma mu_y dt (trapezoid).
                        mu(1) = -al*((1 - th)*model%k1*x(1, k) + th*model%k2*x(2, k))
                        mu(2) = -al*((1 - th)*model%k1*xn(1, k) + th*model%k2*xn(2, k))
                        j1(k) = j1(k) - 0.5_dp*dt*((h(i) + 0.5_dp*nu*nu + nu*mu(1))*sig(k) + &
                            (h(i+1) + 0.5_dp*nu*nu + nu*mu(2))*sn(k))
                    else
                        j1(k) = j1(k) + sig(k)*al*((1 - th)*dw(1, k) + th*dw(2, k))
                    end if
                    x(:, k) = xn(:, k)
                    sig(k) = sn(k)
                end do
            end do
            do k = 1, 2
                if (ito) j1(k) = (j1(k) + sig(k) - g(0))/nu
                fwd(2*jj-2+k) = exp(beta*j1(k) + rem(k) - 0.5_dp*re2*vv(k))
                var(2*jj-2+k) = vv(k)
            end do
        end do
        fwd0 = spot*exp((rate - dividend_yield)*maturity)
        fwd = fwd*fwd0
        df = exp(-rate*maturity)
        allocate(pay2(npairs), ctl(2, npairs))
        do jj = 1, npairs
            ctl(1, jj) = 0.5_dp*(fwd(2*jj-1) + fwd(2*jj)) - fwd0
            ctl(2, jj) = 0.5_dp*(var(2*jj-1) + var(2*jj)) - ev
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
        cy = 0
    end subroutine bergomi2f_price_strip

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

    pure elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            expm1_ = x*(1 + x*(0.5_dp + x/6))
        else
            expm1_ = exp(x) - 1
        end if
    end function expm1_

    ! Gauss-Legendre nodes (ascending) and weights on [-1, 1] (Newton on P_n).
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
            x(i) = -z               ! ascending: the payoff scan needs sorted samples
            w(i) = 2/((1 - z*z)*dp1*dp1)
        end do
    end subroutine gauss_legendre
end module qf_bergomi2f

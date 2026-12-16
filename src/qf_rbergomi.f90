! The rough Bergomi model (Bayer, Friz and Gatheral, 2016), in its
! multi-factor Markov ("lifted") form, for SPX options, VIX futures and VIX
! options:
!   dS/S = (r - q) dt + sqrt(V) dB,   B = rho W + sqrt(1 - rho^2) W',
!   V_t = xi0(t) exp(eta X_t - eta^2 Var(X_t)/2),
!   X_t = sqrt(2H) Gamma(H + 1/2) sum_i w_i Y_i,   Y_i = int_0^t e^{-gamma_i (t-s)} dW_s,
! the factors (w_i, gamma_i) those of qf_rough_kernel for alpha = H + 1/2, so
! X approximates the Riemann-Liouville process sqrt(2H) int (t-s)^(H-1/2) dW
! (variance t^(2H)). E[V_t] = xi0(t) exactly; the forward variance curve is
! xi0(t) = xi_inf + (xi0 - xi_inf) e^{-xi_kappa t}, as in qf_quintic_ou and
! qf_bergomi2f.
!
! VIX: Y(T) is Gaussian with covariance S_ij = (1 - e^{-(gamma_i+gamma_j) T})/
! (gamma_i + gamma_j), and for u > T, X_u = c(u).Y(T) + noise independent of
! F_T, with c_i(u) = sqrt(2H) Gamma(H + 1/2) w_i e^{-gamma_i (u - T)}. Hence
!   E[V_u | F_T] = xi0(u) exp(eta c(u).Y_T - eta^2 c(u)'S c(u)/2),
!   VIX_T^2 = 1e4/tau int_T^{T+tau} E[V_u | F_T] du,
! closed form given Y_T, the time integral by Gauss-Legendre on panels graded
! toward u = T (where the fast factors decay). Futures and options: Y_T sampled
! exactly (a semidefinite Cholesky factor of S times standard normals,
! antithetic pairs), with VIX^2 as a control variate; its mean, 1e4/tau times
! the same quadrature of xi0, is exact. The future uses the same paths and
! control, so VIX put-call parity is exact.
!
! SPX: Monte Carlo conditioned on W (Romano-Touzi), as in qf_qrheston: each
! path contributes a Black price with forward F exp(rho I - rho^2 V/2) and total
! variance (1 - rho^2) V, I = sum sqrt(V) dW and V = sum V dt at left points.
! Factor steps Y <- e^{-gamma dt} Y + sqrt((1 - e^{-2 gamma dt})/(2 gamma dt)) dW
! keep each factor's variance exact; the compensator uses the scheme's own
! variance of X (propagated exactly), so E[V_k] = xi0(t_k) on the grid.
! Controls per strike: the conditional forward (mean F; put-call parity exact)
! and sum V dt (mean sum xi0(t_k) dt). Counter-based random numbers with a fixed
! seed make prices smooth in the parameters.
module qf_rbergomi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_mc_random, only: counter_pair
    use qf_rough_kernel, only: rough_kernel_factors
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: ngl = 16, npanel = 8
    integer, parameter, public :: rbergomi_default_paths = 32768, rbergomi_default_steps = 1000, &
        rbergomi_default_factors = 12, rbergomi_vix_nodes = npanel*ngl
    integer(int64), parameter :: spx_domain = 7811_int64, vix_domain = 7812_int64, default_seed = 20240611_int64

    type, public :: rbergomi_parameters
        real(dp) :: rho, h, eta                  ! correlation, Hurst exponent, vol of vol
        real(dp) :: xi0, xi_inf, xi_kappa        ! forward variance curve
        integer :: factors = rbergomi_default_factors
    end type rbergomi_parameters

    type, public :: rbergomi_result
        real(dp) :: price, standard_error
        integer :: status
    end type rbergomi_result

    ! price and standard_error (Monte Carlo), the model future (same paths and
    ! control) and E[VIX^2] (exact).
    type, public :: rbergomi_vix_result
        real(dp) :: price, standard_error, future, expected_square
        integer :: status
    end type rbergomi_vix_result

    public :: rbergomi_valid, rbergomi_forward_variance, rbergomi_factors, rbergomi_covariance, rbergomi_vix_square, &
        rbergomi_vix_future, rbergomi_vix_option_strip, rbergomi_price_strip
contains
    pure elemental logical function rbergomi_valid(m)
        type(rbergomi_parameters), intent(in) :: m

        rbergomi_valid = all(ieee_is_finite([m%rho, m%h, m%eta, m%xi0, m%xi_inf, m%xi_kappa]))
        if (.not. rbergomi_valid) return
        rbergomi_valid = abs(m%rho) <= 1 .and. m%h > 0 .and. m%h < 0.5_dp .and. m%eta >= 0 .and. m%eta < 20 .and. &
            m%xi0 >= 0 .and. m%xi_inf > 0 .and. m%xi_kappa >= 0 .and. m%factors >= 3 .and. m%factors <= 64
    end function rbergomi_valid

    pure elemental real(dp) function rbergomi_forward_variance(m, t)
        type(rbergomi_parameters), intent(in) :: m
        real(dp), intent(in) :: t

        rbergomi_forward_variance = m%xi_inf + (m%xi0 - m%xi_inf)*exp(-m%xi_kappa*t)
    end function rbergomi_forward_variance

    ! Weights of X = sum_i w_i Y_i (scale included) and rates.
    pure subroutine rbergomi_factors(m, w, gam)
        type(rbergomi_parameters), intent(in) :: m
        real(dp), intent(out) :: w(:), gam(:)

        call rough_kernel_factors(m%h + 0.5_dp, w, gam)
        w = sqrt(2*m%h)*gamma(m%h + 0.5_dp)*w
    end subroutine rbergomi_factors

    ! Covariance of Y(t).
    pure function rbergomi_covariance(gam, t) result(s)
        real(dp), intent(in) :: gam(:), t
        real(dp) :: s(size(gam), size(gam)), g
        integer :: i, j

        do j = 1, size(gam)
            do i = 1, size(gam)
                g = gam(i) + gam(j)
                s(i, j) = -expm1_(-g*t)/g
            end do
        end do
    end function rbergomi_covariance

    ! Lower factor l with l l' = s for s positive semidefinite: a pivot below
    ! 1e-14 of the largest diagonal ends its column (zero).
    pure function semidefinite_cholesky(s) result(l)
        real(dp), intent(in) :: s(:,:)
        real(dp) :: l(size(s, 1), size(s, 1)), d, tol
        integer :: i, j, n

        n = size(s, 1)
        l = 0
        tol = 1.0e-14_dp*maxval([(s(i, i), i = 1, n)])
        do j = 1, n
            d = s(j, j) - sum(l(j, :j-1)**2)
            if (d <= tol) cycle
            l(j, j) = sqrt(d)
            do i = j + 1, n
                l(i, j) = (s(i, j) - sum(l(i, :j-1)*l(j, :j-1)))/l(j, j)
            end do
        end do
    end function semidefinite_cholesky

    ! VIX_T^2 = sum_k a(k) exp(eta c(k,:).y - b(k)) in index points squared, y =
    ! Y(T); the exact mean is sum(a). Nodes on [T, T + tau].
    pure subroutine rbergomi_vix_square(m, maturity, a, c, b, horizon)
        type(rbergomi_parameters), intent(in) :: m
        real(dp), intent(in) :: maturity
        real(dp), intent(out) :: a(npanel*ngl), c(npanel*ngl, m%factors), b(npanel*ngl)
        real(dp), intent(in), optional :: horizon
        real(dp) :: tau, x(ngl), wq(ngl), lo, hi, u, w(m%factors), gam(m%factors), s(m%factors, m%factors)
        integer :: panel, i, k

        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        call rbergomi_factors(m, w, gam)
        s = rbergomi_covariance(gam, maturity)
        call gauss_legendre(x, wq)
        k = 0
        do panel = 1, npanel
            lo = tau*(real(panel - 1, dp)/npanel)**2
            hi = tau*(real(panel, dp)/npanel)**2
            do i = 1, ngl
                k = k + 1
                u = 0.5_dp*(lo + hi) + 0.5_dp*(hi - lo)*x(i)
                c(k, :) = w*exp(-gam*u)
                b(k) = 0.5_dp*m%eta**2*dot_product(c(k, :), matmul(s, c(k, :)))
                a(k) = 1.0e4_dp/tau*0.5_dp*(hi - lo)*wq(i)*rbergomi_forward_variance(m, maturity + u)
            end do
        end do
    end subroutine rbergomi_vix_square

    pure function rbergomi_vix_future(model, maturity, horizon, paths, seed) result(out)
        type(rbergomi_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths
        integer(int64), intent(in), optional :: seed
        type(rbergomi_vix_result) :: out
        type(rbergomi_vix_result) :: o(1)

        call rbergomi_vix_option_strip([qf_call], model, [1.0e-300_dp], maturity, 0.0_dp, o, horizon, paths, seed)
        out = o(1)
        out%price = out%future
    end function rbergomi_vix_future

    ! VIX option present values at expiry maturity (0 allowed: spot VIX);
    ! out%future is the model future. paths (default rbergomi_default_paths)
    ! is rounded down to an even number. No time stepping: Y_T is sampled
    ! exactly.
    pure subroutine rbergomi_vix_option_strip(side, model, strike, maturity, rate, out, horizon, paths, seed)
        integer, intent(in) :: side(:)
        type(rbergomi_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(rbergomi_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths
        integer(int64), intent(in), optional :: seed
        real(dp) :: a(npanel*ngl), c(npanel*ngl, model%factors), b(npanel*ngl), w(model%factors), &
            gam(model%factors), l(model%factors, model%factors), z(model%factors + 1), y(model%factors), e2, df, &
            fut, sefut, r
        real(dp), allocatable :: vix(:), sq(:), pay(:), ctl(:)
        integer :: npairs, j, k, i, n, p
        integer(int64) :: sd

        out = rbergomi_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. rbergomi_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        if (present(horizon)) then
            if (.not. (horizon > 0)) return
        end if
        npairs = rbergomi_default_paths/2
        if (present(paths)) npairs = paths/2
        sd = default_seed
        if (present(seed)) sd = seed
        if (npairs < 2) return
        n = model%factors
        call rbergomi_vix_square(model, maturity, a, c, b, horizon)
        call rbergomi_factors(model, w, gam)
        l = semidefinite_cholesky(rbergomi_covariance(gam, maturity))
        e2 = sum(a)
        allocate(vix(2*npairs), sq(2*npairs), pay(npairs), ctl(npairs))
        do j = 1, npairs
            do i = 1, (n + 1)/2
                call counter_pair(int(j - 1, int64)*((n + 1)/2) + i - 1, vix_domain, sd, z(2*i-1), z(2*i))
            end do
            y = matmul(l, z(:n))
            do k = 1, 2
                p = 2*j - 2 + k
                r = merge(1.0_dp, -1.0_dp, k == 1)
                sq(p) = sum(a*exp(r*model%eta*matmul(c, y) - b))
                vix(p) = sqrt(sq(p))
            end do
            ctl(j) = 0.5_dp*(sq(2*j-1) + sq(2*j)) - e2
            pay(j) = 0.5_dp*(vix(2*j-1) + vix(2*j))
        end do
        call controlled_mean(pay, ctl, fut, sefut)
        df = exp(-rate*maturity)
        do i = 1, size(out)
            if ((side(i) /= qf_call .and. side(i) /= qf_put) .or. .not. (strike(i) > 0)) cycle
            do j = 1, npairs
                pay(j) = 0.5_dp*(max(side(i)*(vix(2*j-1) - strike(i)), 0.0_dp) + &
                    max(side(i)*(vix(2*j) - strike(i)), 0.0_dp))
            end do
            call controlled_mean(pay, ctl, out(i)%price, out(i)%standard_error)
            out(i)%price = df*out(i)%price
            out(i)%standard_error = df*out(i)%standard_error
            out(i)%future = fut
            out(i)%expected_square = e2
            out(i)%status = qf_ok
        end do
    end subroutine rbergomi_vix_option_strip

    ! Mean of x adjusted by one control c with mean 0, and its standard error.
    pure subroutine controlled_mean(x, c, mean, se)
        real(dp), intent(in) :: x(:), c(:)
        real(dp), intent(out) :: mean, se
        real(dp) :: mx, mc, sxc, scc, beta, r(size(x))
        integer :: n

        n = size(x)
        mx = sum(x)/n
        mc = sum(c)/n
        scc = sum((c - mc)**2)
        sxc = sum((c - mc)*(x - mx))
        beta = 0
        if (n > 2 .and. scc > 0) beta = sxc/scc
        r = x - beta*c
        mean = sum(r)/n
        se = sqrt(sum((r - mean)**2)/max(n - 2, 1)/n)
    end subroutine controlled_mean

    ! SPX options by conditional Monte Carlo; out%standard_error is the Monte
    ! Carlo standard error (antithetic pairs as one sample). At least 8 steps.
    pure subroutine rbergomi_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, paths, &
            steps_per_year, seed)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(rbergomi_parameters), intent(in) :: model
        type(rbergomi_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: isum(:), vsum(:), fwd(:), pay(:), ctl(:,:), xi(:), half_var(:)
        real(dp) :: w(model%factors), gam(model%factors), e1(model%factors), en(model%factors), &
            pc(model%factors, model%factors), yy(model%factors, 2), dt, sq, z(2), dw, v, rho, rho2, fwd0, df, ev, &
            cxx(2,2), cxy(2), coef(2), det, mx(2), my, mean, ssq, f, pv
        integer :: npairs, sps, n, j, i, k, l, nf
        integer(int64) :: sd, base

        out = rbergomi_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. rbergomi_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        npairs = rbergomi_default_paths/2
        if (present(paths)) npairs = paths/2
        sps = rbergomi_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = default_seed
        if (present(seed)) sd = seed
        if (npairs < 4 .or. sps < 1) return
        nf = model%factors
        n = max(8, ceiling(maturity*sps))
        dt = maturity/n
        sq = sqrt(dt)
        call rbergomi_factors(model, w, gam)
        e1 = exp(-gam*dt)
        en = sqrt(-expm1_(-2*gam*dt)/(2*gam*dt))
        ! The scheme's variance of X at each step, and xi0 on the grid.
        allocate(xi(0:n-1), half_var(0:n-1))
        pc = 0
        ev = 0
        do i = 0, n - 1
            xi(i) = rbergomi_forward_variance(model, i*dt)
            half_var(i) = 0.5_dp*model%eta**2*dot_product(w, matmul(pc, w))
            ev = ev + xi(i)*dt
            do k = 1, nf
                pc(:, k) = e1*pc(:, k)*e1(k) + dt*en*en(k)
            end do
        end do
        allocate(isum(2*npairs), vsum(2*npairs), fwd(2*npairs))
        isum = 0
        vsum = 0
        do j = 1, npairs
            yy = 0
            base = int(j - 1, int64)*((n + 1)/2)
            do i = 0, n - 1
                if (mod(i, 2) == 0) call counter_pair(base + i/2, spx_domain, sd, z(1), z(2))
                do k = 1, 2
                    dw = merge(1.0_dp, -1.0_dp, k == 1)*sq*z(mod(i, 2) + 1)
                    v = xi(i)*exp(model%eta*dot_product(w, yy(:, k)) - half_var(i))
                    isum(2*j-2+k) = isum(2*j-2+k) + sqrt(v)*dw
                    vsum(2*j-2+k) = vsum(2*j-2+k) + v*dt
                    yy(:, k) = e1*yy(:, k) + en*dw
                end do
            end do
        end do
        rho = model%rho
        rho2 = rho*rho
        fwd0 = spot*exp((rate - dividend_yield)*maturity)
        fwd = fwd0*exp(rho*isum - 0.5_dp*rho2*vsum)
        df = exp(-rate*maturity)
        ! Controls per antithetic pair: the forward (mean fwd0) and sum V dt (mean ev).
        allocate(pay(npairs), ctl(2, npairs))
        do j = 1, npairs
            ctl(1, j) = 0.5_dp*(fwd(2*j-1) + fwd(2*j)) - fwd0
            ctl(2, j) = 0.5_dp*(vsum(2*j-1) + vsum(2*j)) - ev
        end do
        mx = sum(ctl, dim=2)/npairs
        cxx(1,1) = sum((ctl(1,:) - mx(1))**2)
        cxx(2,2) = sum((ctl(2,:) - mx(2))**2)
        cxx(1,2) = sum((ctl(1,:) - mx(1))*(ctl(2,:) - mx(2)))
        cxx(2,1) = cxx(1,2)
        det = cxx(1,1)*cxx(2,2) - cxx(1,2)**2
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            do j = 1, npairs
                k = 2*j - 1
                pay(j) = 0.5_dp*(black(side(l), fwd(k), strike(l), (1 - rho2)*vsum(k)) + &
                    black(side(l), fwd(k+1), strike(l), (1 - rho2)*vsum(k+1)))
            end do
            my = sum(pay)/npairs
            coef = 0
            if (det > 1.0e-14_dp*cxx(1,1)*cxx(2,2) .and. det > 0) then
                cxy(1) = sum((ctl(1,:) - mx(1))*(pay - my))
                cxy(2) = sum((ctl(2,:) - mx(2))*(pay - my))
                coef(1) = (cxx(2,2)*cxy(1) - cxx(1,2)*cxy(2))/det
                coef(2) = (cxx(1,1)*cxy(2) - cxx(1,2)*cxy(1))/det
            end if
            mean = 0
            ssq = 0
            do j = 1, npairs
                pv = pay(j) - coef(1)*ctl(1,j) - coef(2)*ctl(2,j)
                f = pv - mean
                mean = mean + f/j
                ssq = ssq + f*(pv - mean)
            end do
            out(l)%price = df*mean
            out(l)%standard_error = df*sqrt(ssq/max(npairs - 3, 1)/npairs)
            out(l)%status = qf_ok
        end do
    end subroutine rbergomi_price_strip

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
            x(i) = z
            w(i) = 2/((1 - z*z)*dp1*dp1)
        end do
    end subroutine gauss_legendre
end module qf_rbergomi

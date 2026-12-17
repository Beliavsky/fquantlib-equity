! The rough Heston model in its multi-factor Markov ("lifted") form (Abi
! Jaber, 2019), for SPX options, VIX futures and VIX options, all by Fourier
! methods (no Monte Carlo):
!   dS/S = (r - q) dt + sqrt(V) dB,   d<B, W> = rho dt,
!   V_t = g0(t) + sum_i c_i U_i,   dU_i = (-x_i U_i - lambda V) dt + nu sqrt(V) dW,   U_i(0) = 0,
!   g0(t) = v0 + lambda theta int_0^t K,   K(t) = sum_i c_i e^{-x_i t},
! the lift of V = v0 + int K(t-s) [lambda (theta - V) ds + nu sqrt(V) dW], K
! the rough kernel t^(H-1/2)/Gamma(H+1/2) as a sum of exponentials
! (qf_rough_kernel, 12 factors by default). H = 1/2 is the Heston model
! exactly (one factor, c = 1, x = 0).
!
! The model is affine. For a complex p and a starting vector psi(0),
!   E[exp(p ln(S_T/F_T) + psi(0).U_T)] = exp(int_0^T g0(T - s) R(psi(s)) ds),
!   psi_i' = -x_i psi_i + c_i R(psi),
!   R(psi) = (p^2 - p)/2 + (rho nu p - lambda) S + nu^2 S^2/2,   S = sum_i psi_i,
! solved by ETDRK4 with adaptive dyadic steps (lrh_log_transform).
!
! SPX: the Lewis formula by Gauss-Legendre; puts by parity (exact).
!
! VIX: E[V_{T+s} | F_T] is affine in U_T, so VIX_T^2 = alpha_T + beta.U_T
! (lrh_vix_affine). Futures by the Laplace identity E[VIX] = pi^(-1/2)
! int_0^inf E[X e^{-sX}] s^(-1/2) ds, X = VIX_T^2, with real arguments of the
! transform (lrh_vix_future). Options from the density of beta.U_T by a cosine
! (COS) expansion, payoffs integrated in VIX by Gauss-Legendre; puts by
! parity on the strip's own future (exact).
module qf_lifted_heston
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_rough_kernel, only: rough_kernel_factors
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: ngl = 16, nlewis_panels = 32, ncos = 2048, nvix_panels = 1024
    integer, parameter, public :: lrh_default_factors = 12

    type, public :: lrh_parameters
        real(dp) :: rho, h, nu                   ! correlation, Hurst exponent, vol of vol
        real(dp) :: lambda, theta, v0            ! mean reversion, its level, V at time 0
        integer :: factors = lrh_default_factors
    end type lrh_parameters

    type, public :: lrh_result
        real(dp) :: price
        integer :: status
    end type lrh_result

    type, public :: lrh_vix_result
        real(dp) :: price, future, expected_square
        integer :: status
    end type lrh_vix_result

    public :: lrh_valid, lrh_factor_count, lrh_factors, lrh_expected_variance, lrh_log_transform, &
        lrh_vix_affine, lrh_price_strip, lrh_vix_future, lrh_vix_option_strip
contains
    pure elemental logical function lrh_valid(m)
        type(lrh_parameters), intent(in) :: m

        lrh_valid = all(ieee_is_finite([m%rho, m%h, m%nu, m%lambda, m%theta, m%v0]))
        if (.not. lrh_valid) return
        lrh_valid = abs(m%rho) <= 1 .and. m%h > 0 .and. m%h <= 0.5_dp .and. m%nu > 0 .and. m%nu < 20 .and. &
            m%lambda >= 0 .and. m%lambda < 1.0e3_dp .and. m%theta >= 0 .and. m%v0 > 0 .and. m%factors >= 3 .and. &
            m%factors <= 64
    end function lrh_valid

    ! One factor for H = 1/2 (Heston), else m%factors.
    pure integer function lrh_factor_count(m) result(n)
        type(lrh_parameters), intent(in) :: m

        n = m%factors
        if (m%h == 0.5_dp) n = 1
    end function lrh_factor_count

    pure subroutine lrh_factors(m, c, x)
        type(lrh_parameters), intent(in) :: m
        real(dp), intent(out) :: c(:), x(:)

        if (size(c) == 1) then
            c = 1
            x = 0
        else
            call rough_kernel_factors(m%h + 0.5_dp, c, x)
        end if
    end subroutine lrh_factors

    pure real(dp) function g0(m, c, x, t)
        type(lrh_parameters), intent(in) :: m
        real(dp), intent(in) :: c(:), x(:), t
        real(dp) :: s
        integer :: i

        s = 0
        do i = 1, size(c)
            if (x(i)*t < 1.0e-8_dp) then
                s = s + c(i)*t*(1 - 0.5_dp*x(i)*t)
            else
                s = s + c(i)*(-expm1_(-x(i)*t))/x(i)
            end if
        end do
        g0 = m%v0 + m%lambda*m%theta*s
    end function g0

    ! int_0^t E[V_u] du (the mean of U by RK4 on its linear ODE).
    pure real(dp) function lrh_expected_variance(m, t) result(v)
        type(lrh_parameters), intent(in) :: m
        real(dp), intent(in) :: t
        real(dp) :: c(lrh_factor_count(m)), x(lrh_factor_count(m)), mu(lrh_factor_count(m))

        v = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. lrh_valid(m) .or. .not. (t >= 0)) return
        call lrh_factors(m, c, x)
        call mean_factors(m, c, x, t, mu, v)
    end function lrh_expected_variance

    ! E[U_t] and int_0^t E[V] from U_0 = 0.
    pure subroutine mean_factors(m, c, x, t, mu, iv)
        type(lrh_parameters), intent(in) :: m
        real(dp), intent(in) :: c(:), x(:), t
        real(dp), intent(out) :: mu(:), iv
        real(dp) :: h, k1(size(c)), k2(size(c)), k3(size(c)), k4(size(c)), s, f1, f2, f3, f4
        integer :: i, steps

        mu = 0
        iv = 0
        if (.not. (t > 0)) return
        steps = max(64, ceiling(2*t*(maxval(x) + m%lambda*sum(c))))
        h = t/steps
        do i = 1, steps
            s = (i - 1)*h
            call rate(s, mu, k1, f1)
            call rate(s + 0.5_dp*h, mu + 0.5_dp*h*k1, k2, f2)
            call rate(s + 0.5_dp*h, mu + 0.5_dp*h*k2, k3, f3)
            call rate(s + h, mu + h*k3, k4, f4)
            mu = mu + h/6*(k1 + 2*k2 + 2*k3 + k4)
            iv = iv + h/6*(f1 + 2*f2 + 2*f3 + f4)
        end do
    contains
        pure subroutine rate(tt, y, dy, ev)
            real(dp), intent(in) :: tt, y(:)
            real(dp), intent(out) :: dy(:), ev

            ev = g0(m, c, x, tt) + dot_product(c, y)
            dy = -x*y - m%lambda*ev
        end subroutine rate
    end subroutine mean_factors

    ! ln E[exp(p ln(S_T/F_T) + psi0.U_T)], by ETDRK4 (Cox and Matthews,
    ! 2002): the decay e^{-x t} is integrated exactly against the forcing
    ! c R(S), so the fast factors set no step size. Its coefficients are
    ! contour means (Kassam and Trefethen, 2005), accurate for small x h too.
    ! The steps resolve R, whose slope in S, R' = rho nu p - lambda + nu^2 S,
    ! acts on psi_i through c_i only over about min(h, 1/x_i): each step is
    ! the largest h = T/(n 2^j) with |R'| sum_i c_i min(h, 1/x_i) <= 1/4 at
    ! the current S, n >= 64 the same without the S term, taken only from a
    ! point on its own grid. A large psi0 (the high COS terms of VIX) decays
    ! fast, as S ~ 1/(nu^2 sum(c) tau), so the steps grow geometrically
    ! through that transient. Coefficients are computed once for each j.
    pure complex(dp) function lrh_log_transform(m, p, psi0, maturity) result(phi)
        type(lrh_parameters), intent(in) :: m
        complex(dp), intent(in) :: p, psi0(:)
        real(dp), intent(in) :: maturity
        integer, parameter :: maxlevel = 40
        real(dp) :: c(size(psi0)), x(size(psi0)), h, tau, base, ex(size(psi0), 6, 0:maxlevel), hreg
        complex(dp) :: psi(size(psi0)), ya(size(psi0)), yb(size(psi0)), yc(size(psi0)), nu_(size(psi0)), &
            na(size(psi0)), nb(size(psi0)), nc(size(psi0)), f1, f2, f3, f4
        logical :: have(0:maxlevel)
        integer :: n, lev
        integer(int64) :: pos, total

        phi = 0
        if (.not. (maturity > 0)) return
        call lrh_factors(m, c, x)
        psi = psi0
        base = abs(m%rho*m%nu*p - m%lambda) + m%nu*abs(p) + 1
        n = 64
        do
            hreg = maturity/n
            if (base*sum(c*min(hreg, 1/max(x, 1.0e-300_dp))) <= 0.25_dp .or. n >= 2**22) exit
            n = 2*n
        end do
        have = .false.
        ! Position in units of the finest step, T/(n 2^maxlevel).
        total = int(n, int64)*2_int64**maxlevel
        pos = 0
        do while (pos < total)
            lev = 0
            do while (lev < maxlevel)
                h = hreg/2.0_dp**lev
                if ((base + m%nu**2*abs(sum(psi)))*sum(c*min(h, 1/max(x, 1.0e-300_dp))) <= 0.25_dp) exit
                lev = lev + 1
            end do
            ! A step of level lev starts only on its own grid.
            do while (mod(pos, 2_int64**(maxlevel - lev)) /= 0)
                lev = lev + 1
            end do
            h = hreg/2.0_dp**lev
            if (.not. have(lev)) then
                call etd_weights(x, h, ex(:,:,lev))
                have(lev) = .true.
            end if
            tau = maturity*real(pos, dp)/real(total, dp)
            call rate(tau, psi, nu_, f1)
            ya = ex(:,2,lev)*psi + ex(:,3,lev)*nu_
            call rate(tau + 0.5_dp*h, ya, na, f2)
            yb = ex(:,2,lev)*psi + ex(:,3,lev)*na
            call rate(tau + 0.5_dp*h, yb, nb, f3)
            yc = ex(:,2,lev)*ya + ex(:,3,lev)*(2*nb - nu_)
            call rate(tau + h, yc, nc, f4)
            psi = ex(:,1,lev)*psi + ex(:,4,lev)*nu_ + 2*ex(:,5,lev)*(na + nb) + ex(:,6,lev)*nc
            phi = phi + h/6*(f1 + 2*f2 + 2*f3 + f4)
            pos = pos + 2_int64**(maxlevel - lev)
        end do
    contains
        ! The forcing c R(S), and the integrand g0 R.
        pure subroutine rate(tt, yy, dy, df)
            real(dp), intent(in) :: tt
            complex(dp), intent(in) :: yy(:)
            complex(dp), intent(out) :: dy(:), df
            complex(dp) :: s, rr

            s = sum(yy)
            rr = 0.5_dp*(p*p - p) + (m%rho*m%nu*p - m%lambda)*s + 0.5_dp*m%nu**2*s*s
            dy = c*rr
            df = g0(m, c, x, maturity - tt)*rr
        end subroutine rate
    end function lrh_log_transform

    ! VIX_T^2 = alpha + beta.U_T (index points squared).
    pure subroutine lrh_vix_affine(m, maturity, alpha, beta, horizon)
        type(lrh_parameters), intent(in) :: m
        real(dp), intent(in) :: maturity
        real(dp), intent(out) :: alpha, beta(:)
        real(dp), intent(in), optional :: horizon
        real(dp) :: c(size(beta)), x(size(beta)), tau, h, s, amat(size(beta), size(beta)), &
            ph(size(beta), size(beta)), jm(size(beta), size(beta)), pv(size(beta)), &
            kp(size(beta), size(beta), 4), kq(size(beta), 4), kf(4)
        integer :: i, j, steps, n

        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        n = size(beta)
        call lrh_factors(m, c, x)
        do i = 1, n
            amat(i, :) = -m%lambda*c
            amat(i, i) = amat(i, i) - x(i)
        end do
        ph = 0
        do i = 1, n
            ph(i, i) = 1
        end do
        jm = 0
        pv = 0
        alpha = 0
        steps = max(64, ceiling(2*tau*(maxval(x) + m%lambda*sum(c))))
        h = tau/steps
        do i = 1, steps
            s = (i - 1)*h
            call rate(s, ph, pv, kp(:,:,1), kq(:,1), kf(1))
            call rate(s + 0.5_dp*h, ph + 0.5_dp*h*kp(:,:,1), pv + 0.5_dp*h*kq(:,1), kp(:,:,2), kq(:,2), kf(2))
            call rate(s + 0.5_dp*h, ph + 0.5_dp*h*kp(:,:,2), pv + 0.5_dp*h*kq(:,2), kp(:,:,3), kq(:,3), kf(3))
            call rate(s + h, ph + h*kp(:,:,3), pv + h*kq(:,3), kp(:,:,4), kq(:,4), kf(4))
            ! int Phi by Simpson on the RK4 stages (exact for the cubic).
            jm = jm + h/6*(ph + 2*(ph + 0.5_dp*h*kp(:,:,1)) + 2*(ph + 0.5_dp*h*kp(:,:,2)) + (ph + h*kp(:,:,3)))
            ph = ph + h/6*(kp(:,:,1) + 2*kp(:,:,2) + 2*kp(:,:,3) + kp(:,:,4))
            pv = pv + h/6*(kq(:,1) + 2*kq(:,2) + 2*kq(:,3) + kq(:,4))
            alpha = alpha + h/6*(kf(1) + 2*kf(2) + 2*kf(3) + kf(4))
        end do
        do j = 1, n
            beta(j) = 1.0e4_dp/tau*dot_product(c, jm(:, j))
        end do
        alpha = 1.0e4_dp/tau*alpha
    contains
        pure subroutine rate(ss, phv, pvv, dph, dpv, df)
            real(dp), intent(in) :: ss, phv(:,:), pvv(:)
            real(dp), intent(out) :: dph(:,:), dpv(:), df
            real(dp) :: gg

            gg = g0(m, c, x, maturity + ss)
            dph = matmul(amat, phv)
            dpv = matmul(amat, pvv) - m%lambda*gg
            df = gg + dot_product(c, pvv)
        end subroutine rate
    end subroutine lrh_vix_affine

    ! SPX options (present values) by the Lewis formula.
    pure subroutine lrh_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(lrh_parameters), intent(in) :: model
        type(lrh_result), intent(out) :: out(:)
        real(dp) :: fwd, df, umax, xg(ngl), wg(ngl), u, wt, k, integral, scale
        complex(dp) :: phi
        complex(dp), allocatable :: zeros(:)
        real(dp), allocatable :: nodes(:), weights(:)
        complex(dp), allocatable :: values(:)
        integer :: i, j, l, n

        out = lrh_result(ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. lrh_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        n = lrh_factor_count(model)
        allocate(zeros(n))
        zeros = 0
        fwd = spot*exp((rate - dividend_yield)*maturity)
        df = exp(-rate*maturity)
        ! The integrand decays like exp(-u^2 w/2) for total variance w: below
        ! e^-100 at u = 15/sqrt(w).
        scale = sqrt(max(lrh_expected_variance(model, maturity), 1.0e-6_dp))
        umax = 15/scale
        call gauss_legendre(xg, wg)
        allocate(nodes(nlewis_panels*ngl), weights(nlewis_panels*ngl), values(nlewis_panels*ngl))
        l = 0
        do i = 1, nlewis_panels
            do j = 1, ngl
                l = l + 1
                ! Panels graded toward u = 0 (u = umax s^2).
                u = umax*((i - 1 + 0.5_dp*(1 + xg(j)))/nlewis_panels)**2
                wt = umax*2*((i - 1 + 0.5_dp*(1 + xg(j)))/nlewis_panels)*0.5_dp*wg(j)/nlewis_panels
                nodes(l) = u
                weights(l) = wt
                phi = lrh_log_transform(model, cmplx(0.5_dp, u, dp), zeros, maturity)
                values(l) = exp(phi)
            end do
        end do
        do i = 1, size(out)
            if ((side(i) /= qf_call .and. side(i) /= qf_put) .or. .not. (strike(i) > 0)) cycle
            k = log(fwd/strike(i))
            integral = 0
            do l = 1, size(nodes)
                integral = integral + weights(l)*real(exp(cmplx(0.0_dp, nodes(l)*k, dp))*values(l), dp)/ &
                    (nodes(l)**2 + 0.25_dp)
            end do
            out(i)%price = df*(fwd - sqrt(fwd*strike(i))/pi*integral)
            if (side(i) == qf_put) out(i)%price = out(i)%price - df*(fwd - strike(i))
            out(i)%status = qf_ok
        end do
    end subroutine lrh_price_strip

    ! VIX future by the Laplace identity E[sqrt X] = pi^(-1/2) int_0^inf
    ! E[X e^{-sX}] s^(-1/2) ds, X = VIX_T^2 = alpha + beta.U_T. With
    ! Lambda(s) = ln E e^{-s beta.U_T} (a real argument of the transform),
    ! E[X e^{-sX}] = e^{-s alpha + Lambda} (alpha - Lambda'(s)), and Lambda'
    ! comes exactly from one complex-step evaluation, Lambda(s + i eps). With
    ! s = e^y/E[X] the integrand decays at both ends (like e^{y/2} below,
    ! doubly exponentially above) and is analytic in a strip of half-width
    ! pi/2, so the trapezoid rule with step 0.3 has error near e^(-pi^2/0.3).
    ! y runs from -46 until the integrand is below 1e-17 of its peak.
    pure function lrh_vix_future(model, maturity, horizon) result(out)
        type(lrh_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        type(lrh_vix_result) :: out
        real(dp), parameter :: hy = 0.3_dp, y0 = -46.0_dp
        real(dp) :: alpha, beta(lrh_factor_count(model)), c(lrh_factor_count(model)), x(lrh_factor_count(model)), &
            mu(lrh_factor_count(model)), iv, e2, y, sv, eps, g, gmax, total
        complex(dp) :: psi0(lrh_factor_count(model)), lam
        integer :: k

        out = lrh_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (.not. lrh_valid(model) .or. .not. (maturity >= 0)) return
        if (present(horizon)) then
            if (.not. (horizon > 0)) return
        end if
        call lrh_factors(model, c, x)
        call lrh_vix_affine(model, maturity, alpha, beta, horizon)
        call mean_factors(model, c, x, maturity, mu, iv)
        e2 = alpha + dot_product(beta, mu)
        if (maturity == 0 .or. .not. (e2 > 0)) then
            out = lrh_vix_result(sqrt(max(alpha, 0.0_dp)), sqrt(max(alpha, 0.0_dp)), e2, qf_ok)
            return
        end if
        total = 0
        gmax = 0
        do k = 0, 100000
            y = y0 + k*hy
            sv = exp(y)/e2
            eps = 1.0e-20_dp*sv
            psi0 = -cmplx(sv, eps, dp)*beta
            lam = lrh_log_transform(model, (0.0_dp, 0.0_dp), psi0, maturity)
            g = exp(-sv*alpha + real(lam, dp))*(alpha - aimag(lam)/eps)*sqrt(sv)
            total = total + hy*g
            gmax = max(gmax, abs(g))
            if (y > 0 .and. abs(g) < 1.0e-17_dp*gmax) exit
        end do
        out%future = total/sqrt(pi)
        out%price = out%future
        out%expected_square = e2
        out%status = qf_ok
    end function lrh_vix_future

    ! VIX option present values; out%future is the model future.
    pure subroutine lrh_vix_option_strip(side, model, strike, maturity, rate, out, horizon)
        integer, intent(in) :: side(:)
        type(lrh_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(lrh_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        real(dp) :: alpha, beta(lrh_factor_count(model)), c(lrh_factor_count(model)), x(lrh_factor_count(model)), &
            mu(lrh_factor_count(model)), iv, mean, var, kp, km, hz, a, b, va, vb, fk(0:ncos-1), om(0:ncos-1), &
            xg(ngl), wg(ngl), e2, fut, df, v, dens, cut(nvix_panels + 1 + size(strike)), lo, hi
        real(dp), allocatable :: vn(:), wn(:), fn(:)
        complex(dp) :: psi0(lrh_factor_count(model)), ph
        integer :: i, j, k, l, nc, n, nk, small, np

        out = lrh_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. lrh_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        if (present(horizon)) then
            if (.not. (horizon > 0)) return
        end if
        n = lrh_factor_count(model)
        call lrh_factors(model, c, x)
        call lrh_vix_affine(model, maturity, alpha, beta, horizon)
        call mean_factors(model, c, x, maturity, mu, iv)
        mean = dot_product(beta, mu)
        e2 = alpha + mean
        df = exp(-rate*maturity)
        if (maturity == 0) then
            fut = sqrt(max(alpha, 0.0_dp))
            do i = 1, size(out)
                if ((side(i) /= qf_call .and. side(i) /= qf_put) .or. .not. (strike(i) > 0)) cycle
                out(i) = lrh_vix_result(max(side(i)*(fut - strike(i)), 0.0_dp), fut, e2, qf_ok)
            end do
            return
        end if
        ! Variance of L from the cumulant generating function (central second
        ! difference at a small real argument).
        hz = 1.0e-3_dp/max(abs(e2), 1.0e-8_dp)
        psi0 = cmplx(hz*beta, 0.0_dp, dp)
        kp = real(lrh_log_transform(model, (0.0_dp, 0.0_dp), psi0, maturity), dp)
        psi0 = cmplx(-hz*beta, 0.0_dp, dp)
        km = real(lrh_log_transform(model, (0.0_dp, 0.0_dp), psi0, maturity), dp)
        var = max((kp + km)/hz**2, 1.0e-12_dp*e2**2)
        a = max(-alpha, mean - 12*sqrt(var))
        b = max(mean + 12*sqrt(var), a + 1.0e-6_dp*max(abs(e2), 1.0_dp))
        ! Terms until 16 in a row have |phi| < 1e-10 (a smooth density), at
        ! most ncos.
        fk = 0
        nk = ncos
        small = 0
        do k = 0, ncos - 1
            om(k) = k*pi/(b - a)
            psi0 = cmplx(0.0_dp, om(k)*beta, dp)
            ph = exp(lrh_log_transform(model, (0.0_dp, 0.0_dp), psi0, maturity))
            fk(k) = 2/(b - a)*real(ph*exp(cmplx(0.0_dp, -om(k)*a, dp)), dp)
            small = merge(small + 1, 0, abs(ph) < 1.0e-10_dp)
            if (small >= 16) then
                nk = k + 1
                exit
            end if
        end do
        fk(0) = 0.5_dp*fk(0)
        ! Quadrature in v = VIX = sqrt(alpha + L) on [sqrt(alpha + a),
        ! sqrt(alpha + b)], on panels equally spaced in L (half an oscillation
        ! of the last cosine each), breakpoints at the strikes inside.
        va = sqrt(max(alpha + a, 0.0_dp))
        vb = sqrt(alpha + b)
        nc = 0
        np = max(16, min(nvix_panels, nk/2))
        do i = 0, np
            nc = nc + 1
            cut(nc) = sqrt(max(alpha + a + (b - a)*i/np, 0.0_dp))
        end do
        do i = 1, size(strike)
            if (strike(i) > va .and. strike(i) < vb) then
                nc = nc + 1
                cut(nc) = strike(i)
            end if
        end do
        call sort(cut(:nc))
        call gauss_legendre(xg, wg)
        allocate(vn((nc - 1)*ngl), wn((nc - 1)*ngl), fn((nc - 1)*ngl))
        l = 0
        do i = 1, nc - 1
            lo = cut(i)
            hi = cut(i+1)
            do j = 1, ngl
                l = l + 1
                v = 0.5_dp*(lo + hi) + 0.5_dp*(hi - lo)*xg(j)
                dens = cosine_sum(fk(0:nk-1), pi*(v*v - alpha - a)/(b - a))
                vn(l) = v
                wn(l) = 0.5_dp*(hi - lo)*wg(j)
                fn(l) = dens*2*v
            end do
        end do
        fut = sum(wn*fn*vn)
        do i = 1, size(out)
            if ((side(i) /= qf_call .and. side(i) /= qf_put) .or. .not. (strike(i) > 0)) cycle
            out(i)%price = df*sum(wn*fn*max(vn - strike(i), 0.0_dp))
            if (side(i) == qf_put) out(i)%price = out(i)%price - df*(fut - strike(i))
            out(i)%future = fut
            out(i)%expected_square = e2
            out(i)%status = qf_ok
        end do
    contains
        pure subroutine sort(a1)
            real(dp), intent(inout) :: a1(:)
            real(dp) :: t
            integer :: p, q

            do p = 2, size(a1)
                t = a1(p)
                q = p - 1
                do while (q >= 1)
                    if (a1(q) <= t) exit
                    a1(q+1) = a1(q)
                    q = q - 1
                end do
                a1(q+1) = t
            end do
        end subroutine sort
    end subroutine lrh_vix_option_strip

    ! ETDRK4 weights for the decay rates x and step h: e^{-x h}, e^{-x h/2},
    ! (1 - e^{-x h/2})/x, and the three weights of the final combination, by
    ! the mean of each function over a unit circle about z = -x h.
    pure subroutine etd_weights(x, h, w)
        real(dp), intent(in) :: x(:), h
        real(dp), intent(out) :: w(:,:)
        integer, parameter :: ncontour = 32
        complex(dp) :: z, r
        integer :: i, j

        w = 0
        do j = 1, ncontour
            r = exp(cmplx(0.0_dp, pi*(j - 0.5_dp)/ncontour, dp))
            do i = 1, size(x)
                z = -x(i)*h + r
                w(i,3) = w(i,3) + real((exp(z/2) - 1)/z, dp)
                w(i,4) = w(i,4) + real((-4 - z + exp(z)*(4 - 3*z + z*z))/z**3, dp)
                w(i,5) = w(i,5) + real((2 + z + exp(z)*(z - 2))/z**3, dp)
                w(i,6) = w(i,6) + real((-4 - 3*z - z*z + exp(z)*(4 - z))/z**3, dp)
            end do
        end do
        w(:,3:6) = h*w(:,3:6)/ncontour
        w(:,1) = exp(-x*h)
        w(:,2) = exp(-0.5_dp*x*h)
    end subroutine etd_weights

    ! sum_k f(k) cos(k t) by Clenshaw's recurrence.
    pure real(dp) function cosine_sum(f, t) result(s)
        real(dp), intent(in) :: f(0:), t
        real(dp) :: b0, b1, b2, c2
        integer :: k

        c2 = 2*cos(t)
        b1 = 0
        b2 = 0
        do k = ubound(f, 1), 1, -1
            b0 = f(k) + c2*b1 - b2
            b2 = b1
            b1 = b0
        end do
        s = f(0) + 0.5_dp*c2*b1 - b2
    end function cosine_sum

    pure elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            expm1_ = x*(1 + x*(0.5_dp + x/6))
        else if (abs(x) < 0.5_dp) then
            ! exp(x) - 1 = 2 tanh(x/2)/(1 - tanh(x/2)), no cancellation.
            expm1_ = 2*tanh(0.5_dp*x)/(1 - tanh(0.5_dp*x))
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
end module qf_lifted_heston

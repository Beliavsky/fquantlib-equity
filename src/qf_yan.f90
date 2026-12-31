! Commodity futures and futures options with stochastic convenience yield,
! stochastic interest rates, stochastic volatility and simultaneous jumps
! in the spot price and its variance: X. Yan (2002), "Valuation of commodity
! derivatives in a new multi-factor model", Review of Derivatives Research
! 5, 251-271.
!
! Risk-neutral dynamics (his eqs. 1-9):
!   dS/S = (r - delta - lambda mu_J) dt + sigma_S dw1 + sqrt(V) dw2 + J dq
!   ln(1 + J) ~ N(ln(1 + mu_J) - sigma_J^2/2, sigma_J^2),  P(dq = 1) = lambda dt
!   dr     = (theta_r - kappa_r r) dt + sigma_r sqrt(r) dw_r
!   ddelta = (theta_d - kappa_d delta) dt + sigma_d dw_d,   dw1 dw_d = rho1 dt
!   dV     = (theta_V - kappa_V V) dt + sigma_V sqrt(V) dwV + J_V dq,
!            dw2 dwV = rho2 dt, J_V exponential with mean theta_J
! (theta_J is Yan's theta); all other Brownian correlations are zero.
!
! Futures (eq. 13): ln H(t, s) = ln S + beta0(s) + beta_r(s) r + beta_d(s) delta,
! independent of V and the jumps, with
!   beta_r' = sigma_r^2 beta_r^2/2 - kappa_r beta_r + 1,
!   beta_d' = -1 - kappa_d beta_d,
!   beta0'  = sigma_d^2 beta_d^2/2 + sigma_S sigma_d rho1 beta_d + theta_r beta_r + theta_d beta_d
! (his Appendix 1). The printed closed form for beta_r uses
! xi_r = sqrt(kappa_r^2 + 2 sigma_r^2), which is the CIR bond loading and does
! not solve this ODE; the solution needs sqrt(kappa_r^2 - 2 sigma_r^2), used here.
!
! Futures call (eqs. 18-29): with f(phi) = E[exp(-int r) exp(i phi ln H(T, s))],
! T the option expiry and s the futures maturity remaining at T,
!   C = (f(-i) - K f(0))/2 + 1/pi int_0^inf Re[e^{-i phi ln K}(f(phi - i) - K f(phi))/(i phi)] dphi,
! the two Pi integrals of eq. 29 in one. f = exp(psi0 + psi_r r + psi_d delta + psi_V V + i phi ln S)
! solves the affine ODEs in the time to expiry with psi_r(0) = i phi beta_r(s),
! psi_d(0) = i phi beta_d(s), psi_V(0) = 0, psi0(0) = i phi beta0(s):
!   psi_r' = sigma_r^2 psi_r^2/2 - kappa_r psi_r + i phi - 1
!   psi_d' = -kappa_d psi_d - i phi                (so psi_d(tau) = i phi beta_d(s + tau))
!   psi_V' = sigma_V^2 psi_V^2/2 + (sigma_V rho2 i phi - kappa_V) psi_V + ((i phi)^2 - i phi)/2
!   psi0'  = -sigma_S^2 phi^2/2 + sigma_S sigma_d rho1 i phi psi_d + sigma_d^2 psi_d^2/2
!            + theta_r psi_r + theta_d psi_d + theta_V psi_V - i phi (lambda mu_J + sigma_S^2/2)
!            + lambda (M(phi)/(1 - theta_J psi_V) - 1),
!   M(phi) = exp(i phi (ln(1 + mu_J) - sigma_J^2/2) - phi^2 sigma_J^2/2).
! These are Yan's Appendix 2 ODEs with psi = vartheta + i phi beta. The Riccati
! equations have closed forms; psi0 is integrated by Gauss-Legendre (Yan's
! long closed form for vartheta_0 is not used: it writes i phi (1 + beta_d)
! where vartheta_d has i phi (1 + kappa_d beta_d), the same only when
! kappa_d = 1).
module qf_yan
    use qf_equity, only: dp, qf_call, qf_put
    implicit none
    private

    real(dp), parameter :: pi = 3.141592653589793238_dp
    complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)

    ! Yan's Section 1.7 values as defaults
    type, public :: yan_params
        real(dp) :: sigma_s = 0.1_dp
        real(dp) :: lambda = 1, mu_j = 0, sigma_j = 0.05_dp, theta_j = 0.01_dp
        real(dp) :: theta_v = 0.08_dp, kappa_v = 2, sigma_v = 0.1_dp, rho2 = 0
        real(dp) :: theta_r = 0.015_dp, kappa_r = 0.25_dp, sigma_r = 0.1_dp
        real(dp) :: theta_d = 0.03_dp, kappa_d = 1, sigma_d = 0.2_dp, rho1 = 0.8_dp
    end type yan_params

    ! state: spot price, short rate, convenience yield, spot variance
    type, public :: yan_state
        real(dp) :: s = 100, r = 0.06_dp, delta = 0.03_dp, v = 0.04_dp
    end type yan_state

    public :: yan_futures, yan_loadings, yan_bond, yan_forward, yan_cf, yan_option, yan_futures_variance
    public :: riccati0

contains

    ! solution of y' = a y^2 + b y + c, y(0) = 0, at t (invariant to the sign
    ! of xi; the principal root keeps exp(-xi t) bounded)
    pure complex(dp) function riccati0(a, b, c, t) result(y)
        complex(dp), intent(in) :: a, b, c
        real(dp), intent(in) :: t
        complex(dp) :: xi, e
        xi = sqrt(b*b - 4*a*c)
        e = 1 - exp(-xi*t)
        y = 2*c*e/(2*xi - (xi + b)*e)
    end function riccati0

    pure subroutine gl8(x, w)
        real(dp), intent(out) :: x(8), w(8)
        x = [-0.9602898564975363_dp, -0.7966664774136267_dp, -0.5255324099163290_dp, -0.1834346424956498_dp, &
            0.1834346424956498_dp, 0.5255324099163290_dp, 0.7966664774136267_dp, 0.9602898564975363_dp]
        w = [0.1012285362903763_dp, 0.2223810344533745_dp, 0.3137066458778873_dp, 0.3626837833783620_dp, &
            0.3626837833783620_dp, 0.3137066458778873_dp, 0.2223810344533745_dp, 0.1012285362903763_dp]
    end subroutine gl8

    pure real(dp) function beta_r(p, s)
        type(yan_params), intent(in) :: p
        real(dp), intent(in) :: s
        beta_r = real(riccati0(cmplx(p%sigma_r**2/2, 0, dp), cmplx(-p%kappa_r, 0, dp), (1.0_dp, 0.0_dp), s), dp)
    end function beta_r

    pure real(dp) function beta_d(p, s)
        type(yan_params), intent(in) :: p
        real(dp), intent(in) :: s
        beta_d = -(1 - exp(-p%kappa_d*s))/p%kappa_d
    end function beta_d

    ! loadings of ln H(t, s)/S on 1, r and delta (eq. 13 with the corrected xi_r)
    pure subroutine yan_loadings(p, s, b0, br, bd)
        type(yan_params), intent(in) :: p
        real(dp), intent(in) :: s
        real(dp), intent(out) :: b0, br, bd
        real(dp) :: x(8), w(8), h, u, d
        integer :: np, ip, i
        call gl8(x, w)
        np = max(2, ceiling(4*s))
        h = s/np
        b0 = 0
        do ip = 1, np
            do i = 1, 8
                u = h*(ip - 1) + h*(x(i) + 1)/2
                d = beta_d(p, u)
                b0 = b0 + w(i)*h/2*(p%sigma_d**2*d**2/2 + p%sigma_s*p%sigma_d*p%rho1*d + p%theta_r*beta_r(p, u) &
                    + p%theta_d*d)
            end do
        end do
        br = beta_r(p, s)
        bd = beta_d(p, s)
    end subroutine yan_loadings

    ! futures price for maturity s
    pure real(dp) function yan_futures(p, x, s) result(h)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        real(dp), intent(in) :: s
        real(dp) :: b0, br, bd
        call yan_loadings(p, s, b0, br, bd)
        h = x%s*exp(b0 + br*x%r + bd*x%delta)
    end function yan_futures

    ! E[exp(-int r) exp(i phi ln H(t + tau, s))] (complex phi), tau the option
    ! expiry and s the futures maturity remaining then
    pure complex(dp) function yan_cf(p, x, phi, tau, s) result(f)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        complex(dp), intent(in) :: phi
        real(dp), intent(in) :: tau, s
        complex(dp) :: iphi, kr, ar, brr, cr, av, bv, cv, mj, psi0, psir, psid, psiv
        real(dp) :: b0, br, bd, xg(8), wg(8), h, u
        integer :: np, ip, i

        iphi = ci*phi
        call yan_loadings(p, s, b0, br, bd)
        ! psi_r = i phi beta_r + y, y' = a y^2 + (sigma_r^2 k - kappa_r) y + (a k^2 - kappa_r k + i phi - 1)
        kr = iphi*br
        ar = p%sigma_r**2/2
        brr = p%sigma_r**2*kr - p%kappa_r
        cr = ar*kr*kr - p%kappa_r*kr + iphi - 1
        av = p%sigma_v**2/2
        bv = p%sigma_v*p%rho2*iphi - p%kappa_v
        cv = (iphi*iphi - iphi)/2
        mj = exp(iphi*(log(1 + p%mu_j) - p%sigma_j**2/2) + iphi*iphi*p%sigma_j**2/2)
        call gl8(xg, wg)
        np = max(2, ceiling(8*tau))
        h = tau/np
        psi0 = iphi*b0
        do ip = 1, np
            do i = 1, 8
                u = h*(ip - 1) + h*(xg(i) + 1)/2
                psir = kr + riccati0(ar, brr, cr, u)
                psid = iphi*beta_d(p, s + u)
                psiv = riccati0(av, bv, cv, u)
                psi0 = psi0 + wg(i)*h/2*(p%sigma_s**2*iphi*iphi/2 + p%sigma_s*p%sigma_d*p%rho1*iphi*psid &
                    + p%sigma_d**2*psid*psid/2 + p%theta_r*psir + p%theta_d*psid + p%theta_v*psiv &
                    - iphi*(p%lambda*p%mu_j + p%sigma_s**2/2) + p%lambda*(mj/(1 - p%theta_j*psiv) - 1))
            end do
        end do
        psir = kr + riccati0(ar, brr, cr, tau)
        psid = iphi*beta_d(p, s + tau)
        psiv = riccati0(av, bv, cv, tau)
        f = exp(psi0 + psir*x%r + psid*x%delta + psiv*x%v + iphi*log(x%s))
    end function yan_cf

    ! zero-coupon bond (CIR, eq. 11)
    pure real(dp) function yan_bond(p, x, tau) result(b)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        real(dp), intent(in) :: tau
        b = real(yan_cf(p, x, (0.0_dp, 0.0_dp), tau, 0.0_dp), dp)
    end function yan_bond

    ! forward price (eq. 16): E[exp(-int r) S(t + tau)]/B(t, tau)
    pure real(dp) function yan_forward(p, x, tau) result(fw)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        real(dp), intent(in) :: tau
        fw = real(yan_cf(p, x, (0.0_dp, -1.0_dp), tau, 0.0_dp), dp)/yan_bond(p, x, tau)
    end function yan_forward

    ! instantaneous variance of futures returns at maturity s (eq. 15, with
    ! the factor 2 on the cross term that the printed formula lacks)
    pure real(dp) function yan_futures_variance(p, x, s) result(v)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        real(dp), intent(in) :: s
        real(dp) :: br, bd
        br = beta_r(p, s)
        bd = beta_d(p, s)
        v = p%sigma_s**2 + x%v + p%lambda*(p%mu_j**2 + (exp(p%sigma_j**2) - 1)*(1 + p%mu_j)**2) &
            + br**2*x%r*p%sigma_r**2 + bd**2*p%sigma_d**2 + 2*p%rho1*bd*p%sigma_s*p%sigma_d
    end function yan_futures_variance

    ! European call (side qf_call) or put (qf_put) expiring in tau on the
    ! futures with maturity tau_f > tau (eq. 18; put by parity C - P = G - K B)
    pure real(dp) function yan_option(p, x, side, k, tau, tau_f) result(c)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        integer, intent(in) :: side
        real(dp), intent(in) :: k, tau, tau_f
        real(dp) :: xg(8), wg(8), s, g, b, lk, u, lo, wid, panel, tot
        integer :: ip, i
        complex(dp) :: fu, fg

        s = tau_f - tau
        g = real(yan_cf(p, x, (0.0_dp, -1.0_dp), tau, s), dp)
        b = real(yan_cf(p, x, (0.0_dp, 0.0_dp), tau, s), dp)
        lk = log(k)
        call gl8(xg, wg)
        tot = 0
        lo = 0
        do ip = 1, 4000
            wid = 0.5_dp + 0.1_dp*lo
            panel = 0
            do i = 1, 8
                u = lo + wid*(xg(i) + 1)/2
                fg = yan_cf(p, x, cmplx(u, -1.0_dp, dp), tau, s)
                fu = yan_cf(p, x, cmplx(u, 0.0_dp, dp), tau, s)
                panel = panel + wg(i)*wid/2*real(exp(-ci*u*lk)*(fg - k*fu)/(ci*u), dp)
            end do
            tot = tot + panel
            lo = lo + wid
            if (lo > 20 .and. abs(panel) < 1.0e-13_dp*max(abs(tot), 1.0e-10_dp)) exit
        end do
        c = (g - k*b)/2 + tot/pi
        if (side == qf_put) c = c - (g - k*b)
    end function yan_option

end module qf_yan

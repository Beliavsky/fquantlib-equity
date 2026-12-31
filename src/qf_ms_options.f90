! Options on commodity futures and forwards with stochastic interest rates
! and convenience yields: Miltersen and Schwartz (1998), "Pricing of options
! on commodity futures with stochastic term structures of convenience
! yields and interest rates", Journal of Financial and Quantitative
! Analysis 33(1), 33-59.
!
! In a Gaussian model a European call expiring at t on the futures maturing
! at T >= t is (their eq. 16)
!   C = P(0, t) [G e^alpha N(d1) - K N(d2)],
!   d1,2 = (ln(G/K) + alpha +- var/2)/sqrt(var),
! var = int_0^t |sigma_G(u)|^2 du the variance of ln G(t, T) and
! alpha = int_0^t sigma_P(u) . sigma_G(u) du its covariance with the return
! of the zero-coupon bond maturing at t (eqs. 17-20): the drift of ln G
! under the t-forward measure. On the forward price F(t, T) = G(t, T) H(t, T)
! the call is the same with F(0, T) and beta = int_0^t (sigma_P,t -
! sigma_P,T) . sigma_G du (eqs. 24-25), and H(0, T) = exp(int_0^T
! sigma_P,T . sigma_G du) (eqs. 21-22).
!
! Schwartz (1997) model 3 (their Section V.D, eqs. 26-31): spot volatility
! sS, convenience yield sigma_e e^{-ke (s - t)}, forward rate sigma_f
! e^{-kf (s - t)}, correlations rSe, rSf, ref; then
!   sigma_G(u) = (sS, -se B_ke(T - u), sf B_kf(T - u)) in the (S, e, f)
! shocks and sigma_P,x(u) = (0, 0, -sf B_kf(x - u)), B_k(v) = (1 - e^{-k v})/k.
! ms_s97_moments integrates these in closed form; ms_s97_moments_quad by
! quadrature (a check); ms_ccd_moments does the same by quadrature for the
! Casassus and Collin-Dufresne model (qf_ccd), whose futures loadings z(tau)
! on (r, delta^, X) give sigma_G = z(T - u) and whose Vasicek bonds give
! sigma_P,x = (-B_kr(x - u), 0, 0), with the state covariance between them.
module qf_ms_options
    use qf_equity, only: dp, black_price
    use qf_schwartz97, only: s97_params
    use qf_ccd, only: ccd_futures_coef, ccd_sr, ccd_sd, ccd_sx, ccd_kr, ccd_rho1, ccd_rho2, ccd_rho3
    implicit none
    private

    ! Schwartz (1997) model 3 volatility structure in their notation
    type, public :: ms_s97
        real(dp) :: ss = 0.266_dp, se = 0.249_dp, ke = 1.045_dp, sf = 0.0096_dp, kf = 0.2_dp
        real(dp) :: rse = 0.805_dp, rsf = 0.0964_dp, ref = 0.1243_dp
    end type ms_s97

    public :: ms_s97_from_params, ms_s97_moments, ms_s97_moments_quad, ms_ccd_moments
    public :: ms_futures_option, ms_forward_option, ms_s97_inst_vol

contains

    ! qf_schwartz97 model 3: sigma1 spot, sigma2 and kappa the convenience
    ! yield, sigma3 and a_r the short rate, rho (S, delta), rho13 (S, r),
    ! rho23 (delta, r)
    pure function ms_s97_from_params(p) result(m)
        type(s97_params), intent(in) :: p
        type(ms_s97) :: m

        m%ss = p%sigma1
        m%se = p%sigma2
        m%ke = p%kappa
        m%sf = p%sigma3
        m%kf = p%a_r
        m%rse = p%rho
        m%rsf = p%rho13
        m%ref = p%rho23
    end function ms_s97_from_params

    pure real(dp) function bk(k, v)
        real(dp), intent(in) :: k, v
        if (abs(k*v) < 1.0e-8_dp) then
            bk = v*(1 - k*v/2)
        else
            bk = -expm1(-k*v)/k
        end if
    end function bk

    pure real(dp) function expm1(x)
        real(dp), intent(in) :: x
        if (abs(x) < 1.0e-5_dp) then
            expm1 = x + x*x/2 + x*x*x/6
        else
            expm1 = exp(x) - 1
        end if
    end function expm1

    ! E(c) = int_0^t e^{-c (T - u)} du
    pure real(dp) function ee(c, t, tm)
        real(dp), intent(in) :: c, t, tm
        ee = exp(-c*(tm - t))*bk(c, t)
    end function ee

    ! int_0^t B_k(T - u) du
    pure real(dp) function j1(k, t, tm)
        real(dp), intent(in) :: k, t, tm
        j1 = (t - ee(k, t, tm))/k
    end function j1

    ! int_0^t B_k(T - u) B_m(T - u) du
    pure real(dp) function j2(k, m, t, tm)
        real(dp), intent(in) :: k, m, t, tm
        j2 = (t - ee(k, t, tm) - ee(m, t, tm) + ee(k + m, t, tm))/(k*m)
    end function j2

    ! int_0^t B_f(t - u) B_k(T - u) du
    pure real(dp) function kk(f, k, t, tm)
        real(dp), intent(in) :: f, k, t, tm
        kk = (t - bk(f, t) - ee(k, t, tm) + exp(-k*(tm - t))*bk(f + k, t))/(f*k)
    end function kk

    ! var, alpha, beta and ln H(0, T) in closed form for an option expiring
    ! at t on the contract maturing at tm
    pure subroutine ms_s97_moments(m, t, tm, var, alpha, beta, lnh)
        type(ms_s97), intent(in) :: m
        real(dp), intent(in) :: t, tm
        real(dp), intent(out) :: var, alpha, beta, lnh
        real(dp) :: jt0

        var = m%ss**2*t + 2*m%ss*(m%sf*m%rsf*j1(m%kf, t, tm) - m%se*m%rse*j1(m%ke, t, tm)) &
            + m%se**2*j2(m%ke, m%ke, t, tm) + m%sf**2*j2(m%kf, m%kf, t, tm) &
            - 2*m%se*m%sf*m%ref*j2(m%ke, m%kf, t, tm)
        jt0 = (t - bk(m%kf, t))/m%kf
        alpha = -m%sf*(m%rsf*m%ss*jt0 - m%ref*m%se*kk(m%kf, m%ke, t, tm) + m%sf*kk(m%kf, m%kf, t, tm))
        beta = m%sf*(m%rsf*m%ss*(j1(m%kf, t, tm) - jt0) - m%ref*m%se*(j2(m%kf, m%ke, t, tm) - kk(m%kf, m%ke, t, tm)) &
            + m%sf*(j2(m%kf, m%kf, t, tm) - kk(m%kf, m%kf, t, tm)))
        lnh = -m%sf*(m%rsf*m%ss*j1(m%kf, tm, tm) - m%ref*m%se*j2(m%kf, m%ke, tm, tm) + m%sf*j2(m%kf, m%kf, tm, tm))
    end subroutine ms_s97_moments

    ! the same by quadrature of eqs. 19-20, 22 and 25
    pure subroutine ms_s97_moments_quad(m, t, tm, var, alpha, beta, lnh)
        type(ms_s97), intent(in) :: m
        real(dp), intent(in) :: t, tm
        real(dp), intent(out) :: var, alpha, beta, lnh
        real(dp) :: r(3, 3), x(16), w(16), u, h, a(3), bt(3), btm(3)
        integer :: ip, i, np
        integer, parameter :: npanel = 16

        r = reshape([1.0_dp, m%rse, m%rsf, m%rse, 1.0_dp, m%ref, m%rsf, m%ref, 1.0_dp], [3, 3])
        call gauss_legendre(x, w)
        var = 0
        alpha = 0
        beta = 0
        lnh = 0
        do np = 1, 2
            h = merge(t, tm, np == 1)/npanel
            do ip = 1, npanel
                do i = 1, 16
                    u = h*(ip - 1) + h*(x(i) + 1)/2
                    a = [m%ss, -m%se*bk(m%ke, tm - u), m%sf*bk(m%kf, tm - u)]
                    btm = [0.0_dp, 0.0_dp, -m%sf*bk(m%kf, tm - u)]
                    if (np == 1) then
                        bt = [0.0_dp, 0.0_dp, -m%sf*bk(m%kf, t - u)]
                        var = var + w(i)*h/2*dot_product(a, matmul(r, a))
                        alpha = alpha + w(i)*h/2*dot_product(bt, matmul(r, a))
                        beta = beta + w(i)*h/2*dot_product(bt - btm, matmul(r, a))
                    else
                        lnh = lnh + w(i)*h/2*dot_product(btm, matmul(r, a))
                    end if
                end do
            end do
        end do
    end subroutine ms_s97_moments_quad

    ! var, alpha, beta, ln H for qf_ccd parameters p, by quadrature
    pure subroutine ms_ccd_moments(p, t, tm, var, alpha, beta, lnh)
        real(dp), intent(in) :: p(:), t, tm
        real(dp), intent(out) :: var, alpha, beta, lnh
        real(dp) :: s(3, 3), sd(3), x(16), w(16), u, h, z(3), d, bt(3), btm(3)
        integer :: ip, i, np
        integer, parameter :: npanel = 16

        sd = [p(ccd_sr), p(ccd_sd), p(ccd_sx)]
        s = reshape([1.0_dp, p(ccd_rho2), p(ccd_rho3), p(ccd_rho2), 1.0_dp, p(ccd_rho1), p(ccd_rho3), p(ccd_rho1), &
            1.0_dp], [3, 3])
        s = s*spread(sd, 1, 3)*spread(sd, 2, 3)
        call gauss_legendre(x, w)
        var = 0
        alpha = 0
        beta = 0
        lnh = 0
        do np = 1, 2
            h = merge(t, tm, np == 1)/npanel
            do ip = 1, npanel
                do i = 1, 16
                    u = h*(ip - 1) + h*(x(i) + 1)/2
                    call ccd_futures_coef(p, tm - u, d, z)
                    btm = [-bk(p(ccd_kr), tm - u), 0.0_dp, 0.0_dp]
                    if (np == 1) then
                        bt = [-bk(p(ccd_kr), t - u), 0.0_dp, 0.0_dp]
                        var = var + w(i)*h/2*dot_product(z, matmul(s, z))
                        alpha = alpha + w(i)*h/2*dot_product(bt, matmul(s, z))
                        beta = beta + w(i)*h/2*dot_product(bt - btm, matmul(s, z))
                    else
                        lnh = lnh + w(i)*h/2*dot_product(btm, matmul(s, z))
                    end if
                end do
            end do
        end do
    end subroutine ms_ccd_moments

    ! instantaneous volatility of the futures maturing tau years ahead (their
    ! eq. 29 and Figure 1)
    pure real(dp) function ms_s97_inst_vol(m, tau) result(v)
        type(ms_s97), intent(in) :: m
        real(dp), intent(in) :: tau
        real(dp) :: r(3, 3), a(3)

        r = reshape([1.0_dp, m%rse, m%rsf, m%rse, 1.0_dp, m%ref, m%rsf, m%ref, 1.0_dp], [3, 3])
        a = [m%ss, -m%se*bk(m%ke, tau), m%sf*bk(m%kf, tau)]
        v = sqrt(dot_product(a, matmul(r, a)))
    end function ms_s97_inst_vol

    ! eq. 16: side qf_call or qf_put, futures price g, strike k, discount
    ! factor p0t = P(0, t)
    pure elemental real(dp) function ms_futures_option(side, g, k, p0t, var, alpha) result(c)
        integer, intent(in) :: side
        real(dp), intent(in) :: g, k, p0t, var, alpha
        c = black_price(side, g*exp(alpha), k, p0t, sqrt(max(var, 0.0_dp)))
    end function ms_futures_option

    ! the option on the forward price f = F(0, T) (Section IV.C)
    pure elemental real(dp) function ms_forward_option(side, f, k, p0t, var, beta) result(c)
        integer, intent(in) :: side
        real(dp), intent(in) :: f, k, p0t, var, beta
        c = black_price(side, f*exp(beta), k, p0t, sqrt(max(var, 0.0_dp)))
    end function ms_forward_option

    pure subroutine gauss_legendre(x, w)
        real(dp), intent(out) :: x(:), w(:)
        real(dp), parameter :: pi = 3.141592653589793238_dp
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

end module qf_ms_options

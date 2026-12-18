! The elasticity of variance from a daily history: Gaussian quasi-maximum
! likelihood for the Euler discretization of
!   dv = kappa (theta - v) dt + sigma v^gamma dW,
! that is, v_{i+1} - v_i = a + b v_i + s v_i^gamma e_i with a = kappa theta dt,
! b = -kappa dt and s = sigma sqrt(dt). For a given gamma, (a, b) is weighted
! least squares with weights v^(-2 gamma) and s^2 the weighted mean square
! residual; the profile log likelihood
!   l(gamma) = -n/2 [ln(2 pi) + ln s^2 + 1] - gamma sum ln v_i
! is maximized over a grid of gamma, with a likelihood-ratio 95% interval
! (l >= max - 1.92).
!
! gamma sets how the volatility of log v moves with the level: it is
! proportional to v^(gamma - 1). Heston is gamma = 1/2 (falling with v),
! lognormal (Hull-White, GARCH diffusion, Bergomi) is 1, and 3/2 is 3/2. With
! v = (VIX/100)^2 the volatility of log VIX is proportional to
! VIX^(2 gamma - 2).
module qf_cev_elasticity
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid
    implicit none
    private

    type, public :: cev_fit_result
        real(dp) :: gamma, gamma_lo, gamma_hi        ! estimate and 95% likelihood-ratio interval
        real(dp) :: kappa, theta, sigma              ! at the estimate
        real(dp) :: loglik
        integer :: n, status
    end type cev_fit_result

    public :: cev_fit, cev_profile_loglik
contains
    ! v: positive variances at a fixed spacing dt (years). The grid of gamma
    ! runs from gamma_min to gamma_max (defaults 0 and 3) in steps of 0.001.
    pure function cev_fit(v, dt, gamma_min, gamma_max) result(out)
        real(dp), intent(in) :: v(:), dt
        real(dp), intent(in), optional :: gamma_min, gamma_max
        type(cev_fit_result) :: out
        real(dp), allocatable :: grid(:), ll(:)
        real(dp) :: g0, g1, a, b, s2
        integer :: ng, i, best

        out = cev_fit_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), size(v) - 1, qf_invalid)
        if (size(v) < 10 .or. .not. all(v > 0) .or. .not. (dt > 0)) return
        g0 = 0
        g1 = 3
        if (present(gamma_min)) g0 = gamma_min
        if (present(gamma_max)) g1 = gamma_max
        if (.not. (g1 > g0)) return
        ng = nint((g1 - g0)/0.001_dp) + 1
        allocate(grid(ng), ll(ng))
        do i = 1, ng
            grid(i) = g0 + (g1 - g0)*real(i - 1, dp)/(ng - 1)
            call profile(v, grid(i), ll(i), a, b, s2)
        end do
        best = maxloc(ll, dim=1)
        out%gamma = grid(best)
        out%loglik = ll(best)
        out%gamma_lo = grid(best)
        do i = best, 1, -1
            if (ll(i) < ll(best) - 1.920729_dp) exit
            out%gamma_lo = grid(i)
        end do
        out%gamma_hi = grid(best)
        do i = best, ng
            if (ll(i) < ll(best) - 1.920729_dp) exit
            out%gamma_hi = grid(i)
        end do
        call profile(v, out%gamma, out%loglik, a, b, s2)
        out%kappa = -b/dt
        out%theta = ieee_value(0.0_dp, ieee_quiet_nan)
        if (b /= 0) out%theta = -a/b
        out%sigma = sqrt(s2/dt)
        out%status = qf_ok
    end function cev_fit

    pure real(dp) function cev_profile_loglik(v, gamma) result(ll)
        real(dp), intent(in) :: v(:), gamma
        real(dp) :: a, b, s2

        call profile(v, gamma, ll, a, b, s2)
    end function cev_profile_loglik

    pure subroutine profile(v, gamma, ll, a, b, s2)
        real(dp), intent(in) :: v(:), gamma
        real(dp), intent(out) :: ll, a, b, s2
        real(dp) :: sw, swx, swxx, swy, swxy, w, x, y, det, r
        integer :: n, i

        n = size(v) - 1
        sw = 0
        swx = 0
        swxx = 0
        swy = 0
        swxy = 0
        do i = 1, n
            x = v(i)
            y = v(i+1) - v(i)
            w = x**(-2*gamma)
            sw = sw + w
            swx = swx + w*x
            swxx = swxx + w*x*x
            swy = swy + w*y
            swxy = swxy + w*x*y
        end do
        det = sw*swxx - swx*swx
        a = (swxx*swy - swx*swxy)/det
        b = (sw*swxy - swx*swy)/det
        s2 = 0
        do i = 1, n
            r = v(i+1) - v(i) - a - b*v(i)
            s2 = s2 + r*r*v(i)**(-2*gamma)
        end do
        s2 = s2/n
        ll = -0.5_dp*n*(log(2*acos(-1.0_dp)) + log(s2) + 1) - gamma*sum(log(v(1:n)))
    end subroutine profile
end module qf_cev_elasticity

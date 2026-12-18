! VIX as a displaced (shifted) lognormal Ornstein-Uhlenbeck process:
!   VIX_t = c + exp(x_t),   dx = kappa (mu - x) dt + sigma dW,
! so VIX has the floor c, and its volatility in points is sigma (VIX - c)
! rather than sigma VIX. On VIX history the volatility of log(VIX - c) is
! flat across levels for c near 5-6, where the volatility of log VIX rises
! with the level (docs/VIX_DISPLACED.md). Mean-reverting variance models
! imply such a floor: in Heston, VIX^2 = theta (1 - w) + w v with
! w = (1 - e^{-kappa tau})/(kappa tau), tau = 30 days, which stays above
! theta (1 - w) as v -> 0.
!
! Estimation (displaced_fit). x is a Gaussian AR(1) at spacing dt:
!   x_{i+1} = a + b x_i + s e_i,  b = e^{-kappa dt}, a = mu (1 - b),
!   s^2 = sigma^2 (1 - b^2)/(2 kappa).
! For each c the exact likelihood conditional on the first value is ordinary
! least squares, and with the Jacobian of VIX -> x the profile log likelihood
! of the VIX series is
!   l(c) = -n/2 [ln(2 pi) + ln s^2 + 1] - sum_{i>=2} ln(VIX_i - c),
! maximized over a grid of c (steps of 0.01 below the smallest VIX), with a
! likelihood-ratio 95% interval (l >= max - 1.92).
!
! Pricing (risk-neutral parameters). With x_0 = ln(VIX_0 - c), at horizon tau
!   m = mu + (x_0 - mu) e^{-kappa tau},  s^2 = sigma^2 (1 - e^{-2 kappa tau})/(2 kappa),
!   future  F = c + exp(m + s^2/2),
!   call    (F - c) N(d1) - (K - c) N(d2),  d1,2 = [ln((F - c)/(K - c)) +- s^2/2]/s,
! undiscounted, for K > c (F - K for K <= c): Black's formula on the shifted
! future and strike. The shifted Black volatility s/sqrt(tau) falls with tau
! (the Samuelson effect); the ordinary Black volatility of the VIX option
! rises with the strike, as VIX smiles do, because the local volatility
! sigma (F - c)/F rises with the level.
!
! Futures curve (displaced_fit_curve). With c and sigma held, one day's
! futures fix kappa and mu: for each kappa,
!   ln(F_i - c) - s_i^2/2 - x_0 e^{-kappa tau_i} = mu (1 - e^{-kappa tau_i})
! is linear in mu (least squares); kappa is chosen on a log grid, refined by
! golden section, to minimize the squared errors in VIX points. Spot VIX is
! the initial condition, matched exactly.
module qf_vix_displaced
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid
    implicit none
    private

    type, public :: displaced_vix
        real(dp) :: c = 0                  ! floor (VIX points)
        real(dp) :: kappa = 0              ! mean-reversion speed of ln(VIX - c), per year
        real(dp) :: mu = 0                 ! its long-run mean; c + exp(mu) is the median level
        real(dp) :: sigma = 0              ! its volatility, per sqrt(year)
    end type displaced_vix

    type, public :: displaced_fit_result
        real(dp) :: c, c_lo, c_hi          ! estimate and 95% likelihood-ratio interval
        real(dp) :: kappa, mu, sigma       ! at the estimate
        real(dp) :: loglik, loglik_c0      ! at the estimate and at c = 0
        integer :: n, status
    end type displaced_fit_result

    type, public :: displaced_curve_result
        real(dp) :: kappa, mu, rmse        ! rmse of the futures in VIX points
        integer :: status
    end type displaced_curve_result

    public :: displaced_fit, displaced_profile_loglik, displaced_future, displaced_call, displaced_put, &
        displaced_moments, displaced_implied_vol, displaced_fit_curve
contains
    ! vix: positive levels at spacing dt (years). The grid of c runs from c_min
    ! (default 0; negative values allowed) to the smallest level less 0.01.
    pure function displaced_fit(vix, dt, c_min) result(out)
        real(dp), intent(in) :: vix(:), dt
        real(dp), intent(in), optional :: c_min
        type(displaced_fit_result) :: out
        real(dp), allocatable :: grid(:), ll(:)
        real(dp) :: c0, c1, a, b, s2, nan
        integer :: ng, i, best

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = displaced_fit_result(nan, nan, nan, nan, nan, nan, nan, nan, size(vix) - 1, qf_invalid)
        if (size(vix) < 10 .or. .not. (dt > 0) .or. .not. all(vix > 0)) return
        c0 = 0
        if (present(c_min)) c0 = c_min
        c1 = minval(vix) - 0.01_dp
        if (.not. (c1 > c0)) return
        ng = floor((c1 - c0)/0.01_dp) + 1
        allocate(grid(ng), ll(ng))
        do i = 1, ng
            grid(i) = c0 + 0.01_dp*(i - 1)
            call profile(vix, grid(i), ll(i), a, b, s2)
        end do
        best = maxloc(ll, dim=1)
        out%c = grid(best)
        out%c_lo = grid(best)
        do i = best, 1, -1
            if (ll(i) < ll(best) - 1.920729_dp) exit
            out%c_lo = grid(i)
        end do
        out%c_hi = grid(best)
        do i = best, ng
            if (ll(i) < ll(best) - 1.920729_dp) exit
            out%c_hi = grid(i)
        end do
        call profile(vix, out%c, out%loglik, a, b, s2)
        if (c0 <= 0) out%loglik_c0 = displaced_profile_loglik(vix, 0.0_dp)
        if (.not. (b > 0 .and. b < 1)) return
        out%kappa = -log(b)/dt
        out%mu = a/(1 - b)
        out%sigma = sqrt(s2*2*out%kappa/(1 - b*b))
        out%status = qf_ok
    end function displaced_fit

    pure real(dp) function displaced_profile_loglik(vix, c) result(ll)
        real(dp), intent(in) :: vix(:), c
        real(dp) :: a, b, s2

        call profile(vix, c, ll, a, b, s2)
    end function displaced_profile_loglik

    pure subroutine profile(vix, c, ll, a, b, s2)
        real(dp), intent(in) :: vix(:), c
        real(dp), intent(out) :: ll, a, b, s2
        real(dp), parameter :: pi = 3.14159265358979323846_dp
        real(dp) :: x(size(vix)), mx, my, sxx, sxy
        integer :: n

        ll = -huge(1.0_dp)
        a = 0
        b = 0
        s2 = 0
        if (.not. all(vix > c)) return
        n = size(vix) - 1
        x = log(vix - c)
        mx = sum(x(:n))/n
        my = sum(x(2:))/n
        sxx = sum((x(:n) - mx)**2)
        sxy = sum((x(:n) - mx)*(x(2:) - my))
        if (.not. (sxx > 0)) return
        b = sxy/sxx
        a = my - b*mx
        s2 = sum((x(2:) - a - b*x(:n))**2)/n
        if (.not. (s2 > 0)) return
        ll = -0.5_dp*n*(log(2*pi) + log(s2) + 1) - sum(x(2:))
    end subroutine profile

    ! Mean m and variance s2 of ln(VIX_tau - c) given VIX_0.
    pure subroutine displaced_moments(p, vix0, tau, m, s2)
        type(displaced_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau
        real(dp), intent(out) :: m, s2
        real(dp) :: e

        e = exp(-p%kappa*tau)
        m = p%mu + (log(vix0 - p%c) - p%mu)*e
        if (p%kappa*tau > 1.0e-8_dp) then
            s2 = p%sigma**2*(1 - e*e)/(2*p%kappa)
        else
            s2 = p%sigma**2*tau
        end if
    end subroutine displaced_moments

    pure elemental real(dp) function displaced_future(p, vix0, tau) result(f)
        type(displaced_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau
        real(dp) :: m, s2

        call displaced_moments(p, vix0, tau, m, s2)
        f = p%c + exp(m + 0.5_dp*s2)
    end function displaced_future

    ! Undiscounted call on VIX_tau struck at k.
    pure elemental real(dp) function displaced_call(p, vix0, tau, k) result(v)
        type(displaced_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau, k
        real(dp) :: m, s2

        call displaced_moments(p, vix0, tau, m, s2)
        v = shifted_black(exp(m + 0.5_dp*s2), k - p%c, sqrt(s2))
    end function displaced_call

    pure elemental real(dp) function displaced_put(p, vix0, tau, k) result(v)
        type(displaced_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau, k

        v = displaced_call(p, vix0, tau, k) - (displaced_future(p, vix0, tau) - k)
    end function displaced_put

    ! Black call on the shifted future fc > 0 and shifted strike kc, total sd.
    pure real(dp) function shifted_black(fc, kc, sd) result(v)
        real(dp), intent(in) :: fc, kc, sd
        real(dp) :: d1

        if (kc <= 0) then
            v = fc - kc
        else if (sd <= 0) then
            v = max(fc - kc, 0.0_dp)
        else
            d1 = (log(fc/kc) + 0.5_dp*sd*sd)/sd
            v = fc*ncdf(d1) - kc*ncdf(d1 - sd)
        end if
    end function shifted_black

    pure elemental real(dp) function ncdf(x)
        real(dp), intent(in) :: x

        ncdf = 0.5_dp*erfc(-x/sqrt(2.0_dp))
    end function ncdf

    ! Shifted Black volatility of an undiscounted call price on a future F
    ! with floor c: the sigma_b with call = Black(F - c, K - c, sigma_b
    ! sqrt(tau)). NaN when the price is outside the no-arbitrage bounds or
    ! K <= c (no information on volatility).
    pure real(dp) function displaced_implied_vol(price, forward, strike, c, tau) result(vol)
        real(dp), intent(in) :: price, forward, strike, c, tau
        real(dp) :: fc, kc, lo, hi, mid
        integer :: it

        vol = ieee_value(0.0_dp, ieee_quiet_nan)
        fc = forward - c
        kc = strike - c
        if (.not. (fc > 0 .and. kc > 0 .and. tau > 0)) return
        if (.not. (price > max(fc - kc, 0.0_dp) .and. price < fc)) return
        lo = 0
        hi = 1
        do while (shifted_black(fc, kc, hi) < price)
            hi = 2*hi
            if (hi > 1.0e3_dp) return
        end do
        do it = 1, 200
            mid = 0.5_dp*(lo + hi)
            if (shifted_black(fc, kc, mid) < price) then
                lo = mid
            else
                hi = mid
            end if
            if (hi - lo < 1.0e-14_dp*hi) exit
        end do
        vol = 0.5_dp*(lo + hi)/sqrt(tau)
    end function displaced_implied_vol

    ! One day's futures fut(i) at tau(i) (years) and spot vix0, with c and
    ! sigma held: (kappa, mu) as described above, kappa in [0.01, 100].
    pure function displaced_fit_curve(vix0, tau, fut, c, sigma) result(out)
        real(dp), intent(in) :: vix0, tau(:), fut(:), c, sigma
        type(displaced_curve_result) :: out
        integer, parameter :: ng = 241
        real(dp), parameter :: g = 0.6180339887498949_dp
        real(dp) :: lk(ng), sse(ng), mu, a, b, x1, x2, f1, f2, nan
        integer :: i, best

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = displaced_curve_result(nan, nan, nan, qf_invalid)
        if (size(tau) < 2 .or. size(fut) /= size(tau)) return
        if (.not. (vix0 > c .and. all(fut > c) .and. all(tau > 0) .and. sigma >= 0)) return
        do i = 1, ng
            lk(i) = log(0.01_dp) + (log(100.0_dp) - log(0.01_dp))*(i - 1)/(ng - 1)
            call curve_sse(exp(lk(i)), mu, sse(i))
        end do
        best = minloc(sse, dim=1)
        a = lk(max(best - 1, 1))
        b = lk(min(best + 1, ng))
        x1 = b - g*(b - a)
        x2 = a + g*(b - a)
        call curve_sse(exp(x1), mu, f1)
        call curve_sse(exp(x2), mu, f2)
        do i = 1, 60
            if (f1 < f2) then
                b = x2
                x2 = x1
                f2 = f1
                x1 = b - g*(b - a)
                call curve_sse(exp(x1), mu, f1)
            else
                a = x1
                x1 = x2
                f1 = f2
                x2 = a + g*(b - a)
                call curve_sse(exp(x2), mu, f2)
            end if
        end do
        out%kappa = exp(0.5_dp*(a + b))
        call curve_sse(out%kappa, out%mu, out%rmse)
        out%rmse = sqrt(out%rmse/size(tau))
        out%status = qf_ok
    contains
        pure subroutine curve_sse(kappa, mu_out, s)
            real(dp), intent(in) :: kappa
            real(dp), intent(out) :: mu_out, s
            real(dp) :: e(size(tau)), w(size(tau)), y(size(tau)), v(size(tau)), x0
            type(displaced_vix) :: p

            x0 = log(vix0 - c)
            e = exp(-kappa*tau)
            v = sigma**2*(1 - e*e)/(2*kappa)
            w = 1 - e
            y = log(fut - c) - 0.5_dp*v - x0*e
            mu_out = sum(w*y)/sum(w*w)
            p = displaced_vix(c, kappa, mu_out, sigma)
            s = sum((displaced_future(p, vix0, tau) - fut)**2)
        end subroutine curve_sse
    end function displaced_fit_curve
end module qf_vix_displaced

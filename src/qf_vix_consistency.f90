! Model-free SPX / VIX consistency checks for one VIX expiry, and VVIX.
!
! With fv the SPX forward variance over [T, T + 30d] (E[VIX_T^2] = 1e4 fv),
! a quoted VIX future F and a strip of VIX options on the same expiry:
!   Jensen:      F <= 100 sqrt(fv).
!   Convexity:   Var(VIX_T) = 1e4 fv - F^2 (SPX and futures) must equal
!                Var(VIX_T) = 2 e^{rT} [int_0^K* P dK + int_K*^inf C dK] - (F - K*)^2
!                (VIX options), Carr-Wu. The difference is the convexity gap,
!                in points^2; vix_futures_replication solves the same identity
!                for F instead.
!   Parity:      the VIX options' parity forward should equal F.
!   Static arbitrage in the strip: calls nonincreasing with slope >= -df,
!                convex, above df (F - K)^+; puts mirrored.
! VVIX is the Cboe VIX methodology applied to VIX options (Cboe computes it
! that way): vix_term on the strip, and vix_constant_maturity across two
! expiries for the 30-day index.
module qf_vix_consistency
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_outside_bounds
    use qf_vix, only: vix_term_result, vix_term, vix_index_result, vix_constant_maturity, vix_term_30d
    use qf_vix_futures, only: vix_futures_result, vix_futures_replication, vix_forward_variance
    use qf_vix_term, only: vix_interpolated_variance
    implicit none
    private

    type, public :: vix_consistency_result
        real(dp) :: maturity
        real(dp) :: forward_variance     ! SPX, over [T, T + horizon]
        real(dp) :: upper_bound          ! 100 sqrt(forward_variance)
        real(dp) :: quoted               ! quoted VIX future
        real(dp) :: parity_forward       ! from the VIX options
        real(dp) :: replicated           ! future implied by fv and the options
        real(dp) :: spx_vix_variance     ! 1e4 fv - quoted^2, points^2
        real(dp) :: option_vix_variance  ! from the strip around the quoted future
        real(dp) :: convexity_gap        ! spx_vix_variance - option_vix_variance
        real(dp) :: vvix_variance        ! Cboe term variance of the strip
        real(dp) :: vvix                 ! 100 sqrt(vvix_variance)
        integer :: violations            ! static-arbitrage violations in the strip
        logical :: bound_violated        ! quoted > upper_bound
        integer :: status
    end type vix_consistency_result

    public :: vix_consistency, spx_forward_variance, vix_strip_violations, vvix_term, vvix_index
contains
    ! Annualized SPX forward variance over [T, T + horizon] from term
    ! variances (vix_term), interpolating total variance linearly.
    pure subroutine spx_forward_variance(term_years, term_variance, maturity, fv, status, horizon)
        real(dp), intent(in) :: term_years(:), term_variance(:), maturity
        real(dp), intent(out) :: fv
        integer, intent(out) :: status
        real(dp), intent(in), optional :: horizon
        real(dp) :: tau, v1, v2
        integer :: s1, s2

        fv = ieee_value(0.0_dp, ieee_quiet_nan)
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        status = qf_invalid
        if (.not. (ieee_is_finite(maturity) .and. maturity > 0 .and. ieee_is_finite(tau) .and. tau > 0)) return
        call vix_interpolated_variance(term_years, term_variance, maturity, v1, s1)
        call vix_interpolated_variance(term_years, term_variance, maturity + tau, v2, s2)
        status = max(s1, s2)
        if (status /= qf_ok) return
        fv = vix_forward_variance(maturity, v1, maturity + tau, v2)
    end subroutine spx_forward_variance

    ! All checks for one expiry. Strikes strictly increase; premiums are present
    ! values in index points, a call and a put at every strike. status is
    ! qf_outside_bounds when an implied variance is negative (inconsistent
    ! inputs; values are still returned).
    pure function vix_consistency(forward_variance, maturity, rate, quoted, strike, call, put) result(out)
        real(dp), intent(in) :: forward_variance, maturity, rate, quoted, strike(:), call(:), put(:)
        type(vix_consistency_result) :: out
        type(vix_futures_result) :: rep
        type(vix_term_result) :: vv
        real(dp) :: nan

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = vix_consistency_result(maturity, forward_variance, nan, quoted, nan, nan, nan, nan, nan, nan, nan, &
            -1, .false., qf_invalid)
        if (.not. (ieee_is_finite(quoted) .and. quoted > 0)) return
        rep = vix_futures_replication(forward_variance, maturity, rate, strike, call, put)
        if (rep%status == qf_invalid) return
        out%upper_bound = rep%upper_bound
        out%parity_forward = rep%parity_forward
        out%replicated = rep%price
        out%spx_vix_variance = 1.0e4_dp*forward_variance - quoted**2
        ! strip_sum is discounted; the identity needs exp(rT) times it.
        out%option_vix_variance = 2*exp(rate*maturity)*rep%strip_sum - (quoted - rep%split_strike)**2
        out%convexity_gap = out%spx_vix_variance - out%option_vix_variance
        out%bound_violated = quoted > out%upper_bound
        out%violations = vix_strip_violations(maturity, rate, rep%parity_forward, strike, call, put)
        vv = vvix_term(maturity, rate, strike, call, put)
        out%vvix_variance = vv%variance
        out%vvix = vv%index
        out%status = qf_ok
        if (out%spx_vix_variance < 0 .or. out%option_vix_variance < 0) out%status = qf_outside_bounds
    end function vix_consistency

    ! Static-arbitrage violations in a strip of calls and puts on one expiry,
    ! with forward F: calls must be nonincreasing with slope >= -df, convex, and
    ! >= df (F - K)^+; puts nondecreasing with slope <= df, convex, and
    ! >= df (K - F)^+. Each failed inequality counts once; the tolerance is
    ! 1e-10 of max(F, K_max) to absorb rounding of quoted prices.
    pure integer function vix_strip_violations(maturity, rate, forward, strike, call, put) result(count)
        real(dp), intent(in) :: maturity, rate, forward, strike(:), call(:), put(:)
        real(dp) :: df, tol, s1, s2
        integer :: n, i

        count = -1
        n = size(strike)
        if (n < 2 .or. size(call) /= n .or. size(put) /= n) return
        if (.not. all(ieee_is_finite([maturity, rate, forward]))) return
        if (.not. (all(ieee_is_finite(strike)) .and. all(ieee_is_finite(call)) .and. all(ieee_is_finite(put)))) return
        if (any(strike(2:) <= strike(:n-1))) return
        df = exp(-rate*maturity)
        tol = 1.0e-10_dp*max(abs(forward), strike(n))
        count = 0
        do i = 1, n
            if (call(i) < df*max(forward - strike(i), 0.0_dp) - tol) count = count + 1
            if (put(i) < df*max(strike(i) - forward, 0.0_dp) - tol) count = count + 1
        end do
        do i = 1, n - 1
            s1 = (call(i+1) - call(i))/(strike(i+1) - strike(i))
            if (s1 > tol .or. s1 < -df - tol) count = count + 1
            s1 = (put(i+1) - put(i))/(strike(i+1) - strike(i))
            if (s1 < -tol .or. s1 > df + tol) count = count + 1
        end do
        do i = 2, n - 1
            s1 = (call(i) - call(i-1))/(strike(i) - strike(i-1))
            s2 = (call(i+1) - call(i))/(strike(i+1) - strike(i))
            if (s2 < s1 - tol) count = count + 1
            s1 = (put(i) - put(i-1))/(strike(i) - strike(i-1))
            s2 = (put(i+1) - put(i))/(strike(i+1) - strike(i))
            if (s2 < s1 - tol) count = count + 1
        end do
    end function vix_strip_violations

    ! Cboe term variance of a VIX option strip (mid prices).
    pure function vvix_term(maturity, rate, strike, call, put) result(res)
        real(dp), intent(in) :: maturity, rate, strike(:), call(:), put(:)
        type(vix_term_result) :: res

        res = vix_term(maturity, rate, strike, call, call, put, put)
    end function vvix_term

    ! 30-day VVIX from two expiries' term variances (t1 < t2).
    pure function vvix_index(t1, variance1, t2, variance2) result(res)
        real(dp), intent(in) :: t1, variance1, t2, variance2
        type(vix_index_result) :: res

        res = vix_constant_maturity(t1, variance1, t2, variance2, vix_term_30d)
    end function vvix_index
end module qf_vix_consistency

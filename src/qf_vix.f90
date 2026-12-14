! Cboe VIX methodology: model-free variance from one expiry's bid/ask quotes,
! and constant-maturity interpolation between a near and a next term.
! Follows the Cboe Volatility Index Mathematics Methodology, sections 3(a)-(b).
module qf_vix
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_outside_bounds
    implicit none
    private
    ! Minutes in a 365-day year, and the 30-day VIX constant maturity in years.
    real(dp), parameter, public :: vix_minutes_per_year = 525600.0_dp
    real(dp), parameter, public :: vix_term_30d = 43200.0_dp/525600.0_dp

    type, public :: vix_term_result
        real(dp) :: forward, atm_strike, k0
        real(dp) :: strip_sum          ! sum of dK/K^2 exp(RT) Q(K)
        real(dp) :: forward_correction ! (1/T) (F/K0 - 1)^2
        real(dp) :: variance           ! (2/T) strip_sum - forward_correction
        real(dp) :: index              ! 100 sqrt(variance)
        integer :: n_put, n_call, status
    end type vix_term_result

    type, public :: vix_index_result
        real(dp) :: variance, index
        integer :: status
    end type vix_index_result

    public :: vix_years, vix_term, vix_term_contributions, vix_constant_maturity
contains
    ! Time in years from minutes to expiry, rounded down to whole minutes.
    pure elemental function vix_years(minutes) result(t)
        real(dp), intent(in) :: minutes
        real(dp) :: t

        t = floor(minutes)/vix_minutes_per_year
    end function vix_years

    ! One term. Strikes strictly increase; each strike has a call and a put quote.
    ! A NaN bid or ask marks a null quote. On return, contribution(i) is the
    ! summand dK/K^2 exp(RT) Q(K) for strike i (the combined put/call value at K0)
    ! and delta_k(i) its strike interval, both zero for strikes not selected.
    pure subroutine vix_term_contributions(maturity, rate, strike, call_bid, call_ask, put_bid, put_ask, &
            contribution, delta_k, res)
        real(dp), intent(in) :: maturity, rate, strike(:), call_bid(:), call_ask(:), put_bid(:), put_ask(:)
        real(dp), intent(out) :: contribution(:), delta_k(:)
        type(vix_term_result), intent(out) :: res
        real(dp) :: nan, growth, best, diff, tol, q
        real(dp), dimension(size(strike)) :: call_mid, put_mid
        logical, dimension(size(strike)) :: call_null, put_null
        integer :: sel(size(strike)), n, i, i0, atm, nsel, zeros, j, k

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        res = vix_term_result(nan, nan, nan, nan, nan, nan, nan, 0, 0, qf_invalid)
        contribution = nan
        delta_k = nan
        n = size(strike)
        if (n < 3 .or. size(contribution) /= n .or. size(delta_k) /= n) return
        if (size(call_bid) /= n .or. size(call_ask) /= n .or. size(put_bid) /= n .or. size(put_ask) /= n) return
        if (.not. all(ieee_is_finite([maturity, rate]))) return
        ! Conservative numeric domain, not product restrictions.
        if (maturity < 1.0e-12_dp .or. maturity > 1.0e4_dp .or. abs(rate*maturity) > 50.0_dp) return
        if (.not. all(ieee_is_finite(strike))) return
        if (any(strike < 1.0e-100_dp) .or. any(strike > 1.0e100_dp)) return
        if (any(strike(2:) <= strike(:n-1))) return
        call_null = ieee_is_nan(call_bid) .or. ieee_is_nan(call_ask)
        put_null = ieee_is_nan(put_bid) .or. ieee_is_nan(put_ask)
        if (.not. quotes_ok(call_bid, call_ask, call_null) .or. .not. quotes_ok(put_bid, put_ask, put_null)) return
        call_mid = 0.5_dp*(call_bid + call_ask)
        put_mid = 0.5_dp*(put_bid + put_ask)
        growth = exp(rate*maturity)

        ! ATM strike: smallest |C - P| over non-null, uncrossed pairs; ties go
        ! to the lowest strike. The tolerance absorbs binary rounding of decimal mids.
        atm = 0
        best = huge(1.0_dp)
        do i = 1, n
            if (call_null(i) .or. put_null(i)) cycle
            if (call_bid(i) > call_ask(i) .or. put_bid(i) > put_ask(i)) cycle
            diff = abs(call_mid(i) - put_mid(i))
            if (atm == 0) then
                tol = 0.0_dp
            else
                tol = 16*epsilon(1.0_dp)*max(call_mid(i), put_mid(i), call_mid(atm), put_mid(atm))
            end if
            if (diff < best - tol) then
                best = diff
                atm = i
            end if
        end do
        if (atm == 0) return
        res%atm_strike = strike(atm)
        res%forward = strike(atm) + growth*(call_mid(atm) - put_mid(atm))
        if (.not. ieee_is_finite(res%forward)) return

        ! K0: the strike equal to or immediately below F; its quotes must be usable.
        i0 = 0
        do i = 1, n
            if (strike(i) <= res%forward) i0 = i
        end do
        if (i0 == 0) return
        if (call_null(i0) .or. put_null(i0)) return
        if (call_bid(i0) > call_ask(i0) .or. put_bid(i0) > put_ask(i0)) return
        res%k0 = strike(i0)

        ! Out-of-the-money puts below K0, stopping after two consecutive zero quotes.
        ! Null quotes are removed first, so they neither count nor break a run.
        nsel = 0
        zeros = 0
        do i = i0 - 1, 1, -1
            if (put_null(i)) cycle
            if (put_bid(i) == 0.0_dp .or. put_ask(i) == 0.0_dp) then
                zeros = zeros + 1
                if (zeros == 2) exit
                cycle
            end if
            zeros = 0
            nsel = nsel + 1
            sel(nsel) = i
        end do
        res%n_put = nsel
        sel(1:nsel) = sel(nsel:1:-1)
        nsel = nsel + 1
        sel(nsel) = i0
        zeros = 0
        do i = i0 + 1, n
            if (call_null(i)) cycle
            if (call_bid(i) == 0.0_dp .or. call_ask(i) == 0.0_dp) then
                zeros = zeros + 1
                if (zeros == 2) exit
                cycle
            end if
            zeros = 0
            nsel = nsel + 1
            sel(nsel) = i
        end do
        res%n_call = nsel - res%n_put - 1
        if (res%n_put == 0 .or. res%n_call == 0) return

        contribution = 0.0_dp
        delta_k = 0.0_dp
        do j = 1, nsel
            k = sel(j)
            if (j == 1) then
                delta_k(k) = strike(sel(2)) - strike(k)
            else if (j == nsel) then
                delta_k(k) = strike(k) - strike(sel(nsel-1))
            else
                delta_k(k) = 0.5_dp*(strike(sel(j+1)) - strike(sel(j-1)))
            end if
            if (k < i0) then
                q = put_mid(k)
            else if (k > i0) then
                q = call_mid(k)
            else
                q = 0.5_dp*(put_mid(k) + call_mid(k))
            end if
            contribution(k) = delta_k(k)/strike(k)**2*growth*q
        end do
        res%strip_sum = sum(contribution)
        res%forward_correction = (res%forward/res%k0 - 1.0_dp)**2/maturity
        res%variance = 2.0_dp*res%strip_sum/maturity - res%forward_correction
        if (res%variance >= 0.0_dp) then
            res%index = 100.0_dp*sqrt(res%variance)
            res%status = qf_ok
        else
            res%status = qf_outside_bounds
        end if
    end subroutine vix_term_contributions

    pure function vix_term(maturity, rate, strike, call_bid, call_ask, put_bid, put_ask) result(res)
        real(dp), intent(in) :: maturity, rate, strike(:), call_bid(:), call_ask(:), put_bid(:), put_ask(:)
        type(vix_term_result) :: res
        real(dp), dimension(size(strike)) :: contribution, delta_k

        call vix_term_contributions(maturity, rate, strike, call_bid, call_ask, put_bid, put_ask, &
            contribution, delta_k, res)
    end function vix_term

    ! Constant-maturity index from near (t1) and next (t2) term variances; times in
    ! years (vix_years of the minute counts). t_cm outside [t1, t2] extrapolates.
    pure function vix_constant_maturity(t1, variance1, t2, variance2, t_cm) result(res)
        real(dp), intent(in) :: t1, variance1, t2, variance2, t_cm
        type(vix_index_result) :: res
        real(dp) :: w1, w2

        res = vix_index_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (.not. all(ieee_is_finite([t1, variance1, t2, variance2, t_cm]))) return
        if (t1 <= 0.0_dp .or. t_cm <= 0.0_dp .or. t2 <= t1) return
        w1 = (t2 - t_cm)/(t2 - t1)
        w2 = (t_cm - t1)/(t2 - t1)
        res%variance = (t1*variance1*w1 + t2*variance2*w2)/t_cm
        if (res%variance >= 0.0_dp) then
            res%index = 100.0_dp*sqrt(res%variance)
            res%status = qf_ok
        else
            res%status = qf_outside_bounds
        end if
    end function vix_constant_maturity

    ! Non-null quotes must be finite, nonnegative and bounded. Crossed quotes
    ! are allowed here; they only disqualify a strike as ATM or K0.
    pure logical function quotes_ok(bid, ask, is_null)
        real(dp), intent(in) :: bid(:), ask(:)
        logical, intent(in) :: is_null(:)

        quotes_ok = .not. any(.not. is_null .and. (.not. ieee_is_finite(bid) .or. .not. ieee_is_finite(ask)))
        if (.not. quotes_ok) return
        quotes_ok = .not. any(.not. is_null .and. (bid < 0.0_dp .or. ask < 0.0_dp .or. &
            bid > 1.0e100_dp .or. ask > 1.0e100_dp))
    end function quotes_ok
end module qf_vix

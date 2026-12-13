! ArithmeticAPOPathPricer and geometric-control approach adapted from QuantLib 1.44.
! Copyright (C) 2000-2003 RiskMap srl; 2003-2004 Ferdinando Ametrano.
! See licenses/quantlib-arithmetic-average.txt.
module qf_futures_average
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put, qf_ill_conditioned, black_price
    use qf_dates, only: valid_day, actual_365_fixed
    use qf_mc_random, only: counter_normal, mc_seed_limit
    use qf_futures_market, only: futures_option_market, futures_option_terms, futures_premium_style, futures_daily_margin
    implicit none
    private
    public :: futures_average_strip, arithmetic_average_payoff
    public :: futures_option_market, futures_premium_style, futures_daily_margin
    type, public :: futures_average_result
        real(dp) :: price, standard_error
        integer :: status
        logical :: analytic
    end type futures_average_result
contains
    ! Future path contains only actual fixings, not a synthetic time-zero node.
    pure function arithmetic_average_payoff(fixings, running_sum, past_fixings, side, strike, discount) result(premium)
        real(dp), intent(in) :: fixings(:), running_sum, strike, discount
        integer, intent(in) :: past_fixings, side
        real(dp) :: premium
        integer(int64) :: n

        premium = ieee_value(0.0_dp,ieee_quiet_nan)
        n = int(size(fixings),int64)+past_fixings
        if (n <= 0 .or. past_fixings < 0 .or. (side /= qf_call .and. side /= qf_put)) return
        if (.not. all(ieee_is_finite([fixings,running_sum,strike,discount]))) return
        if (discount <= 0 .or. discount > 1.0e12_dp .or. abs(strike) > 1.0e12_dp) return
        if (any(abs(fixings) > 1.0e12_dp) .or. abs(running_sum) > 1.0e22_dp) return
        if (past_fixings == 0 .and. running_sum /= 0.0_dp) return
        premium = discount*max(0.0_dp,side*((running_sum+sum(fixings))/real(n,dp)-strike))
    end function arithmetic_average_payoff

    pure subroutine futures_average_strip(market, vol, fixing_days, running_sum, past_fixings, &
                                           side, strike, pairs, seed, geometric_control, out)
        type(futures_option_market), intent(in) :: market
        real(dp), intent(in) :: vol, running_sum, strike(:)
        integer, intent(in) :: fixing_days(:), past_fixings, side(:), pairs
        integer(int64), intent(in) :: seed
        logical, intent(in) :: geometric_control
        type(futures_average_result), intent(out) :: out(:)
        real(dp) :: moments(size(out)), m2(size(out)), mu(size(out)), known(size(out)), k(size(out))
        real(dp) :: dt(size(fixing_days)), drift(size(fixing_days)), sd(size(fixing_days))
        integer :: otm(size(out))
        logical :: active(size(out))
        integer :: n, m, start, j, i, p, status
        real(dp) :: nan, t, df, f, a, g, gp, gm, ap, am, lp, lm, step, z, last, base, cash
        real(dp) :: gvar, gmean_t, gfwd, u, weight, premium, intrinsic

        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out = futures_average_result(nan,nan,qf_invalid,.false.)
        call futures_option_terms(market,t,df,status)
        if (status /= qf_ok .and. market%valuation_day /= market%option_expiry_day) return
        if (status == qf_invalid) return
        if (.not. all(ieee_is_finite([vol,running_sum]))) return
        f = market%futures_price
        if (f < 1.0e-12_dp .or. f > 1.0e12_dp .or. vol < 0 .or. vol > 10) return
        if (past_fixings < 0 .or. past_fixings > 1000000 .or. abs(running_sum) > 1.0e18_dp) return
        if (past_fixings == 0 .and. running_sum /= 0.0_dp) return
        m = size(fixing_days)
        n = m+past_fixings
        if (m > 1024 .or. n < 1 .or. size(out) /= size(side) .or. size(out) /= size(strike)) return
        if (size(out) < 1 .or. size(out) > 4096) return
        if (any(fixing_days < market%valuation_day) .or. any(fixing_days > market%option_expiry_day)) return
        if (any(fixing_days(2:m) <= fixing_days(1:m-1))) return
        if (pairs < 2 .or. pairs > 2000000 .or. seed < 1 .or. seed >= mc_seed_limit) return
        if (int(pairs,int64)*(m+size(out)) > 1000000000_int64) return
        if (m > 0) then
            if (vol*sqrt(actual_365_fixed(market%valuation_day,fixing_days(m))) > 8.0_dp) return
        end if

        base = running_sum
        start = 1
        if (m > 0) then
            if (fixing_days(1) == market%valuation_day) then
                start = 2
                base = base+f
            end if
        end if
        m = m-start+1
        cash = base/n
        weight = real(m,dp)/n
        active = .false.
        last = 0
        gmean_t = 0
        gvar = 0
        do i = 1, m
            t = actual_365_fixed(market%valuation_day,fixing_days(start+i-1))
            dt(i) = t-last
            last = t
            gmean_t = gmean_t+t/m
            gvar = gvar+dt(i)*(real(m-i+1,dp)/m)**2
        end do
        sd(:m) = vol*sqrt(dt(:m))
        drift(:m) = -0.5_dp*sd(:m)**2
        gfwd = f*exp(0.5_dp*vol**2*(gvar-gmean_t))
        gvar = vol*sqrt(gvar)

        do j = 1, size(out)
            if (.not. ieee_is_finite(strike(j))) cycle
            if (abs(strike(j)) > 1.0e12_dp .or. (side(j) /= qf_call .and. side(j) /= qf_put)) cycle
            if (m == 0 .or. vol == 0.0_dp .or. strike(j) <= cash) then
                premium = df*max(0.0_dp,side(j)*((cash-strike(j))+weight*f))
                out(j) = futures_average_result(premium,0.0_dp,qf_ok,.true.)
                cycle
            end if
            k(j) = (strike(j)-cash)/weight
            if (k(j) < 1.0e-100_dp) then
                premium = df*weight*max(0.0_dp,side(j)*(f-k(j)))
                out(j) = futures_average_result(premium,0.0_dp,qf_ok,.true.)
                cycle
            end if
            if (m == 1) then
                premium = df*weight*black_price(side(j),f,k(j),1.0_dp,sd(1))
                out(j) = futures_average_result(premium,0.0_dp,qf_ok,.true.)
                cycle
            end if
            active(j) = .true.
            otm(j) = merge(qf_call,qf_put,k(j)>=f)
            intrinsic = max(0.0_dp,side(j)*(f-k(j)))
            known(j) = intrinsic
            if (geometric_control) known(j) = known(j)+black_price(otm(j),gfwd,k(j),1.0_dp,gvar)
        end do
        if (.not. any(active)) return

        moments = 0
        m2 = 0
        do p = 1, pairs
            lp = 0
            lm = 0
            ap = 0
            am = 0
            gp = 0
            gm = 0
            do i = 1, m
                z = counter_normal(int(p-1,int64),1700000_int64+i,seed)
                step = sd(i)*z
                lp = lp+drift(i)+step
                lm = lm+drift(i)-step
                ap = ap+exp(lp)
                am = am+exp(lm)
                gp = gp+lp
                gm = gm+lm
            end do
            ap = (ap/m)*f
            am = (am/m)*f
            g = 0
            a = 0
            if (geometric_control) then
                g = exp(gp/m)*f
                a = exp(gm/m)*f
            end if
            do j = 1, size(out)
                if (.not. active(j)) cycle
                u = (max(0.0_dp,otm(j)*(ap-k(j)))+max(0.0_dp,otm(j)*(am-k(j))))*0.5_dp
                if (geometric_control) u = u-(max(0.0_dp,otm(j)*(g-k(j)))+max(0.0_dp,otm(j)*(a-k(j))))*0.5_dp
                mu(j) = u-moments(j)
                moments(j) = moments(j)+mu(j)/p
                m2(j) = m2(j)+mu(j)*(u-moments(j))
            end do
        end do
        do j = 1, size(out)
            if (.not. active(j)) cycle
            premium = df*weight*(known(j)+moments(j))
            status = qf_ok
            if (m2(j) <= 0 .or. premium < 0.0_dp) status = qf_ill_conditioned
            out(j) = futures_average_result(premium,df*weight*sqrt(max(0.0_dp,m2(j))/(real(pairs,dp)*(pairs-1))), &
                                            status,.false.)
        end do
    end subroutine futures_average_strip
end module qf_futures_average

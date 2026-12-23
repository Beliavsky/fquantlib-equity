! Options on commodity futures under the Gaussian factor models of
! qf_commodity_nf (N factors, stochastic seasonal, seasonal volatility) and
! qf_commodity_pair (two commodities).
!
! In these models ln F(s, T) is Gaussian, with dynamics under Q
!   d ln F(s, T) = sum_i e^{-k_i (T - s)} sigma_i sqrt(v(s)) dW_i
!                  + e^{-kappa_s (T - s)} sigma_s (cos 2 pi t_del dW_c + sin 2 pi t_del dW_s),
! (v the seasonal variance multiplier, 1 without seasonal volatility), so at
! the option expiry t_e <= T the log futures prices of any two contracts are
! jointly normal, each with mean ln F(t, T) - var/2, and
!   cov(ln F(t_e, T1), ln F(t_e, T2))
!     = sum_ij sigma_i sigma_j rho_ij e^{-k_i (T1 - t_e)} e^{-k_j (T2 - t_e)} V_{k_i + k_j}(t, t_e)
!       + sigma_s^2 cos(2 pi (t_del1 - t_del2)) e^{-kappa_s (T1 - t_e)} e^{-kappa_s (T2 - t_e)} B_{2 kappa_s}(t_e - t),
! with V_k(t, t_e) = int_t^t_e e^{-k (t_e - u)} v(u) du (cnf_vint). The
! covariance is the same under P and Q (the risk premia shift only means).
! A European option on one contract is then Black's formula with total
! standard deviation sqrt(var) (implied volatility sqrt(var/(t_e - t))), and
! a spread option (w1 F1 - w2 F2 - K)^+ on two jointly lognormal futures is
! priced exactly by one-dimensional quadrature (quadrature_spread_value of
! qf_futures_spread), with Kirk's approximation for comparison. The
! calendar-spread correlation falls with the gap between the maturities
! and, with the stochastic seasonal, with the gap in delivery season.
! Prices are in futures price units times the discount factor df to the
! payment date (df = 1 for daily-margined options).
module qf_commodity_options
    use qf_equity, only: dp, black_price, qf_ok
    use qf_schwartz97, only: s97_b
    use qf_commodity_nf, only: cnf_params, cnf_vint, cnf_log_futures
    use qf_commodity_pair, only: cp_params, cp_nfactors, cp_loading, cp_measurement
    use qf_futures_spread, only: kirk_price, quadrature_spread_value, kirk_spread_result, &
        quadrature_spread_result
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    private

    real(dp), parameter :: twopi = 6.283185307179586477_dp

    type, public :: cno_spread_result
        real(dp) :: price = 0                    ! exact (quadrature)
        real(dp) :: kirk = 0                     ! Kirk's approximation
        real(dp) :: f1 = 0, f2 = 0               ! weighted futures prices w1 F1, w2 F2
        real(dp) :: sd1 = 0, sd2 = 0, rho = 0    ! total s.d.s of ln F1, ln F2 and their correlation
        integer :: status = qf_ok
    end type cno_spread_result

    public :: cno_cov, cno_option, cno_implied_vol, cno_spread, cpo_cov, cpo_spread

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    ! covariance at expiry te of ln F(te, T1) and ln F(te, T2) seen from t
    ! (T1, T2 absolute maturities, tdel1, tdel2 delivery times); cno_cov(..,
    ! T, tdel, T, tdel) is the variance
    pure real(dp) function cno_cov(p, t, te, t1, tdel1, t2, tdel2) result(c)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: t, te, t1, tdel1, t2, tdel2
        integer :: i, j

        c = 0
        if (te <= t) return
        do i = 1, p%n
            do j = 1, p%n
                c = c + p%sigma(i)*p%sigma(j)*p%corr(i, j)*exp(-p%kappa(i)*(t1 - te) - p%kappa(j)*(t2 - te)) &
                    *cnf_vint(p, p%kappa(i) + p%kappa(j), t, te)
            end do
        end do
        if (p%sseas) c = c + p%sigma_s**2*cos(twopi*(tdel1 - tdel2))*exp(-p%kappa_s*(t1 - te + t2 - te)) &
            *s97_b(2*p%kappa_s, te - t)
    end function cno_cov

    ! Black implied volatility of the model: sqrt(var/(te - t))
    pure real(dp) function cno_implied_vol(p, t, te, tfut, tdel) result(vol)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: t, te, tfut, tdel

        vol = nan()
        if (te > t .and. te <= tfut) vol = sqrt(max(cno_cov(p, t, te, tfut, tdel, tfut, tdel), 0.0_dp)/(te - t))
    end function cno_implied_vol

    ! European option (side qf_call or qf_put) expiring at te on the contract
    ! maturing at tfut (delivery tdel), with state x at time t: the model
    ! futures price F = exp(cnf_log_futures) unless fut (a quoted price) is
    ! given. NaN if te > tfut.
    pure real(dp) function cno_option(p, x, t, te, tfut, tdel, side, strike, df, fut) result(price)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: x(:), t, te, tfut, tdel, strike, df
        integer, intent(in) :: side
        real(dp), intent(in), optional :: fut
        real(dp) :: f

        price = nan()
        if (te > tfut .or. te < t) return
        if (present(fut)) then
            f = fut
        else
            f = exp(cnf_log_futures(p, x, tfut - t, tdel, t))
        end if
        price = black_price(side, f, strike, df, sqrt(max(cno_cov(p, t, te, tfut, tdel, tfut, tdel), 0.0_dp)))
    end function cno_option

    ! Spread option on (w1 F1 - w2 F2 - strike) expiring at te <= min(T1, T2)
    ! on two contracts of the commodity (a calendar spread), state x at t.
    ! fut1, fut2 (quoted, unweighted futures prices) replace the model prices.
    pure function cno_spread(p, x, t, te, t1, tdel1, t2, tdel2, side, strike, df, w1, w2, fut1, fut2) result(r)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: x(:), t, te, t1, tdel1, t2, tdel2, strike, df, w1, w2
        integer, intent(in) :: side
        real(dp), intent(in), optional :: fut1, fut2
        type(cno_spread_result) :: r
        real(dp) :: v1, v2, c12, f1, f2

        if (te > min(t1, t2) .or. te < t) then
            r%price = nan()
            r%kirk = nan()
            return
        end if
        v1 = cno_cov(p, t, te, t1, tdel1, t1, tdel1)
        v2 = cno_cov(p, t, te, t2, tdel2, t2, tdel2)
        c12 = cno_cov(p, t, te, t1, tdel1, t2, tdel2)
        if (present(fut1)) then
            f1 = fut1
        else
            f1 = exp(cnf_log_futures(p, x, t1 - t, tdel1, t))
        end if
        if (present(fut2)) then
            f2 = fut2
        else
            f2 = exp(cnf_log_futures(p, x, t2 - t, tdel2, t))
        end if
        r = spread_value(w1*f1, w2*f2, v1, v2, c12, side, strike, df)
    end function cno_spread

    pure function spread_value(f1, f2, v1, v2, c12, side, strike, df) result(r)
        real(dp), intent(in) :: f1, f2, v1, v2, c12, strike, df
        integer, intent(in) :: side
        type(cno_spread_result) :: r
        type(quadrature_spread_result) :: q
        type(kirk_spread_result) :: k

        r%f1 = f1
        r%f2 = f2
        r%sd1 = sqrt(max(v1, 0.0_dp))
        r%sd2 = sqrt(max(v2, 0.0_dp))
        r%rho = 0
        if (r%sd1 > 0 .and. r%sd2 > 0) r%rho = max(-1.0_dp, min(1.0_dp, c12/(r%sd1*r%sd2)))
        q = quadrature_spread_value(f1, f2, df, r%sd1, r%sd2, r%rho, side, strike, qf_ok)
        k = kirk_price(f1, f2, df, r%sd1, r%sd2, r%rho, side, strike, qf_ok)
        r%price = q%price
        r%status = q%status
        r%kirk = k%price
    end function spread_value

    ! Pair model: covariance at expiry te of ln F_c1(te, T1) and ln F_c2(te, T2)
    ! (commodities c1, c2 in 1 = A, 2 = B), seen from t
    pure real(dp) function cpo_cov(p, t, te, c1, t1, c2, t2) result(c)
        type(cp_params), intent(in) :: p
        real(dp), intent(in) :: t, te, t1, t2
        integer, intent(in) :: c1, c2
        integer :: k, l, kk

        c = 0
        if (te <= t) return
        kk = cp_nfactors(p)
        do k = 1, kk
            do l = 1, kk
                c = c + cp_loading(p, c1, k)*cp_loading(p, c2, l)*p%sigma(k)*p%sigma(l)*p%corr(k, l) &
                    *exp(-p%kappa(k)*(t1 - te) - p%kappa(l)*(t2 - te))*s97_b(p%kappa(k) + p%kappa(l), te - t)
            end do
        end do
    end function cpo_cov

    ! Pair model spread option on (w1 F_c1(T1) - w2 F_c2(T2) - strike), e.g.
    ! a crack spread 0.42 F_HO - F_CL with HO in cents per gallon and CL in
    ! dollars per barrel, expiring at te <= min(T1, T2), state x at t
    ! fut1, fut2 (quoted, unweighted futures prices) replace the model prices.
    pure function cpo_spread(p, x, t, te, c1, t1, tdel1, c2, t2, tdel2, side, strike, df, w1, w2, fut1, fut2) result(r)
        type(cp_params), intent(in) :: p
        real(dp), intent(in) :: x(:), t, te, t1, tdel1, t2, tdel2, strike, df, w1, w2
        integer, intent(in) :: c1, c2, side
        real(dp), intent(in), optional :: fut1, fut2
        type(cno_spread_result) :: r
        real(dp) :: d, z(6), f1, f2
        integer :: kk

        if (te > min(t1, t2) .or. te < t) then
            r%price = nan()
            r%kirk = nan()
            return
        end if
        kk = cp_nfactors(p)
        call cp_measurement(p, c1, t1 - t, tdel1, d, z(1:kk))
        f1 = w1*exp(d + dot_product(z(1:kk), x(1:kk)))
        if (present(fut1)) f1 = w1*fut1
        call cp_measurement(p, c2, t2 - t, tdel2, d, z(1:kk))
        f2 = w2*exp(d + dot_product(z(1:kk), x(1:kk)))
        if (present(fut2)) f2 = w2*fut2
        r = spread_value(f1, f2, cpo_cov(p, t, te, c1, t1, c1, t1), cpo_cov(p, t, te, c2, t2, c2, t2), &
            cpo_cov(p, t, te, c1, t1, c2, t2), side, strike, df)
    end function cpo_spread
end module qf_commodity_options

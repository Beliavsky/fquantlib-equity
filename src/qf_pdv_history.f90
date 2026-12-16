! Fitting the Guyon-Lekeufack path-dependent volatility model (qf_pdv) to a
! history of daily index returns, alone or with implied-volatility indices
! (VIX1D, VIX9D, VIX, VIX3M, VIX6M) and the volatility of VIX (VVIX).
!
! The daily model, one step of dt years (dt = 1/252) per trading day, as in
! the paper: sigma_t = clip(beta0 + beta1 R1 + beta2 sqrt(R2)) from the state
! before day t, the return r_t = sigma_t sqrt(dt) z_t, then
!   R1,j <- e^{-lambda1,j dt} R1,j + (1 - e^{-lambda1,j dt})/dt r_t,
!   R2,j <- e^{-lambda2,j dt} R2,j + (1 - e^{-lambda2,j dt}) r_t^2/dt.
! (pdv_with_history applies the same recursion.) Squared returns, not
! sigma^2, drive R2, so the filter on data and the simulation are the same
! recursion. The first warmup days only build the state from the start
! model's state; the fit uses the days after.
!
! Three fits, all by BFGS (qf_bfgs) over unconstrained coordinates:
!   pdv_fit_returns   Gaussian quasi-likelihood of the returns, r_t ~
!                     N(0, sigma_t^2 dt): real-world (P) parameters.
!   pdv_fit_vix       least squares on log implied-volatility indices, the
!                     model value at close t a function of the state after
!                     day t:
!       direct: 100 sigma_{t+1}, the paper's regression of VIX on the
!               features (one tenor makes sense);
!       model:  100 sqrt(E[mean of sigma^2 over the next m days]), the
!               expected variance over the tenor (m = tenor in calendar days
!               x 252/365, at least 1), by Monte Carlo of the daily model from
!               each day's state with antithetic pairs and fixed random
!               numbers. Implied indices are risk-neutral, so this fit gives
!               pricing-measure parameters; the variance risk premium shows
!               up in beta0 and beta2.
!       with VVIX (model mode): also least squares on log VVIX, the model
!               value the log-contract volatility of the model's 30-day VIX
!               over 30 days (pdv_vvix_series, nested Monte Carlo with a
!               regression for the inner expectation). VVIX pins down the
!               volatility of volatility, which the VIX levels leave loose.
! Coordinates: beta0 = e^{p1}, beta1 = p2, beta2 = e^{p3}, lambda1,1 = e^{p5},
! lambda1,0 = lambda1,1 + e^{p4} (the first kernel is the fast one), theta1 =
! logistic(p6), and the same for the R2 kernel (p7, p8, p9).
module qf_pdv_history
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence
    use qf_pdv, only: pdv_parameters, pdv_valid, pdv_nbasis, pdv_monomials, pdv_least_squares
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_mc_random, only: counter_pair
    implicit none
    private

    real(dp), parameter :: log_sqrt_2pi = 0.91893853320467274178_dp
    integer(int64), parameter :: vix_domain = 7611_int64, default_seed = 20240611_int64
    integer(int64), parameter :: vvix_outer_domain = 7612_int64, vvix_inner_domain = 7613_int64
    integer, parameter, public :: pdv_vix_direct = 1, pdv_vix_model = 2
    integer, parameter, public :: pdv_default_vix_pairs = 16, pdv_default_vvix_paths = 512
    real(dp), parameter, public :: pdv_vvix_days = 30

    type, public :: pdv_history_fit_result
        type(pdv_parameters) :: model          ! state: after the last return
        real(dp) :: objective                  ! mean NLL per day, or mean weighted squared log error
        real(dp) :: loglik                     ! Gaussian log-likelihood of the fitted days' returns
        real(dp), allocatable :: rmse(:)       ! VIX fits: RMSE of log(model/market) per tenor
        integer, allocatable :: count(:)       ! VIX fits: observations per tenor
        real(dp) :: vvix_rmse = 0              ! VIX fits with VVIX: RMSE of log(model/market) VVIX
        integer :: vvix_count = 0              ! VVIX observations fitted
        integer :: iterations = 0, evaluations = 0, status = qf_invalid
    end type pdv_history_fit_result

    public :: pdv_filter, pdv_returns_nll, pdv_vix_series, pdv_fit_returns, pdv_fit_vix, pdv_tenor_steps, &
        pdv_vvix_series
contains
    ! sigma(t): volatility for return t, from state(:,t), the state before it;
    ! state(:, n+1) is the state after the last return.
    pure subroutine pdv_filter(model, returns, dt, sigma, state)
        type(pdv_parameters), intent(in) :: model
        real(dp), intent(in) :: returns(:), dt
        real(dp), intent(out) :: sigma(:), state(:,:)
        real(dp) :: d(4), w(2), s(4)
        integer :: t

        call decays(model, dt, d, w)
        s = [model%r10, model%r11, model%r20, model%r21]
        do t = 1, size(returns)
            state(:, t) = s
            sigma(t) = sig(model, s)
            call update(s, returns(t), d, w, dt)
        end do
        state(:, size(returns) + 1) = s
    end subroutine pdv_filter

    ! Mean negative Gaussian log-likelihood of returns(first:), each N(0,
    ! sigma_t^2 dt), the filter run from returns(1).
    pure real(dp) function pdv_returns_nll(model, returns, dt, first) result(f)
        type(pdv_parameters), intent(in) :: model
        real(dp), intent(in) :: returns(:), dt
        integer, intent(in) :: first
        real(dp) :: sigma(size(returns)), state(4, size(returns) + 1), h
        integer :: t

        f = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. pdv_valid(model) .or. first < 1 .or. first > size(returns) .or. .not. (dt > 0)) return
        call pdv_filter(model, returns, dt, sigma, state)
        f = 0
        do t = first, size(returns)
            h = sigma(t)**2*dt
            f = f + log_sqrt_2pi + 0.5_dp*(log(h) + returns(t)**2/h)
        end do
        f = f/(size(returns) - first + 1)
    end function pdv_returns_nll

    ! Trading-day steps for tenors in calendar days: nint(days*252/365), >= 1.
    pure elemental integer function pdv_tenor_steps(days)
        real(dp), intent(in) :: days

        pdv_tenor_steps = max(1, nint(days*252/365.0_dp))
    end function pdv_tenor_steps

    ! Model implied-volatility indices, in VIX points: out(t, k) at the close
    ! of day t (after return t) for the tenor of steps(k) trading days. need
    ! (optional) limits the work to the marked entries; the rest are NaN.
    subroutine pdv_vix_series(model, returns, dt, steps, mode, out, need, pairs, seed)
        type(pdv_parameters), intent(in) :: model
        real(dp), intent(in) :: returns(:), dt
        integer, intent(in) :: steps(:), mode
        real(dp), intent(out) :: out(:,:)
        logical, intent(in), optional :: need(:,:)
        integer, intent(in), optional :: pairs
        integer(int64), intent(in), optional :: seed
        real(dp) :: sigma(size(returns)), state(4, size(returns) + 1), d(4), w(2)
        integer :: t, np
        integer(int64) :: sd

        out = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. pdv_valid(model) .or. .not. (dt > 0) .or. any(steps < 1)) return
        if (size(out, 1) /= size(returns) .or. size(out, 2) /= size(steps)) return
        np = pdv_default_vix_pairs
        if (present(pairs)) np = pairs
        sd = default_seed
        if (present(seed)) sd = seed
        if (np < 1) return
        call pdv_filter(model, returns, dt, sigma, state)
        call decays(model, dt, d, w)
        !$omp parallel do schedule(dynamic, 64)
        do t = 1, size(returns)
            if (present(need)) then
                if (.not. any(need(t, :))) cycle
            end if
            if (mode == pdv_vix_direct) then
                out(t, :) = 100*sig(model, state(:, t + 1))
            else if (present(need)) then
                ! Paths only as long as the longest tenor needed that day.
                call expected_vol(t, state(:, t + 1), maxval(steps, mask=need(t, :)), out(t, :))
            else
                call expected_vol(t, state(:, t + 1), maxval(steps), out(t, :))
            end if
        end do
        !$omp end parallel do
    contains
        ! 100 sqrt of the mean daily sigma^2 over each tenor up to m days (NaN
        ! beyond), averaged over np antithetic pairs of paths from state s. The
        ! random numbers are laid out for the longest tenor, so a tenor's value
        ! does not depend on m.
        pure subroutine expected_vol(day, s, m, v)
            integer, intent(in) :: day, m
            real(dp), intent(in) :: s(4)
            real(dp), intent(out) :: v(:)
            real(dp) :: z(maxval(steps)), x(4), acc, total(size(steps)), sg, r
            integer :: j, k, i, half

            half = (maxval(steps) + 1)/2
            total = 0
            do j = 1, np
                do i = 1, (m + 1)/2
                    call counter_pair((int(day - 1, int64)*np + j - 1)*half + i - 1, vix_domain, sd, z(2*i-1), &
                        r)
                    if (2*i <= m) z(2*i) = r
                end do
                do k = 1, 2
                    x = s
                    acc = 0
                    do i = 1, m
                        sg = sig(model, x)
                        acc = acc + sg*sg
                        where (steps == i) total = total + acc
                        r = sg*sqrt(dt)*merge(z(i), -z(i), k == 1)
                        call update(x, r, d, w, dt)
                    end do
                end do
            end do
            v = 100*sqrt(total/(2*np*steps))
            where (steps > m) v = ieee_value(0.0_dp, ieee_quiet_nan)
        end subroutine expected_vol
    end subroutine pdv_vix_series

    ! Model VVIX, in volatility points, at the close of each day t (after
    ! return t): the VIX-style log-contract variance of VIX at a horizon of
    ! pdv_vvix_days calendar days,
    !   VVIX^2 T = 2 (log E[VIX_T] - E[log VIX_T]),  T = m dt,
    ! where VIX_T = 100 sqrt(E[mean sigma^2 over the next m days | state_T])
    ! (the pdv_vix_model value of a 30-day VIX) and m = pdv_tenor_steps(30).
    ! From each day's state: outer paths (antithetic pairs) to T, one
    ! antithetic pair of inner paths from each, and VIX_T^2 by a cross-fitted
    ! regression of the inner averages on the cubic monomials of the
    ! standardized state (R1,0, R1,1, sqrt R2,0, sqrt R2,1), as in
    ! pdv_vix_option_strip: each half's coefficients come from the other half,
    ! so a path's own inner noise does not enter its VIX. paths (default
    ! pdv_default_vvix_paths) is rounded down to a multiple of 4, at least
    ! 4*pdv_nbasis. need (optional) limits the work to the marked days; the
    ! rest are NaN.
    subroutine pdv_vvix_series(model, returns, dt, out, need, paths, seed)
        type(pdv_parameters), intent(in) :: model
        real(dp), intent(in) :: returns(:), dt
        real(dp), intent(out) :: out(:)
        logical, intent(in), optional :: need(:)
        integer, intent(in), optional :: paths
        integer(int64), intent(in), optional :: seed
        real(dp) :: sigma(size(returns)), state(4, size(returns) + 1), d(4), w(2)
        integer :: t, half, m
        integer(int64) :: sd

        out = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. pdv_valid(model) .or. .not. (dt > 0) .or. size(out) /= size(returns)) return
        if (present(need)) then
            if (size(need) /= size(returns)) return
        end if
        half = pdv_default_vvix_paths/4
        if (present(paths)) half = paths/4
        sd = default_seed
        if (present(seed)) sd = seed
        if (half < pdv_nbasis) return
        m = pdv_tenor_steps(pdv_vvix_days)
        call pdv_filter(model, returns, dt, sigma, state)
        call decays(model, dt, d, w)
        !$omp parallel do schedule(dynamic, 4)
        do t = 1, size(returns)
            if (present(need)) then
                if (.not. need(t)) cycle
            end if
            out(t) = vvix_at(t, state(:, t + 1))
        end do
        !$omp end parallel do
    contains
        real(dp) function vvix_at(day, s0) result(v)
            integer, intent(in) :: day
            real(dp), intent(in) :: s0(4)
            real(dp), allocatable :: st(:,:), y(:), basis(:,:), vx(:), resid(:)
            real(dp) :: z(m), zi(m), x(4), acc(2), sg, coef(pdv_nbasis), mu, sdv, floor2, tmat
            integer :: jj, k, p, i, kk, h, rank, lo(2), hi(2), npaths
            integer(int64) :: base

            npaths = 4*half
            allocate(st(4, npaths), y(npaths), basis(npaths, pdv_nbasis), vx(npaths), resid(2*half))
            base = int(day - 1, int64)*npaths
            do jj = 1, 2*half
                call draw(base/2 + jj - 1, vvix_outer_domain, z)
                do k = 1, 2
                    p = 2*jj - 2 + k
                    x = s0
                    do i = 1, m
                        call update(x, sig(model, x)*sqrt(dt)*merge(z(i), -z(i), k == 1), d, w, dt)
                    end do
                    st(:, p) = x
                    call draw(base + p - 1, vvix_inner_domain, zi)
                    do kk = 1, 2
                        x = st(:, p)
                        acc(kk) = 0
                        do i = 1, m
                            sg = sig(model, x)
                            acc(kk) = acc(kk) + sg*sg
                            call update(x, sg*sqrt(dt)*merge(zi(i), -zi(i), kk == 1), d, w, dt)
                        end do
                    end do
                    y(p) = 1.0e4_dp*0.5_dp*(acc(1) + acc(2))/m
                end do
            end do
            ! Regression variables, standardized; one that does not vary is
            ! dropped (zeroed).
            st(3:4, :) = sqrt(max(st(3:4, :), 0.0_dp))
            do k = 1, 4
                mu = sum(st(k, :))/npaths
                sdv = sqrt(sum((st(k, :) - mu)**2)/npaths)
                if (sdv > 1.0e-10_dp*max(abs(mu), 1.0e-10_dp)) then
                    st(k, :) = (st(k, :) - mu)/sdv
                else
                    st(k, :) = 0
                end if
            end do
            do p = 1, npaths
                call pdv_monomials(st(:, p), basis(p, :))
            end do
            lo = [1, 2*half + 1]
            hi = [2*half, 4*half]
            floor2 = (100*model%sigma_min)**2
            do h = 1, 2
                call pdv_least_squares(basis(lo(3-h):hi(3-h), :), y(lo(3-h):hi(3-h)), coef, rank, resid)
                vx(lo(h):hi(h)) = sqrt(max(matmul(basis(lo(h):hi(h), :), coef), floor2))
            end do
            tmat = m*dt
            v = 100*sqrt(max(2*(log(sum(vx)/npaths) - sum(log(vx))/npaths)/tmat, 0.0_dp))
        end function vvix_at

        ! m normals for counter c (paths of m steps, (m+1)/2 counters each).
        pure subroutine draw(c, domain, zz)
            integer(int64), intent(in) :: c, domain
            real(dp), intent(out) :: zz(:)
            real(dp) :: r
            integer :: i, hm

            hm = (m + 1)/2
            do i = 1, hm
                call counter_pair(c*hm + i - 1, domain, sd, zz(2*i-1), r)
                if (2*i <= m) zz(2*i) = r
            end do
        end subroutine draw
    end subroutine pdv_vvix_series

    ! Quasi-likelihood fit to returns(warmup+1:). The state at day 1 is
    ! start's; sigma_min and sigma_max are start's.
    function pdv_fit_returns(returns, dt, start, warmup, max_iter, gtol) result(out)
        real(dp), intent(in) :: returns(:), dt
        type(pdv_parameters), intent(in) :: start
        integer, intent(in) :: warmup
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: gtol
        type(pdv_history_fit_result) :: out
        real(dp) :: p(9), f
        integer :: limit
        logical :: conv
        real(dp) :: tol

        if (.not. pdv_valid(start) .or. warmup < 0 .or. warmup >= size(returns) - 10 .or. .not. (dt > 0)) return
        if (.not. all(ieee_is_finite(returns))) return
        if (.not. (start%lambda10 > start%lambda11 .and. start%lambda20 > start%lambda21 .and. &
            start%theta1 > 0 .and. start%theta1 < 1 .and. start%theta2 > 0 .and. start%theta2 < 1 .and. &
            start%beta0 > 0)) return
        limit = 500
        if (present(max_iter)) limit = max_iter
        tol = 1.0e-7_dp
        if (present(gtol)) tol = gtol
        p = to_coordinates(start)
        call bfgs_minimize_fd(objective, p, limit, tol, f, out%iterations, conv, evaluations=out%evaluations)
        out%model = from_coordinates(p, start)
        out%objective = f
        out%loglik = -(size(returns) - warmup)*pdv_returns_nll(out%model, returns, dt, warmup + 1)
        out%status = merge(qf_ok, qf_no_convergence, conv)
        out%model = end_state(out%model, returns, dt)
    contains
        subroutine objective(pp, fv)
            real(dp), intent(in) :: pp(:)
            real(dp), intent(out) :: fv

            fv = pdv_returns_nll(from_coordinates(pp, start), returns, dt, warmup + 1)
            if (.not. ieee_is_finite(fv)) fv = huge(1.0_dp)
        end subroutine objective
    end function pdv_fit_returns

    ! Least squares on log implied-volatility indices: vix(t, k) is the index
    ! for tenor days(k) (calendar days) at the close of day t, NaN where
    ! missing. Days 1..warmup are left out. weights(k) weights tenor k. mode is
    ! pdv_vix_direct or pdv_vix_model; pairs and seed set the Monte Carlo.
    ! vvix (optional, pdv_vix_model only): the VVIX index at the close of
    ! each day, NaN where missing (or not to be fitted: VVIX costs far more per
    ! day than the VIX tenors, so a weekly subsample is typical), weighted by
    ! vvix_weight (default 1) against pdv_vvix_series with vvix_paths paths.
    function pdv_fit_vix(returns, dt, days, vix, weights, start, warmup, mode, max_iter, gtol, pairs, seed, &
            vvix, vvix_weight, vvix_paths) result(out)
        real(dp), intent(in) :: returns(:), dt, days(:), vix(:,:), weights(:)
        type(pdv_parameters), intent(in) :: start
        integer, intent(in) :: warmup, mode
        integer, intent(in), optional :: max_iter, pairs
        real(dp), intent(in), optional :: gtol
        integer(int64), intent(in), optional :: seed
        real(dp), intent(in), optional :: vvix(:), vvix_weight
        integer, intent(in), optional :: vvix_paths
        type(pdv_history_fit_result) :: out
        logical :: need(size(returns), size(days)), conv, need_v(size(returns))
        integer :: steps(size(days)), limit, np, nobs, k, nvp
        integer(int64) :: sd
        real(dp) :: p(9), f, tol, model_vix(size(returns), size(days)), e, wv, model_vvix(size(returns))

        if (.not. pdv_valid(start) .or. warmup < 0 .or. warmup >= size(returns) .or. .not. (dt > 0)) return
        if (size(vix, 1) /= size(returns) .or. size(vix, 2) /= size(days) .or. size(weights) /= size(days)) return
        if (mode /= pdv_vix_direct .and. mode /= pdv_vix_model) return
        if (.not. all(ieee_is_finite(returns)) .or. any(weights < 0) .or. .not. all(days > 0)) return
        if (.not. (start%lambda10 > start%lambda11 .and. start%lambda20 > start%lambda21 .and. &
            start%theta1 > 0 .and. start%theta1 < 1 .and. start%theta2 > 0 .and. start%theta2 < 1 .and. &
            start%beta0 > 0)) return
        steps = pdv_tenor_steps(days)
        need = ieee_is_finite(vix)
        where (need) need = vix > 0
        need(:warmup, :) = .false.
        do k = 1, size(days)
            if (weights(k) == 0) need(:, k) = .false.
        end do
        need_v = .false.
        wv = 1
        if (present(vvix_weight)) wv = vvix_weight
        nvp = pdv_default_vvix_paths
        if (present(vvix_paths)) nvp = vvix_paths
        if (present(vvix)) then
            if (size(vvix) /= size(returns) .or. mode /= pdv_vix_model .or. .not. (wv >= 0)) return
            if (nvp < 4*pdv_nbasis) return
            need_v = ieee_is_finite(vvix)
            where (need_v) need_v = vvix > 0
            need_v(:warmup) = .false.
            if (wv == 0) need_v = .false.
        end if
        nobs = count(need) + count(need_v)
        if (nobs < 10) return
        limit = 500
        if (present(max_iter)) limit = max_iter
        tol = 1.0e-7_dp
        if (present(gtol)) tol = gtol
        np = pdv_default_vix_pairs
        if (present(pairs)) np = pairs
        sd = default_seed
        if (present(seed)) sd = seed
        p = to_coordinates(start)
        call bfgs_minimize_fd(objective, p, limit, tol, f, out%iterations, conv, evaluations=out%evaluations)
        out%model = from_coordinates(p, start)
        out%objective = f
        out%loglik = -(size(returns) - warmup)*pdv_returns_nll(out%model, returns, dt, warmup + 1)
        call pdv_vix_series(out%model, returns, dt, steps, mode, model_vix, need, np, sd)
        allocate(out%rmse(size(days)), out%count(size(days)))
        do k = 1, size(days)
            out%count(k) = count(need(:, k))
            e = sum(log(model_vix(:, k)/vix(:, k))**2, mask=need(:, k))
            out%rmse(k) = sqrt(e/max(out%count(k), 1))
        end do
        out%vvix_count = count(need_v)
        if (out%vvix_count > 0) then
            call pdv_vvix_series(out%model, returns, dt, model_vvix, need_v, nvp, sd)
            out%vvix_rmse = sqrt(sum(log(model_vvix/vvix)**2, mask=need_v)/out%vvix_count)
        end if
        out%status = merge(qf_ok, qf_no_convergence, conv)
        out%model = end_state(out%model, returns, dt)
    contains
        subroutine objective(pp, fv)
            real(dp), intent(in) :: pp(:)
            real(dp), intent(out) :: fv
            real(dp) :: mv(size(returns), size(days)), vv(size(returns))
            integer :: kk

            call pdv_vix_series(from_coordinates(pp, start), returns, dt, steps, mode, mv, need, np, sd)
            fv = 0
            do kk = 1, size(days)
                fv = fv + weights(kk)*sum(log(mv(:, kk)/vix(:, kk))**2, mask=need(:, kk))
            end do
            if (any(need_v)) then
                call pdv_vvix_series(from_coordinates(pp, start), returns, dt, vv, need_v, nvp, sd)
                fv = fv + wv*sum(log(vv/vvix)**2, mask=need_v)
            end if
            fv = fv/nobs
            if (.not. ieee_is_finite(fv)) fv = huge(1.0_dp)
        end subroutine objective
    end function pdv_fit_vix

    pure function to_coordinates(m) result(p)
        type(pdv_parameters), intent(in) :: m
        real(dp) :: p(9)

        p = [log(m%beta0), m%beta1, log(max(m%beta2, 1.0e-12_dp)), log(m%lambda10 - m%lambda11), log(m%lambda11), &
            log(m%theta1/(1 - m%theta1)), log(m%lambda20 - m%lambda21), log(m%lambda21), &
            log(m%theta2/(1 - m%theta2))]
    end function to_coordinates

    ! Model from coordinates, with start's state and sigma bounds.
    pure type(pdv_parameters) function from_coordinates(p, start) result(m)
        real(dp), intent(in) :: p(:)
        type(pdv_parameters), intent(in) :: start

        m = start
        m%beta0 = exp(p(1))
        m%beta1 = p(2)
        m%beta2 = exp(p(3))
        m%lambda11 = exp(p(5))
        m%lambda10 = m%lambda11 + exp(p(4))
        m%theta1 = 1/(1 + exp(-p(6)))
        m%lambda21 = exp(p(8))
        m%lambda20 = m%lambda21 + exp(p(7))
        m%theta2 = 1/(1 + exp(-p(9)))
    end function from_coordinates

    pure type(pdv_parameters) function end_state(m, returns, dt) result(out)
        type(pdv_parameters), intent(in) :: m
        real(dp), intent(in) :: returns(:), dt
        real(dp) :: sigma(size(returns)), state(4, size(returns) + 1)

        out = m
        call pdv_filter(m, returns, dt, sigma, state)
        out%r10 = state(1, size(returns) + 1)
        out%r11 = state(2, size(returns) + 1)
        out%r20 = state(3, size(returns) + 1)
        out%r21 = state(4, size(returns) + 1)
    end function end_state

    pure subroutine decays(m, dt, d, w)
        type(pdv_parameters), intent(in) :: m
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: d(4), w(2)

        d = exp(-[m%lambda10, m%lambda11, m%lambda20, m%lambda21]*dt)
        w = (1 - d(1:2))/dt
    end subroutine decays

    pure subroutine update(s, r, d, w, dt)
        real(dp), intent(inout) :: s(4)
        real(dp), intent(in) :: r, d(4), w(2), dt

        s(1:2) = d(1:2)*s(1:2) + w*r
        s(3:4) = d(3:4)*s(3:4) + (1 - d(3:4))*r*r/dt
    end subroutine update

    pure real(dp) function sig(m, s)
        type(pdv_parameters), intent(in) :: m
        real(dp), intent(in) :: s(4)

        sig = m%beta0 + m%beta1*((1 - m%theta1)*s(1) + m%theta1*s(2)) + &
            m%beta2*sqrt(max((1 - m%theta2)*s(3) + m%theta2*s(4), 0.0_dp))
        sig = min(m%sigma_max, max(m%sigma_min, sig))
    end function sig
end module qf_pdv_history

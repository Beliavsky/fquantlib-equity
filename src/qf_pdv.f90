! The four-factor Markovian path-dependent volatility model of Guyon and
! Lekeufack (2023, "Volatility is (mostly) path-dependent"):
!   dS/S = (r - q) dt + sigma_t dW,
!   sigma_t = clip(beta0 + beta1 R1_t + beta2 sqrt(R2_t), sigma_min, sigma_max),
!   R1 = (1 - theta1) R1,0 + theta1 R1,1,   dR1,j = lambda1,j (sigma dW - R1,j dt),
!   R2 = (1 - theta2) R2,0 + theta2 R2,1,   dR2,j = lambda2,j (sigma^2 - R2,j) dt.
! R1 is an exponentially weighted average of past returns (the leverage
! effect: beta1 < 0) and R2 one of past squared returns (volatility
! clustering), each the mix of a fast and a slow exponential kernel. There is
! one Brownian motion: the model is complete and needs no market price of
! volatility risk. The state is (R1,0, R1,1, R2,0, R2,1); pdv_with_history
! sets it from past returns. The clip keeps sigma positive and bounded (the
! affine form can go negative after a large rally).
!
! Discretization, step dt with sigma frozen over the step: the return is
! sigma sqrt(dt) z, ln S takes the log-Euler step (so S/F is an exact
! martingale), R1,j <- e^{-lambda dt} R1,j + (1 - e^{-lambda dt})/dt * return
! and R2,j <- e^{-lambda dt} R2,j + (1 - e^{-lambda dt}) sigma^2.
!
! SPX: Monte Carlo with antithetic pairs; the payoff is regressed on two
! controls with known means, the forward and the martingale int sigma dW, so
! put-call parity is exact.
!
! VIX: VIX_T^2 = 1e4/tau E[int_T^{T+tau} sigma^2 dt | state at T] has no closed
! form. Each outer path to T gets one antithetic pair of inner paths over
! [T, T + tau], whose average integral is an unbiased but noisy sample of the
! conditional expectation; least squares on a cubic polynomial of the state
! (35 terms) turns the samples into VIX_T^2 (Longstaff-Schwartz style). The
! regression is cross-fitted, each half of the paths priced with the
! coefficients from the other half, so a path's own inner noise does not enter
! its VIX. Futures and options are averages over the outer paths; VIX call -
! put parity is exact. Philox random numbers with a fixed seed make prices
! smooth in the parameters (for the joint fit).
module qf_pdv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_vix, only: vix_term_30d
    use qf_mc_random, only: counter_pair
    implicit none
    private

    integer, parameter, public :: pdv_default_paths = 32768, pdv_default_steps = 1000
    integer, parameter, public :: pdv_nbasis = 35         ! monomials of degree <= 3 in 4 variables
    integer(int64), parameter :: outer_domain = 7511_int64, inner_domain = 7512_int64, spx_domain = 7513_int64
    integer(int64), parameter :: default_seed = 20240611_int64

    type, public :: pdv_parameters
        real(dp) :: beta0, beta1, beta2
        real(dp) :: lambda10, lambda11, theta1           ! R1 kernel: rates and the weight of the second
        real(dp) :: lambda20, lambda21, theta2           ! R2 kernel
        real(dp) :: r10, r11, r20, r21                   ! state at time 0
        real(dp) :: sigma_min = 0.02_dp, sigma_max = 3.0_dp
    end type pdv_parameters

    type, public :: pdv_result
        real(dp) :: price, standard_error
        integer :: status
    end type pdv_result

    ! price and standard_error (outer paths only; the regression error is not
    ! included), the model future, and E[VIX^2] (mean of the inner samples).
    type, public :: pdv_vix_result
        real(dp) :: price, standard_error, future, expected_square
        integer :: status
    end type pdv_vix_result

    type :: stepper
        real(dp) :: dt, sqdt, d(4), w(2)
    end type stepper

    public :: pdv_valid, pdv_sigma, pdv_with_history, pdv_price_strip, pdv_vix_future, pdv_vix_option_strip, &
        pdv_monomials, pdv_least_squares
contains
    pure elemental logical function pdv_valid(m)
        type(pdv_parameters), intent(in) :: m

        pdv_valid = all(ieee_is_finite([m%beta0, m%beta1, m%beta2, m%lambda10, m%lambda11, m%theta1, m%lambda20, &
            m%lambda21, m%theta2, m%r10, m%r11, m%r20, m%r21, m%sigma_min, m%sigma_max]))
        if (.not. pdv_valid) return
        pdv_valid = m%beta2 >= 0 .and. m%theta1 >= 0 .and. m%theta1 <= 1 .and. m%theta2 >= 0 .and. &
            m%theta2 <= 1 .and. all([m%lambda10, m%lambda11, m%lambda20, m%lambda21] > 1.0e-6_dp) .and. &
            all([m%lambda10, m%lambda11, m%lambda20, m%lambda21] < 1.0e4_dp) .and. m%r20 >= 0 .and. m%r21 >= 0 .and. &
            m%sigma_min >= 0 .and. m%sigma_max > m%sigma_min
    end function pdv_valid

    ! Volatility at time 0.
    pure elemental real(dp) function pdv_sigma(m)
        type(pdv_parameters), intent(in) :: m

        pdv_sigma = sigma_of(m, [m%r10, m%r11, m%r20, m%r21])
    end function pdv_sigma

    pure real(dp) function sigma_of(m, s)
        type(pdv_parameters), intent(in) :: m
        real(dp), intent(in) :: s(4)

        sigma_of = m%beta0 + m%beta1*((1 - m%theta1)*s(1) + m%theta1*s(2)) + &
            m%beta2*sqrt(max((1 - m%theta2)*s(3) + m%theta2*s(4), 0.0_dp))
        sigma_of = min(m%sigma_max, max(m%sigma_min, sigma_of))
    end function sigma_of

    ! The model with its state rolled forward through past returns (oldest
    ! first), each over dt years: R1,j takes the return, R2,j the squared
    ! return / dt. Start from a flat state for a long enough history.
    pure type(pdv_parameters) function pdv_with_history(m, returns, dt) result(out)
        type(pdv_parameters), intent(in) :: m
        real(dp), intent(in) :: returns(:), dt
        type(stepper) :: c
        real(dp) :: s(4)
        integer :: i

        out = m
        if (.not. (dt > 0)) return
        c = make_stepper(m, dt)
        s = [m%r10, m%r11, m%r20, m%r21]
        do i = 1, size(returns)
            s(1:2) = c%d(1:2)*s(1:2) + c%w*returns(i)
            s(3:4) = c%d(3:4)*s(3:4) + (1 - c%d(3:4))*returns(i)**2/dt
        end do
        out%r10 = s(1)
        out%r11 = s(2)
        out%r20 = s(3)
        out%r21 = s(4)
    end function pdv_with_history

    pure type(stepper) function make_stepper(m, dt) result(c)
        type(pdv_parameters), intent(in) :: m
        real(dp), intent(in) :: dt
        real(dp) :: lam(4)

        lam = [m%lambda10, m%lambda11, m%lambda20, m%lambda21]
        c%dt = dt
        c%sqdt = sqrt(dt)
        c%d = exp(-lam*dt)
        c%w = -expm1_(-lam(1:2)*dt)/dt
    end function make_stepper

    ! One step from state s with standard normal z: returns sigma and the
    ! martingale increment sigma sqrt(dt) z.
    pure subroutine advance(m, c, s, z, sig, inc)
        type(pdv_parameters), intent(in) :: m
        type(stepper), intent(in) :: c
        real(dp), intent(inout) :: s(4)
        real(dp), intent(in) :: z
        real(dp), intent(out) :: sig, inc

        sig = sigma_of(m, s)
        inc = sig*c%sqdt*z
        s(1:2) = c%d(1:2)*s(1:2) + c%w*inc
        s(3:4) = c%d(3:4)*s(3:4) + (1 - c%d(3:4))*sig*sig
    end subroutine advance

    ! n standard normals for path p of a domain, two per Philox counter.
    pure subroutine normals(p, domain, seed, z)
        integer(int64), intent(in) :: p, domain, seed
        real(dp), intent(out) :: z(:)
        integer :: n, k

        n = size(z)
        do k = 1, n/2
            call counter_pair(p*((n + 1)/2) + k - 1, domain, seed, z(2*k-1), z(2*k))
        end do
        if (mod(n, 2) == 1) then
            block
                real(dp) :: unused
                call counter_pair(p*((n + 1)/2) + n/2, domain, seed, z(n), unused)
            end block
        end if
    end subroutine normals

    ! SPX options; paths (rounded down to even) and steps_per_year default to
    ! pdv_default_paths and pdv_default_steps (at least 8 steps).
    pure subroutine pdv_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, out, paths, &
            steps_per_year, seed)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot, strike(:), maturity, rate, dividend_yield
        type(pdv_parameters), intent(in) :: model
        type(pdv_result), intent(out) :: out(:)
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: z(:), fwd(:), mart(:), a(:,:), y(:), resid(:)
        real(dp) :: s(4), sig, inc, ls, mt, fwd0, df, coef(3), sgn, f1, f2
        type(stepper) :: c
        integer :: npairs, n, jj, k, i, l, sps, rank
        integer(int64) :: sd

        out = pdv_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. pdv_valid(model)) return
        if (.not. (spot > 0 .and. maturity > 0) .or. .not. all(ieee_is_finite([rate, dividend_yield]))) return
        npairs = pdv_default_paths/2
        if (present(paths)) npairs = paths/2
        sps = pdv_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = default_seed
        if (present(seed)) sd = seed
        if (npairs < 2 .or. sps < 1) return
        n = max(8, ceiling(maturity*sps))
        c = make_stepper(model, maturity/n)
        allocate(z(n), fwd(2*npairs), mart(2*npairs))
        do jj = 1, npairs
            call normals(int(jj - 1, int64), spx_domain, sd, z)
            do k = 1, 2
                sgn = merge(1.0_dp, -1.0_dp, k == 1)
                s = [model%r10, model%r11, model%r20, model%r21]
                ls = 0
                mt = 0
                do i = 1, n
                    call advance(model, c, s, sgn*z(i), sig, inc)
                    ls = ls + inc - 0.5_dp*sig*sig*c%dt
                    mt = mt + inc
                end do
                fwd(2*jj-2+k) = exp(ls)
                mart(2*jj-2+k) = mt
            end do
        end do
        fwd0 = spot*exp((rate - dividend_yield)*maturity)
        df = exp(-rate*maturity)
        ! Pair averages regressed on [1, forward - 1, martingale]: the intercept
        ! is the control-variate estimate.
        allocate(a(npairs, 3), y(npairs), resid(npairs))
        a(:,1) = 1
        do jj = 1, npairs
            a(jj,2) = 0.5_dp*(fwd(2*jj-1) + fwd(2*jj)) - 1
            a(jj,3) = 0.5_dp*(mart(2*jj-1) + mart(2*jj))
        end do
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            do jj = 1, npairs
                f1 = max(side(l)*(fwd0*fwd(2*jj-1) - strike(l)), 0.0_dp)
                f2 = max(side(l)*(fwd0*fwd(2*jj) - strike(l)), 0.0_dp)
                y(jj) = 0.5_dp*(f1 + f2)
            end do
            call pdv_least_squares(a, y, coef, rank, resid)
            out(l)%price = df*coef(1)
            out(l)%standard_error = df*sqrt(sum(resid**2)/max(npairs - rank, 1)/npairs)
            out(l)%status = qf_ok
        end do
    end subroutine pdv_price_strip

    pure function pdv_vix_future(model, maturity, horizon, paths, steps_per_year, seed) result(out)
        type(pdv_parameters), intent(in) :: model
        real(dp), intent(in) :: maturity
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        type(pdv_vix_result) :: out
        type(pdv_vix_result) :: o(1)

        call pdv_vix_option_strip([qf_call], model, [1.0e-300_dp], maturity, 0.0_dp, o, horizon, paths, &
            steps_per_year, seed)
        out = o(1)
        out%price = out%future
    end function pdv_vix_future

    ! VIX option present values at expiry maturity (0 allowed: spot VIX);
    ! out%future is the model future. Monte Carlo settings as pdv_price_strip
    ! (paths rounded down to a multiple of 4: two halves of antithetic pairs).
    pure subroutine pdv_vix_option_strip(side, model, strike, maturity, rate, out, horizon, paths, steps_per_year, &
            seed)
        integer, intent(in) :: side(:)
        type(pdv_parameters), intent(in) :: model
        real(dp), intent(in) :: strike(:), maturity, rate
        type(pdv_vix_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: horizon
        integer, intent(in), optional :: paths, steps_per_year
        integer(int64), intent(in), optional :: seed
        real(dp), allocatable :: z(:), zi(:), st(:,:), y(:), u(:,:), basis(:,:), vix(:), resid(:), pay(:)
        real(dp) :: tau, s(4), s0(4), sig, inc, acc(2), sgn, mu(4), sd4(4), coef(pdv_nbasis), df, mean, ssq, f
        type(stepper) :: co, ci
        integer :: npairs, half, n, ni, jj, k, i, kk, l, sps, rank, p, lo(2), hi(2), h
        integer(int64) :: sd

        out = pdv_vix_result(ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), &
            ieee_value(0.0_dp, ieee_quiet_nan), ieee_value(0.0_dp, ieee_quiet_nan), qf_invalid)
        if (size(side) /= size(out) .or. size(strike) /= size(out)) return
        if (.not. pdv_valid(model) .or. .not. (maturity >= 0) .or. .not. ieee_is_finite(rate)) return
        tau = vix_term_30d
        if (present(horizon)) tau = horizon
        if (.not. (tau > 0)) return
        half = pdv_default_paths/4
        if (present(paths)) half = paths/4
        sps = pdv_default_steps
        if (present(steps_per_year)) sps = steps_per_year
        sd = default_seed
        if (present(seed)) sd = seed
        if (half < 1 .or. sps < 1) return
        npairs = 2*half
        n = ceiling(maturity*sps)
        ni = max(8, ceiling(tau*sps))
        if (n > 0) co = make_stepper(model, maturity/n)
        ci = make_stepper(model, tau/ni)
        s0 = [model%r10, model%r11, model%r20, model%r21]
        allocate(z(max(n, 1)), zi(ni), st(4, 2*npairs), y(2*npairs))
        ! Outer paths to T, then one antithetic pair of inner paths from each.
        do jj = 1, npairs
            if (n > 0) call normals(int(jj - 1, int64), outer_domain, sd, z(:n))
            do k = 1, 2
                p = 2*jj - 2 + k
                sgn = merge(1.0_dp, -1.0_dp, k == 1)
                s = s0
                do i = 1, n
                    call advance(model, co, s, sgn*z(i), sig, inc)
                end do
                st(:, p) = s
                call normals(int(p - 1, int64), inner_domain, sd, zi)
                do kk = 1, 2
                    s = st(:, p)
                    acc(kk) = 0
                    do i = 1, ni
                        call advance(model, ci, s, merge(1.0_dp, -1.0_dp, kk == 1)*zi(i), sig, inc)
                        acc(kk) = acc(kk) + sig*sig
                    end do
                end do
                y(p) = 1.0e4_dp*0.5_dp*(acc(1) + acc(2))/ni
            end do
        end do
        ! Regression variables: R1,0, R1,1, sqrt R2,0, sqrt R2,1, standardized; a
        ! variable that does not vary (maturity 0, beta1 = 0) is dropped.
        allocate(u(4, 2*npairs))
        u(1:2, :) = st(1:2, :)
        u(3:4, :) = sqrt(max(st(3:4, :), 0.0_dp))
        do k = 1, 4
            mu(k) = sum(u(k, :))/size(y)
            sd4(k) = sqrt(sum((u(k, :) - mu(k))**2)/size(y))
            if (sd4(k) > 1.0e-10_dp*max(abs(mu(k)), 1.0e-10_dp)) then
                u(k, :) = (u(k, :) - mu(k))/sd4(k)
            else
                u(k, :) = 0
            end if
        end do
        allocate(basis(2*npairs, pdv_nbasis), vix(2*npairs))
        do p = 1, size(y)
            call pdv_monomials(u(:, p), basis(p, :))
        end do
        ! Cross-fitting: rows lo(h):hi(h) are half h (whole antithetic pairs).
        lo = [1, 2*half + 1]
        hi = [2*half, 4*half]
        allocate(resid(2*half))
        do h = 1, 2
            call pdv_least_squares(basis(lo(3-h):hi(3-h), :), y(lo(3-h):hi(3-h)), coef, rank, resid)
            vix(lo(h):hi(h)) = sqrt(max(matmul(basis(lo(h):hi(h), :), coef), 0.0_dp))
        end do
        df = exp(-rate*maturity)
        allocate(pay(npairs))
        do l = 1, size(out)
            if ((side(l) /= qf_call .and. side(l) /= qf_put) .or. .not. (strike(l) > 0)) cycle
            do jj = 1, npairs
                pay(jj) = 0.5_dp*(max(side(l)*(vix(2*jj-1) - strike(l)), 0.0_dp) + &
                    max(side(l)*(vix(2*jj) - strike(l)), 0.0_dp))
            end do
            mean = 0
            ssq = 0
            do jj = 1, npairs
                f = pay(jj) - mean
                mean = mean + f/jj
                ssq = ssq + f*(pay(jj) - mean)
            end do
            out(l)%price = df*mean
            out(l)%standard_error = df*sqrt(ssq/max(npairs - 1, 1)/npairs)
            out(l)%future = sum(vix)/size(vix)
            out(l)%expected_square = sum(y)/size(y)
            out(l)%status = qf_ok
        end do
    end subroutine pdv_vix_option_strip

    ! All monomials of degree <= 3 in x(1:4), constant first.
    pure subroutine pdv_monomials(x, b)
        real(dp), intent(in) :: x(4)
        real(dp), intent(out) :: b(pdv_nbasis)
        integer :: i, j, k, n

        b(1) = 1
        n = 1
        do i = 1, 4
            n = n + 1
            b(n) = x(i)
        end do
        do i = 1, 4
            do j = i, 4
                n = n + 1
                b(n) = x(i)*x(j)
            end do
        end do
        do i = 1, 4
            do j = i, 4
                do k = j, 4
                    n = n + 1
                    b(n) = x(i)*x(j)*x(k)
                end do
            end do
        end do
    end subroutine pdv_monomials

    ! Least squares a coef ~ y by Gram-Schmidt (two passes per column);
    ! columns that are (numerically) combinations of earlier ones get coef 0.
    pure subroutine pdv_least_squares(a, y, coef, rank, resid)
        real(dp), intent(in) :: a(:,:), y(:)
        real(dp), intent(out) :: coef(:), resid(:)
        integer, intent(out) :: rank
        real(dp), allocatable :: q(:,:)
        real(dp) :: r(size(a, 2), size(a, 2)), cy(size(a, 2)), h, nrm, nrm0
        logical :: keep(size(a, 2))
        integer :: j, i, pass, m

        m = size(a, 2)
        q = a
        r = 0
        cy = 0
        keep = .false.
        resid = y
        do j = 1, m
            nrm0 = norm2(q(:, j))
            if (nrm0 == 0) cycle
            do pass = 1, 2
                do i = 1, j - 1
                    if (.not. keep(i)) cycle
                    h = dot_product(q(:, i), q(:, j))
                    r(i, j) = r(i, j) + h
                    q(:, j) = q(:, j) - h*q(:, i)
                end do
            end do
            nrm = norm2(q(:, j))
            if (nrm <= 1.0e-9_dp*nrm0) cycle
            keep(j) = .true.
            r(j, j) = nrm
            q(:, j) = q(:, j)/nrm
            cy(j) = dot_product(q(:, j), resid)
            resid = resid - cy(j)*q(:, j)
        end do
        rank = count(keep)
        coef = 0
        do j = m, 1, -1
            if (.not. keep(j)) cycle
            coef(j) = cy(j)
            do i = j + 1, m
                if (keep(i)) coef(j) = coef(j) - r(j, i)*coef(i)
            end do
            coef(j) = coef(j)/r(j, j)
        end do
    end subroutine pdv_least_squares

    pure elemental real(dp) function expm1_(x)
        real(dp), intent(in) :: x

        if (abs(x) < 1.0e-5_dp) then
            expm1_ = x*(1 + x*(0.5_dp + x/6))
        else
            expm1_ = exp(x) - 1
        end if
    end function expm1_
end module qf_pdv

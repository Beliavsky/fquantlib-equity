! Joint SPX + VIX calibration of one stochastic volatility model, as a
! diagnostic: the same parameters price SPX options, VIX futures and VIX
! options. Residual blocks are weighted separately and reported separately, so
! one can see what fitting VIX costs on SPX and vice versa.
!   Heston: SPX by COS (Fourier fallback), VIX by heston_vix_future and
!           heston_vix_option_strip. A one-factor Heston model cannot produce an
!           upward VIX smile, so on market data the VIX-option block will not fit.
!   3/2:    SPX by three_halves_price_strip, VIX by three_halves_vix_future and
!           three_halves_vix_option_strip. Vol-of-vol rises with variance, and
!           the VIX smile slopes up.
! Both use the same bounded Levenberg-Marquardt on the five parameters.
module qf_vix_joint
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_ill_conditioned, qf_call, qf_put
    use qf_heston, only: heston_parameters, heston_result, heston_cos_price_strip, heston_price_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_fit_linalg, only: solve, jacobian_rank
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_three_halves, only: three_halves_parameters, three_halves_result, three_halves_price_strip, &
        three_halves_vix_future_result, three_halves_vix_future, three_halves_vix_option_result, &
        three_halves_vix_option_strip, three_halves_valid
    implicit none
    private
    integer, parameter :: np = 5, heston_kind = 1, three_halves_kind = 2

    ! One VIX option expiry. futures is the quoted futures price, used only to
    ! scale this slice's residuals; premiums are present values in index points.
    type, public :: vix_option_slice
        real(dp) :: maturity, rate, futures
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)
    end type vix_option_slice

    type, public :: vix_joint_fit_result
        type(heston_parameters) :: model
        real(dp) :: rmse                 ! weighted, all rows
        real(dp) :: spx_rmse             ! (model - market) / spot
        real(dp) :: futures_rmse         ! (model - quote) / quote
        real(dp) :: options_rmse         ! (model - market) / futures
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type vix_joint_fit_result

    type, public :: three_halves_joint_fit_result
        type(three_halves_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type three_halves_joint_fit_result

    public :: fit_heston_spx_vix, heston_spx_vix_residuals
    public :: fit_three_halves_spx_vix, three_halves_spx_vix_residuals
contains
    ! weights = [spx, futures, options] multiply each block's residuals; a zero
    ! weight leaves that market out of the fit but it is still reported.
    pure function fit_heston_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(heston_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(vix_joint_fit_result) :: out
        real(dp) :: lo(np), hi(np), x(np), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = vix_joint_fit_result(heston_parameters(nan, nan, nan, nan, nan), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        lo = heston_vector(lower)
        hi = heston_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (any(lo(1:4) < 0) .or. any(hi(1:4) > 100) .or. lo(5) <= -1 .or. hi(5) >= 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(heston_kind, spx, futures_maturity, futures_price, vix, heston_vector(start), lo, hi, &
            weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound)
        if (out%status == qf_invalid) return
        out%model = heston_parameters(x(1), x(2), x(3), x(4), x(5))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_heston_spx_vix

    ! The same fit for the 3/2 model. Bounds: v0 and epsilon positive, kappa
    ! and theta non-negative, |rho| < 1; parameter sets that break the
    ! martingale condition are rejected as trial steps.
    pure function fit_three_halves_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, &
            weights, max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(three_halves_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(three_halves_joint_fit_result) :: out
        real(dp) :: lo(np), hi(np), x(np), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = three_halves_joint_fit_result(three_halves_parameters(nan, nan, nan, nan, nan), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        lo = three_halves_vector(lower)
        hi = three_halves_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(1) <= 0 .or. lo(2) < 0 .or. lo(3) < 0 .or. lo(4) <= 0 .or. lo(5) <= -1 .or. hi(5) >= 1) return
        if (hi(1) > 10 .or. hi(2) > 1000 .or. hi(3) > 10 .or. hi(4) > 100) return
        if (.not. three_halves_valid(start)) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(three_halves_kind, spx, futures_maturity, futures_price, vix, three_halves_vector(start), &
            lo, hi, weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound)
        if (out%status == qf_invalid) return
        out%model = three_halves_parameters(x(1), x(2), x(3), x(4), x(5))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_three_halves_spx_vix

    ! Bounded Levenberg-Marquardt on the unit box x = (theta - lo)/(hi - lo),
    ! as in qf_heston_calibration: projected steps at the bounds, lambda x8 on a
    ! rejected trial and x0.25 on an accepted one, central-difference Jacobian.
    pure subroutine fit_core(kind, spx, futures_maturity, futures_price, vix, start, lo, hi, weights, limit, &
            xfit, rmse, blocks, status, iterations, rank, evaluations, at_bound)
        integer, intent(in) :: kind, limit
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3), start(np), lo(np), hi(np)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: xfit(np), rmse, blocks(3)
        integer, intent(out) :: status, iterations, rank, evaluations
        logical, intent(out) :: at_bound
        real(dp) :: width(np), x(np), z(np), gradient(np), projected(np), delta(np)
        real(dp) :: a(np,np), normal(np,np), cost, trial_cost, lambda
        real(dp), allocatable :: r(:), rnew(:), jac(:,:)
        integer :: n, i, j, trial
        logical :: ok, accepted, converged

        xfit = ieee_value(0.0_dp, ieee_quiet_nan)
        rmse = xfit(1)
        blocks = xfit(1)
        status = qf_invalid
        iterations = 0
        rank = 0
        evaluations = 0
        at_bound = .false.
        if (.not. all(ieee_is_finite([start, weights]))) return
        if (any(lo >= hi) .or. any(start < lo) .or. any(start > hi)) return
        if (any(weights < 0) .or. all(weights == 0)) return
        if (size(futures_price) /= size(futures_maturity)) return
        if (limit < 1 .or. limit > 1000) return
        n = row_count(spx, futures_maturity, vix)
        if (n < np) return
        width = hi - lo
        x = (start - lo)/width
        allocate(r(n), rnew(n), jac(n, np))

        status = qf_no_convergence
        call residuals(lo + width*x, r, blocks, ok, evaluations)
        if (.not. ok) return
        cost = 0.5_dp*dot_product(r, r)
        lambda = 1.0e-3_dp
        converged = .false.
        do i = 1, limit
            call jacobian(x, r, jac, ok, evaluations)
            if (.not. ok) exit
            gradient = matmul(transpose(jac), r)
            normal = matmul(transpose(jac), jac)
            projected = gradient
            do j = 1, np
                if (x(j) <= 1.0e-10_dp .and. gradient(j) > 0) projected(j) = 0
                if (x(j) >= 1 - 1.0e-10_dp .and. gradient(j) < 0) projected(j) = 0
            end do
            if (sqrt(2*cost/n) < 1.0e-12_dp .or. &
                maxval(abs(projected)) < max(1.0e-16_dp, 1.0e-7_dp*sqrt(2*cost*maxval(abs(normal))))) then
                converged = .true.
                exit
            end if
            accepted = .false.
            do trial = 1, 16
                a = normal
                delta = -gradient
                do j = 1, np
                    a(j,j) = a(j,j) + lambda*max(normal(j,j), 1.0e-12_dp)
                    if (projected(j) /= 0 .or. gradient(j) == 0) cycle
                    a(j,:) = 0          ! active outward bound: freeze this coordinate
                    a(:,j) = 0
                    a(j,j) = 1
                    delta(j) = 0
                end do
                call solve(a, delta, ok)
                if (ok) then
                    z = min(1.0_dp, max(0.0_dp, x + delta))
                    if (any(z /= x)) then
                        call residuals(lo + width*z, rnew, blocks, ok, evaluations)
                        if (ok) then
                            trial_cost = 0.5_dp*dot_product(rnew, rnew)
                            if (trial_cost < cost) then
                                accepted = .true.
                                exit
                            end if
                        end if
                    end if
                end if
                lambda = min(1.0e16_dp, lambda*8)
            end do
            if (.not. accepted) then
                ! No descent step left: a minimum to working precision, or the fit is
                ! down to the pricers' noise (prices move by ~1e-11 of spot).
                converged = maxval(abs(projected)) < 1.0e-6_dp*sqrt(max(2*cost*maxval(abs(normal)), tiny(1.0_dp))) &
                    .or. sqrt(2*cost/n) < 1.0e-9_dp
                exit
            end if
            iterations = iterations + 1
            x = z
            r = rnew
            cost = trial_cost
            lambda = max(1.0e-12_dp, lambda*0.25_dp)
        end do
        xfit = lo + width*x
        call residuals(xfit, r, blocks, ok, evaluations)
        rmse = sqrt(2*cost/n)
        at_bound = any(x <= 1.0e-8_dp .or. x >= 1 - 1.0e-8_dp)
        call jacobian(x, r, jac, ok, evaluations)
        if (ok) rank = jacobian_rank(jac)
        if (converged) then
            status = qf_ok
            if (rank < np) status = qf_ill_conditioned
        end if
    contains
        pure subroutine residuals(theta, res, block_rmse, success, calls)
            real(dp), intent(in) :: theta(np)
            real(dp), intent(out) :: res(:), block_rmse(3)
            logical, intent(out) :: success
            integer, intent(inout) :: calls

            calls = calls + 1
            call block_residuals(kind, theta, spx, futures_maturity, futures_price, vix, weights, res, &
                block_rmse, success)
        end subroutine residuals

        ! Central differences on the unit box (one-sided at a bound).
        pure subroutine jacobian(xc, rc, jc, success, calls)
            real(dp), intent(in) :: xc(np), rc(:)
            real(dp), intent(out) :: jc(:,:)
            logical, intent(out) :: success
            integer, intent(inout) :: calls
            real(dp) :: zp(np), zm(np), yp(size(rc)), ym(size(rc)), b3(3)
            integer :: k

            do k = 1, np
                zp = xc
                zm = xc
                zp(k) = min(1.0_dp, xc(k) + 1.0e-5_dp)
                zm(k) = max(0.0_dp, xc(k) - 1.0e-5_dp)
                call residuals(lo + width*zp, yp, b3, success, calls)
                if (.not. success) return
                call residuals(lo + width*zm, ym, b3, success, calls)
                if (.not. success) return
                jc(:,k) = (yp - ym)/(zp(k) - zm(k))
            end do
        end subroutine jacobian
    end subroutine fit_core

    ! Weighted residuals for one parameter set, and unweighted RMSE per block
    ! (NaN for an empty block). Rows: SPX slices, then futures, then VIX slices.
    pure subroutine heston_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok)
        type(heston_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(heston_kind, heston_vector(model), spx, futures_maturity, futures_price, vix, &
            weights, res, block_rmse, ok)
    end subroutine heston_spx_vix_residuals

    pure subroutine three_halves_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok)
        type(three_halves_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(three_halves_kind, three_halves_vector(model), spx, futures_maturity, futures_price, &
            vix, weights, res, block_rmse, ok)
    end subroutine three_halves_spx_vix_residuals

    pure subroutine block_residuals(kind, theta, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok)
        integer, intent(in) :: kind
        real(dp), intent(in) :: theta(np)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        type(heston_parameters) :: hm
        type(three_halves_parameters) :: tm
        real(dp), allocatable :: price(:)
        real(dp) :: ss(3), e, fut
        integer :: i, j, m, off, counts(3)
        logical :: good

        ok = .false.
        res = ieee_value(0.0_dp, ieee_quiet_nan)
        block_rmse = ieee_value(0.0_dp, ieee_quiet_nan)
        hm = heston_parameters(theta(1), theta(2), theta(3), theta(4), theta(5))
        tm = three_halves_parameters(theta(1), theta(2), theta(3), theta(4), theta(5))
        if (kind == three_halves_kind) then
            if (.not. three_halves_valid(tm)) return
        end if
        ss = 0
        counts = 0
        off = 0
        do i = 1, size(spx)
            m = size(spx(i)%strike)
            allocate(price(m))
            call spx_prices(spx(i), price, good)
            if (.not. good) return
            do j = 1, m
                e = (price(j) - spx(i)%price(j))/spx(i)%spot
                if (allocated(spx(i)%weight)) e = e*spx(i)%weight(j)
                ss(1) = ss(1) + e*e
                res(off + j) = weights(1)*e
            end do
            counts(1) = counts(1) + m
            off = off + m
            deallocate(price)
        end do
        do i = 1, size(futures_maturity)
            call futures_value(futures_maturity(i), fut, good)
            if (.not. good) return
            e = (fut - futures_price(i))/futures_price(i)
            ss(2) = ss(2) + e*e
            res(off + i) = weights(2)*e
        end do
        counts(2) = size(futures_maturity)
        off = off + size(futures_maturity)
        do i = 1, size(vix)
            m = size(vix(i)%strike)
            allocate(price(m))
            call vix_prices(vix(i), price, good)
            if (.not. good) return
            do j = 1, m
                e = (price(j) - vix(i)%price(j))/vix(i)%futures
                ss(3) = ss(3) + e*e
                res(off + j) = weights(3)*e
            end do
            deallocate(price)
            counts(3) = counts(3) + m
            off = off + m
        end do
        where (counts > 0) block_rmse = sqrt(ss/max(counts, 1))
        ok = .true.
    contains
        pure subroutine spx_prices(s, p, success)
            type(heston_price_slice), intent(in) :: s
            real(dp), intent(out) :: p(:)
            logical, intent(out) :: success
            type(heston_result) :: hv(size(p))
            type(three_halves_result) :: tv(size(p))
            integer :: nf, calls
            integer(int64) :: ne

            if (kind == heston_kind) then
                ! COS tolerance 1e-9, as in qf_heston_calibration.
                call heston_cos_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, hm, hv, &
                    ne, nf, 1.0e-9_dp)
                if (any(hv%status /= qf_ok)) call heston_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, &
                    s%dividend_yield, hm, hv, ne, nf, 1.0e-11_dp)
                success = all(hv%status == qf_ok)
                p = hv%price
            else
                call three_halves_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, tm, &
                    tv, calls, 1.0e-9_dp)
                success = all(tv%status == qf_ok)
                p = tv%price
            end if
        end subroutine spx_prices

        pure subroutine futures_value(t, value, success)
            real(dp), intent(in) :: t
            real(dp), intent(out) :: value
            logical, intent(out) :: success
            type(heston_vix_future_result) :: hf
            type(three_halves_vix_future_result) :: tf

            if (kind == heston_kind) then
                hf = heston_vix_future(hm, t)
                success = hf%status == qf_ok
                value = hf%price
            else
                tf = three_halves_vix_future(tm, t)
                success = tf%status == qf_ok
                value = tf%price
            end if
        end subroutine futures_value

        pure subroutine vix_prices(s, p, success)
            type(vix_option_slice), intent(in) :: s
            real(dp), intent(out) :: p(:)
            logical, intent(out) :: success
            type(heston_vix_option_result) :: ho(size(p))
            type(three_halves_vix_option_result) :: to(size(p))

            if (kind == heston_kind) then
                call heston_vix_option_strip(s%side, hm, s%strike, s%maturity, s%rate, ho)
                success = all(ho%status == qf_ok)
                p = ho%price
            else
                call three_halves_vix_option_strip(s%side, tm, s%strike, s%maturity, s%rate, to)
                success = all(to%status == qf_ok)
                p = to%price
            end if
        end subroutine vix_prices
    end subroutine block_residuals

    pure integer function row_count(spx, futures_maturity, vix) result(n)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:)
        type(vix_option_slice), intent(in) :: vix(:)
        integer :: i

        n = size(futures_maturity)
        do i = 1, size(spx)
            if (.not. allocated(spx(i)%strike) .or. .not. allocated(spx(i)%price) .or. &
                .not. allocated(spx(i)%side)) then
                n = -1
                return
            end if
            if (size(spx(i)%price) /= size(spx(i)%strike) .or. size(spx(i)%side) /= size(spx(i)%strike)) then
                n = -1
                return
            end if
            n = n + size(spx(i)%strike)
        end do
        do i = 1, size(vix)
            if (.not. allocated(vix(i)%strike) .or. .not. allocated(vix(i)%price) .or. &
                .not. allocated(vix(i)%side)) then
                n = -1
                return
            end if
            if (size(vix(i)%price) /= size(vix(i)%strike) .or. size(vix(i)%side) /= size(vix(i)%strike) .or. &
                .not. (vix(i)%futures > 0)) then
                n = -1
                return
            end if
            n = n + size(vix(i)%strike)
        end do
    end function row_count

    pure function heston_vector(p) result(x)
        type(heston_parameters), intent(in) :: p
        real(dp) :: x(np)

        x = [p%v0, p%kappa, p%theta, p%sigma, p%rho]
    end function heston_vector

    pure function three_halves_vector(p) result(x)
        type(three_halves_parameters), intent(in) :: p
        real(dp) :: x(np)

        x = [p%v0, p%kappa, p%theta, p%epsilon, p%rho]
    end function three_halves_vector
end module qf_vix_joint

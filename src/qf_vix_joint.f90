! Joint SPX + VIX calibration of one Heston model, as a diagnostic: the same
! parameters price SPX options (COS, Fourier fallback), VIX futures
! (heston_vix_future) and VIX options (heston_vix_option_strip). Residual blocks are
! weighted separately and reported separately, so one can see what fitting VIX
! costs on SPX and vice versa. A one-factor Heston model cannot produce an
! upward VIX smile, so on market data the VIX-option block will not fit.
module qf_vix_joint
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_ill_conditioned, qf_call, qf_put
    use qf_heston, only: heston_parameters, heston_result, heston_cos_price_strip, heston_price_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_fit_linalg, only: solve, jacobian_rank
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    implicit none
    private
    integer, parameter :: np = 5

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

    public :: fit_heston_spx_vix, heston_spx_vix_residuals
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
        real(dp) :: lo(np), hi(np), width(np), x(np), z(np), gradient(np), projected(np), delta(np)
        real(dp) :: a(np,np), normal(np,np), cost, trial_cost, lambda, nan, blocks(3)
        real(dp), allocatable :: r(:), rnew(:), jac(:,:)
        integer :: n, limit, i, j, trial
        logical :: ok, accepted, converged

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = vix_joint_fit_result(heston_parameters(nan, nan, nan, nan, nan), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        lo = vector(lower)
        hi = vector(upper)
        if (.not. all(ieee_is_finite([lo, hi, vector(start), weights]))) return
        if (any(lo >= hi) .or. any(vector(start) < lo) .or. any(vector(start) > hi)) return
        if (any(lo(1:4) < 0) .or. any(hi(1:4) > 100) .or. lo(5) <= -1 .or. hi(5) >= 1) return
        if (any(weights < 0) .or. all(weights == 0)) return
        if (size(futures_price) /= size(futures_maturity)) return
        n = row_count(spx, futures_maturity, vix)
        if (n < np) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        if (limit < 1 .or. limit > 1000) return
        width = hi - lo
        x = (vector(start) - lo)/width
        allocate(r(n), rnew(n), jac(n, np))

        out%status = qf_no_convergence
        call residuals(lo + width*x, r, blocks, ok, out%evaluations)
        if (.not. ok) return
        cost = 0.5_dp*dot_product(r, r)
        lambda = 1.0e-3_dp
        converged = .false.
        do i = 1, limit
            call jacobian(x, r, jac, ok, out%evaluations)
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
                        call residuals(lo + width*z, rnew, blocks, ok, out%evaluations)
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
                ! down to the pricers' noise (COS at 1e-8 moves prices ~1e-11 of spot).
                converged = maxval(abs(projected)) < 1.0e-6_dp*sqrt(max(2*cost*maxval(abs(normal)), tiny(1.0_dp))) &
                    .or. sqrt(2*cost/n) < 1.0e-9_dp
                exit
            end if
            out%iterations = out%iterations + 1
            x = z
            r = rnew
            cost = trial_cost
            lambda = max(1.0e-12_dp, lambda*0.25_dp)
        end do
        out%model = params(lo + width*x)
        call residuals(lo + width*x, r, blocks, ok, out%evaluations)
        out%rmse = sqrt(2*cost/n)
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
        out%at_bound = any(x <= 1.0e-8_dp .or. x >= 1 - 1.0e-8_dp)
        call jacobian(x, r, jac, ok, out%evaluations)
        if (ok) out%rank = jacobian_rank(jac)
        if (converged) then
            out%status = qf_ok
            if (out%rank < np) out%status = qf_ill_conditioned
        end if
    contains
        pure subroutine residuals(theta, res, block_rmse, success, calls)
            real(dp), intent(in) :: theta(np)
            real(dp), intent(out) :: res(:), block_rmse(3)
            logical, intent(out) :: success
            integer, intent(inout) :: calls

            calls = calls + 1
            call heston_spx_vix_residuals(params(theta), spx, futures_maturity, futures_price, vix, weights, &
                res, block_rmse, success)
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
    end function fit_heston_spx_vix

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
        type(heston_result), allocatable :: values(:)
        type(heston_vix_future_result) :: fut
        type(heston_vix_option_result), allocatable :: opt(:)
        real(dp) :: ss(3), e
        integer :: i, j, m, off, counts(3), nf
        integer(int64) :: ne

        ok = .false.
        res = ieee_value(0.0_dp, ieee_quiet_nan)
        block_rmse = ieee_value(0.0_dp, ieee_quiet_nan)
        ss = 0
        counts = 0
        off = 0
        do i = 1, size(spx)
            m = size(spx(i)%strike)
            allocate(values(m))
            ! COS tolerance 1e-8: tighter requests can need ~50000 terms at strongly
            ! negative rho and short maturity, while 1e-8 stays within ~3e-11 of spot.
            call heston_cos_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, spx(i)%rate, &
                spx(i)%dividend_yield, model, values, ne, nf, 1.0e-8_dp)
            if (any(values%status /= qf_ok)) call heston_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, &
                spx(i)%maturity, spx(i)%rate, spx(i)%dividend_yield, model, values, ne, nf, 1.0e-11_dp)
            if (any(values%status /= qf_ok)) return
            do j = 1, m
                e = (values(j)%price - spx(i)%price(j))/spx(i)%spot
                if (allocated(spx(i)%weight)) e = e*spx(i)%weight(j)
                ss(1) = ss(1) + e*e
                res(off + j) = weights(1)*e
            end do
            counts(1) = counts(1) + m
            off = off + m
            deallocate(values)
        end do
        do i = 1, size(futures_maturity)
            fut = heston_vix_future(model, futures_maturity(i))
            if (fut%status /= qf_ok) return
            e = (fut%price - futures_price(i))/futures_price(i)
            ss(2) = ss(2) + e*e
            res(off + i) = weights(2)*e
        end do
        counts(2) = size(futures_maturity)
        off = off + size(futures_maturity)
        do i = 1, size(vix)
            allocate(opt(size(vix(i)%strike)))
            call heston_vix_option_strip(vix(i)%side, model, vix(i)%strike, vix(i)%maturity, vix(i)%rate, opt)
            if (any(opt%status /= qf_ok)) return
            do j = 1, size(vix(i)%strike)
                e = (opt(j)%price - vix(i)%price(j))/vix(i)%futures
                ss(3) = ss(3) + e*e
                res(off + j) = weights(3)*e
            end do
            deallocate(opt)
            counts(3) = counts(3) + size(vix(i)%strike)
            off = off + size(vix(i)%strike)
        end do
        where (counts > 0) block_rmse = sqrt(ss/max(counts, 1))
        ok = .true.
    end subroutine heston_spx_vix_residuals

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

    pure function params(x) result(p)
        real(dp), intent(in) :: x(np)
        type(heston_parameters) :: p

        p = heston_parameters(x(1), x(2), x(3), x(4), x(5))
    end function params

    pure function vector(p) result(x)
        type(heston_parameters), intent(in) :: p
        real(dp) :: x(np)

        x = [p%v0, p%kappa, p%theta, p%sigma, p%rho]
    end function vector
end module qf_vix_joint

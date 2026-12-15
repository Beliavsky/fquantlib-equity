! European options on any positive Y with E[Y] = F from the characteristic
! function phi of ln(Y/F), by the Lewis (2001) formula
!   call = df (F - sqrt(F K)/pi int_0^inf Re[exp(i u k) phi(u - i/2)]/(u^2 + 1/4) du),
! k = ln(F/K), puts by parity. The integral is evaluated on an exp-sinh grid
! u = uscale exp(pi/2 sinh t), refined by halving until every strike changes by
! at most tol max(F, K); the upper cut is found from the integrand's bound.
! (The same scheme as qf_svvj, here with the characteristic function passed in.)
module qf_lewis
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_call, qf_put
    implicit none
    private
    real(dp), parameter :: pi = acos(-1.0_dp)
    complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)

    abstract interface
        ! phi(u) = E[(Y/F)^(i u)] at complex u; status qf_ok or a failure.
        pure subroutine lewis_cf(u, phi, status)
            import :: dp
            complex(dp), intent(in) :: u
            complex(dp), intent(out) :: phi
            integer, intent(out) :: status
        end subroutine lewis_cf
    end interface

    public :: lewis_cf, lewis_strip
contains
    ! side(j) qf_call or qf_put (others are skipped, price NaN); uscale ~ 1/(sd
    ! of ln Y). status(j): qf_ok, qf_no_convergence, or qf_invalid.
    pure subroutine lewis_strip(cf, side, forward, discount, strike, uscale, tolerance, price, estimated_error, &
            status, evaluations)
        procedure(lewis_cf) :: cf
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: forward, discount, strike(:), uscale, tolerance
        real(dp), intent(out) :: price(:), estimated_error(:)
        integer, intent(out) :: status(:), evaluations
        real(dp), allocatable :: logk(:), total(:), previous(:), scale(:)
        logical, allocatable :: use(:)
        real(dp) :: h, tlo, thi, cut, bound1, bound2, nan
        integer :: n, j, level, i, imin, imax, st
        logical :: failed

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        n = size(strike)
        price = nan
        estimated_error = nan
        status = qf_invalid
        evaluations = 0
        if (size(side) /= n .or. size(price) /= n .or. size(estimated_error) /= n .or. size(status) /= n) return
        if (.not. all(ieee_is_finite([forward, discount, uscale, tolerance]))) return
        if (forward <= 0 .or. discount <= 0 .or. uscale <= 0 .or. tolerance <= 0) return
        allocate(use(n))
        use = (side == qf_call .or. side == qf_put) .and. ieee_is_finite(strike)
        where (use) use = strike > 0
        if (.not. any(use)) return
        allocate(logk(n), total(n), previous(n), scale(n))
        logk = 0
        where (use) logk = log(forward/strike)
        scale = 0
        where (use) scale = sqrt(forward*strike)/pi
        cut = 1.0e-3_dp*tolerance

        tlo = -4
        thi = 0
        failed = .false.
        do
            thi = thi + 0.5_dp
            if (thi > 4) exit
            call weight_bound(thi, bound1, evaluations, failed)
            if (failed) return
            if (bound1 < cut) then
                call weight_bound(thi + 0.5_dp, bound2, evaluations, failed)
                if (failed) then
                    failed = .false.
                    exit
                end if
                if (bound2 < cut) exit
            end if
        end do

        h = 0.5_dp
        imin = floor(tlo/h)
        imax = ceiling(thi/h)
        total = 0
        do i = imin, imax
            call add(i*h, total, evaluations, failed)
            if (failed) return
        end do
        total = h*total
        do level = 2, 9
            previous = total
            h = 0.5_dp*h
            imin = floor(tlo/h)
            imax = ceiling(thi/h)
            total = 0
            do i = imin, imax
                if (mod(i, 2) == 0) cycle
                call add(i*h, total, evaluations, failed)
                if (failed) return
            end do
            total = 0.5_dp*previous + h*total
            if (level >= 3 .and. all(.not. use .or. scale*abs(total - previous) <= tolerance*max(forward, strike))) exit
        end do
        st = qf_ok
        if (level > 9) st = qf_no_convergence
        do j = 1, n
            if (.not. use(j)) cycle
            price(j) = discount*(forward - scale(j)*total(j))
            if (side(j) == qf_put) price(j) = price(j) - discount*(forward - strike(j))
            price(j) = max(price(j), 0.0_dp)
            estimated_error(j) = discount*scale(j)*abs(total(j) - previous(j))
            status(j) = st
        end do
    contains
        pure subroutine weight_bound(tt, bound, calls, fail)
            real(dp), intent(in) :: tt
            real(dp), intent(out) :: bound
            integer, intent(inout) :: calls
            logical, intent(inout) :: fail
            complex(dp) :: phi
            real(dp) :: u
            integer :: s

            u = uscale*exp(0.5_dp*pi*sinh(tt))
            bound = 0
            if (u > 1.0e8_dp) return
            call cf(cmplx(u, -0.5_dp, dp), phi, s)
            calls = calls + 1
            if (s /= qf_ok) then
                fail = .true.
                return
            end if
            bound = abs(phi)*u*0.5_dp*pi*cosh(tt)/(u*u + 0.25_dp)*maxval(scale)
        end subroutine weight_bound

        pure subroutine add(tt, acc, calls, fail)
            real(dp), intent(in) :: tt
            real(dp), intent(inout) :: acc(:)
            integer, intent(inout) :: calls
            logical, intent(inout) :: fail
            complex(dp) :: phi
            real(dp) :: u, jac
            integer :: s

            u = uscale*exp(0.5_dp*pi*sinh(tt))
            jac = u*0.5_dp*pi*cosh(tt)
            if (jac == 0 .or. u > 1.0e8_dp) return
            call cf(cmplx(u, -0.5_dp, dp), phi, s)
            calls = calls + 1
            if (s /= qf_ok) then
                fail = .true.
                return
            end if
            where (use) acc = acc + jac*real(exp(ci*u*logk)*phi)/(u*u + 0.25_dp)
        end subroutine add
    end subroutine lewis_strip
end module qf_lewis

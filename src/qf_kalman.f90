! Kalman filter for linear Gaussian state-space models with diagonal
! measurement noise:
!   state        x_t = c + T x_{t-1} + w_t,   w_t ~ N(0, Q)
!   measurement  y_t = d_t + Z_t x_t + e_t,   e_t ~ N(0, diag(h))
! Observations are processed one at a time (exact when the measurement noise
! is diagonal), so no matrix is inverted and missing values (NaN) are
! simply skipped. kalman_update adds each observation's Gaussian
! log-likelihood term (prediction-error decomposition).
module qf_kalman
    use qf_equity, only: dp
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none
    private

    public :: kalman_predict, kalman_update

    real(dp), parameter :: log2pi = 1.8378770664093453_dp

contains

    ! a <- c + T a,  P <- T P T' + Q
    pure subroutine kalman_predict(a, p, c, t, q)
        real(dp), intent(inout) :: a(:), p(:, :)
        real(dp), intent(in) :: c(:), t(:, :), q(:, :)

        a = c + matmul(t, a)
        p = matmul(t, matmul(p, transpose(t))) + q
        p = 0.5_dp*(p + transpose(p))
    end subroutine kalman_predict

    ! Update the predicted state (a, P) with y (NaN = missing). ll is the
    ! sum of the log-likelihood terms of the observed values, nobs their
    ! number. v(i) is the prediction error y - d - Z a before observation i is
    ! used and f(i) its variance (NaN for missing values). ok is false if a
    ! prediction-error variance is not positive.
    pure subroutine kalman_update(a, p, y, d, z, h, ll, nobs, v, f, ok)
        real(dp), intent(inout) :: a(:), p(:, :)
        real(dp), intent(in) :: y(:), d(:), z(:, :), h(:)
        real(dp), intent(out) :: ll
        integer, intent(out) :: nobs
        real(dp), intent(out), optional :: v(:), f(:)
        logical, intent(out), optional :: ok
        real(dp) :: pz(size(a)), zi(size(a)), fi, vi, rf
        integer :: i, j, l, ns

        ns = size(a)
        ll = 0
        nobs = 0
        if (present(v)) v = ieee_value_nan()
        if (present(f)) f = ieee_value_nan()
        if (present(ok)) ok = .true.
        do i = 1, size(y)
            if (ieee_is_nan(y(i))) cycle
            zi = z(i, :)
            do l = 1, ns
                pz(l) = dot_product(p(l, :), zi)
            end do
            fi = dot_product(zi, pz) + h(i)
            if (.not. (fi > 0)) then
                if (present(ok)) ok = .false.
                ll = -huge(1.0_dp)
                return
            end if
            vi = y(i) - d(i) - dot_product(zi, a)
            ll = ll - 0.5_dp*(log2pi + log(fi) + vi*vi/fi)
            nobs = nobs + 1
            if (present(v)) v(i) = vi
            if (present(f)) f(i) = fi
            rf = 1/fi
            a = a + pz*(vi*rf)
            ! P <- P - pz pz' / f, written so that P stays exactly symmetric
            ! (pz(l) pz(j) = pz(j) pz(l)), with no symmetrizing pass
            do j = 1, ns
                do l = 1, ns
                    p(l, j) = p(l, j) - (pz(l)*pz(j))*rf
                end do
            end do
        end do
    end subroutine kalman_update

    pure real(dp) function ieee_value_nan() result(x)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        x = ieee_value(0.0_dp, ieee_quiet_nan)
    end function ieee_value_nan
end module qf_kalman

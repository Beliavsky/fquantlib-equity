! Log-linear Realized GARCH (Hansen, Huang and Shek 2012) in the form of
! Huang, Wang and Hansen (2017) and Tong and Huang (2020), for daily returns
! R_t and a daily realized measure of variance x_t > 0:
!
!   R_t       = lambda sqrt(h_t) - h_t/2 + sqrt(h_t) z_t,
!   log h_t+1 = omega + beta log h_t + tau1 z_t + tau2 (z_t^2 - 1) + gamma sigma u_t,
!   log x_t   = xi + phi log h_t + delta1 z_t + delta2 (z_t^2 - 1) + sigma u_t,
!
! z_t and u_t independent standard normal (the risk-free rate is taken as 0,
! so lambda prices the whole mean return). u_t is the part of the realized
! measure not explained by h_t and the return shock; gamma says how much of
! it feeds into tomorrow's variance (gamma = 0: an EGARCH-type model driven by
! returns alone, whose return likelihood does not involve the measurement
! equation). The persistence of log h is beta; log h_1 starts at its
! stationary mean omega/(1 - beta).
!
! The log-likelihood is l = l_R + l_x with
!   l_R = -1/2 sum [log 2 pi + log h_t + z_t^2],
!   l_x = -1/2 sum [log 2 pi + 2 log sigma + u_t^2],
! l_R being comparable with that of any GARCH model with normal shocks.
! Maximum likelihood by BFGS with finite differences on the mean log-likelihood; standard errors from
! the Hessian and the sandwich with one cluster per day.
module qf_realized_garch
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    implicit none
    private

    integer, parameter, public :: rg_np = 11
    integer, parameter, public :: rg_lambda = 1, rg_omega = 2, rg_beta = 3, rg_tau1 = 4, rg_tau2 = 5, &
        rg_gamma = 6, rg_xi = 7, rg_phi = 8, rg_delta1 = 9, rg_delta2 = 10, rg_sigma = 11
    character(len=6), parameter, public :: rg_names(rg_np) = [character(len=6) :: 'lambda', 'omega', &
        'beta', 'tau1', 'tau2', 'gamma', 'xi', 'phi', 'delta1', 'delta2', 'sigma']
    real(dp), parameter :: log_2pi = 1.8378770664093454836_dp

    type, public :: rg_params
        real(dp) :: lambda = 0.03_dp, omega = -0.3_dp, beta = 0.97_dp, tau1 = -0.1_dp, tau2 = 0.05_dp, &
            gamma = 0.3_dp, xi = -0.5_dp, phi = 1, delta1 = -0.05_dp, delta2 = 0.1_dp, sigma = 0.5_dp
    end type rg_params

    type, public :: rg_result
        type(rg_params) :: p
        real(dp) :: loglik = 0, loglik_r = 0, loglik_x = 0
        integer :: iterations = 0
        logical :: converged = .false.
        logical :: free(rg_np) = .false.
        real(dp) :: value(rg_np) = 0, se(rg_np) = 0, se_naive(rg_np) = 0
    end type rg_result

    public :: rg_filter, rg_fit, rg_vector, rg_from_vector
contains
    pure function rg_vector(p) result(v)
        type(rg_params), intent(in) :: p
        real(dp) :: v(rg_np)

        v = [p%lambda, p%omega, p%beta, p%tau1, p%tau2, p%gamma, p%xi, p%phi, p%delta1, p%delta2, p%sigma]
    end function rg_vector

    pure function rg_from_vector(v) result(p)
        real(dp), intent(in) :: v(rg_np)
        type(rg_params) :: p

        p = rg_params(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), v(11))
    end function rg_from_vector

    ! logh(t), z(t), u(t) and the per-day log-likelihood parts; logh has n + 1
    ! entries (the last is the forecast for the day after the sample).
    pure subroutine rg_filter(p, r, x, logh, z, u, lr, lx)
        type(rg_params), intent(in) :: p
        real(dp), intent(in) :: r(:), x(:)
        real(dp), intent(out) :: logh(size(r) + 1), z(size(r)), u(size(r)), lr(size(r)), lx(size(r))
        real(dp) :: sh
        integer :: t

        logh(1) = p%omega/(1 - p%beta)
        do t = 1, size(r)
            sh = exp(0.5_dp*logh(t))
            z(t) = (r(t) - p%lambda*sh + 0.5_dp*sh*sh)/sh
            u(t) = (log(x(t)) - p%xi - p%phi*logh(t) - p%delta1*z(t) - p%delta2*(z(t)**2 - 1))/p%sigma
            lr(t) = -0.5_dp*(log_2pi + logh(t) + z(t)**2)
            lx(t) = -0.5_dp*(log_2pi + 2*log(p%sigma) + u(t)**2)
            logh(t + 1) = p%omega + p%beta*logh(t) + p%tau1*z(t) + p%tau2*(z(t)**2 - 1) + p%gamma*p%sigma*u(t)
            ! keep the recursion finite for wild trial parameters
            logh(t + 1) = max(-30.0_dp, min(0.0_dp, logh(t + 1)))
        end do
    end subroutine rg_filter

    ! Maximum likelihood from start (and from the built-in starts when
    ! several is present and true); parameters not free are held.
    subroutine rg_fit(r, x, start, free, res, several)
        real(dp), intent(in) :: r(:), x(:)
        type(rg_params), intent(in) :: start
        logical, intent(in) :: free(rg_np)
        type(rg_result), intent(out) :: res
        logical, intent(in), optional :: several
        real(dp) :: t0(rg_np), f, fbest, lvar
        real(dp), allocatable :: v(:), vbest(:)
        type(rg_params) :: s(4)
        integer :: k, ns, it
        logical :: conv

        ns = 1
        s(1) = start
        if (present(several)) then
            if (several) then
                lvar = log(sum(r**2)/size(r))
                ns = 4
                s(2:4) = start
                s(2)%beta = 0.9_dp
                s(3)%beta = 0.98_dp
                s(3)%gamma = 0.1_dp
                s(4)%beta = 0.95_dp
                s(4)%tau1 = -0.2_dp
                s(4)%sigma = 0.8_dp
                do k = 2, 4
                    s(k)%omega = (1 - s(k)%beta)*lvar
                    s(k)%xi = sum(log(x))/size(x) - s(k)%phi*lvar
                    if (.not. free(rg_gamma)) s(k)%gamma = start%gamma
                end do
            end if
        end if
        fbest = huge(1.0_dp)
        do k = 1, ns
            t0 = pack_p(s(k))
            v = pack(t0, free)
            call bfgs_minimize_fd(objective, v, 3000, 1.0e-5_dp, f, it, conv, h_fd=1.0e-6_dp)
            if (f < fbest) then
                fbest = f
                vbest = v
                res%iterations = it
                res%converged = conv
                res%p = unpack_p(unpack(v, free, t0))
            end if
        end do
        res%free = free
        call totals(res%p, r, x, res%loglik, res%loglik_r, res%loglik_x)
        call standard_errors(r, x, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l, a, b

            call totals(unpack_p(unpack(vv, free, t0)), r, x, l, a, b)
            ff = -l/size(r)
        end subroutine objective
    end subroutine rg_fit

    subroutine totals(p, r, x, l, l_r, l_x)
        type(rg_params), intent(in) :: p
        real(dp), intent(in) :: r(:), x(:)
        real(dp), intent(out) :: l, l_r, l_x
        real(dp) :: logh(size(r) + 1), z(size(r)), u(size(r)), lr(size(r)), lx(size(r))

        l = -huge(1.0_dp)
        l_r = l
        l_x = l
        if (abs(p%beta) >= 0.9999_dp .or. p%sigma <= 0) return
        call rg_filter(p, r, x, logh, z, u, lr, lx)
        l_r = sum(lr)
        l_x = sum(lx)
        l = l_r + l_x
        if (l /= l) then
            l = -huge(1.0_dp)
            l_r = l
            l_x = l
        end if
    end subroutine totals

    ! sigma by its log; all else raw
    pure function pack_p(p) result(t)
        type(rg_params), intent(in) :: p
        real(dp) :: t(rg_np)

        t = rg_vector(p)
        t(rg_sigma) = log(p%sigma)
    end function pack_p

    pure function unpack_p(t) result(p)
        real(dp), intent(in) :: t(rg_np)
        type(rg_params) :: p
        real(dp) :: v(rg_np)

        v = t
        v(rg_sigma) = exp(t(rg_sigma))
        p = rg_from_vector(v)
    end function unpack_p

    subroutine standard_errors(r, x, res)
        real(dp), intent(in) :: r(:), x(:)
        type(rg_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: th(rg_np), tp(rg_np), tm(rg_np), f0, fpp, fpm, fmp, fmm
        real(dp) :: lp(size(r)), lm(size(r))
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k
        logical :: ok

        res%value = rg_vector(res%p)
        res%se = 0
        res%se_naive = 0
        th = pack_p(res%p)
        ix = pack([(i, i = 1, rg_np)], res%free)
        m = size(ix)
        allocate(hs(m, m), hi(m, m), sc(size(r), m), jac(rg_np, m))
        f0 = ll_at(th)
        do i = 1, m
            do j = i, m
                if (i == j) then
                    tp = th
                    tp(ix(i)) = tp(ix(i)) + hh
                    tm = th
                    tm(ix(i)) = tm(ix(i)) - hh
                    hs(i, i) = -(ll_at(tp) - 2*f0 + ll_at(tm))/hh**2
                else
                    tp = th
                    tp(ix(i)) = tp(ix(i)) + hh
                    tp(ix(j)) = tp(ix(j)) + hh
                    fpp = ll_at(tp)
                    tp(ix(j)) = tp(ix(j)) - 2*hh
                    fpm = ll_at(tp)
                    tp(ix(i)) = tp(ix(i)) - 2*hh
                    fmm = ll_at(tp)
                    tp(ix(j)) = tp(ix(j)) + 2*hh
                    fmp = ll_at(tp)
                    hs(i, j) = -(fpp - fpm - fmp + fmm)/(4*hh*hh)
                    hs(j, i) = hs(i, j)
                end if
            end do
            tp = th
            tp(ix(i)) = tp(ix(i)) + hd
            call per_day(tp, lp)
            tm = th
            tm(ix(i)) = tm(ix(i)) - hd
            call per_day(tm, lm)
            sc(:, i) = (lp - lm)/(2*hd)
            jac(:, i) = (rg_vector(unpack_p(tp)) - rg_vector(unpack_p(tm)))/(2*hd)
        end do
        call invert(hs, hi, ok)
        if (.not. ok) return
        vc = matmul(hi, matmul(matmul(transpose(sc), sc), hi))
        do k = 1, rg_np
            res%se(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(vc, jac(k, :)))))
            res%se_naive(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(hi, jac(k, :)))))
        end do
    contains
        real(dp) function ll_at(t) result(l)
            real(dp), intent(in) :: t(rg_np)
            real(dp) :: a, b

            call totals(unpack_p(t), r, x, l, a, b)
        end function ll_at

        subroutine per_day(t, l)
            real(dp), intent(in) :: t(rg_np)
            real(dp), intent(out) :: l(:)
            real(dp) :: logh(size(r) + 1), z(size(r)), u(size(r)), lr(size(r)), lx(size(r))

            call rg_filter(unpack_p(t), r, x, logh, z, u, lr, lx)
            l = lr + lx
        end subroutine per_day
    end subroutine standard_errors

    pure subroutine invert(a, ainv, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ainv(:, :)
        logical, intent(out) :: ok
        real(dp) :: w(size(a, 1), 2*size(a, 1)), row(2*size(a, 1))
        integer :: n, i, j, p

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do i = 1, n
            w(i, n + i) = 1
        end do
        ok = .false.
        do i = 1, n
            p = maxloc(abs(w(i:n, i)), 1) + i - 1
            if (abs(w(p, i)) <= tiny(1.0_dp)) return
            if (p /= i) then
                row = w(i, :)
                w(i, :) = w(p, :)
                w(p, :) = row
            end if
            w(i, :) = w(i, :)/w(i, i)
            do j = 1, n
                if (j /= i) w(j, :) = w(j, :) - w(j, i)*w(i, :)
            end do
        end do
        ainv = w(:, n + 1:)
        ok = .true.
    end subroutine invert
end module qf_realized_garch

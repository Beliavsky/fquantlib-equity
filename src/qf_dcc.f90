! Bivariate dynamic conditional correlation (DCC) for standardized residuals,
! the second step of a two-step DCC-GARCH (Engle 2002), with the asymmetric
! term of Cappiello, Engle and Sheppard (2006) and a correlation target that
! may depend on covariates.
!
! e_t (2-vector) has unit conditional variances and correlation rho_t:
!   Q_t = (1 - a - b) S_t - g Nbar + a e_{t-1} e_{t-1}' + g n_{t-1} n_{t-1}' + b Q_{t-1}
!   rho_t = Q12/sqrt(Q11 Q22)
! S_t has unit diagonal and off-diagonal tanh(c0 + c1 x1_{t-1} + c2 x2_{t-1})
! (constant when c1 = c2 = 0); n_i = e_i 1[sgn_i e_i < 0], with sgn giving
! each series' "bad news" direction (for the S&P 500 and VXX: down for the
! first, up for the second), and Nbar the mean of n n' over the days in the
! likelihood. a = b = g = 0
! is a static correlation, possibly driven by the covariates. Q_1 = S_1.
! Q stays positive definite only while (1 - a - b) S_t - g Nbar does; points
! where it fails get no likelihood (the fit treats them as infeasible).
!
! The density is the bivariate Student t with unit variances (nu > 2), or
! the normal (nu = 0). Estimation is by maximum likelihood over the second
! step only; the standard errors are sandwich ones with each day a cluster and
! ignore the estimation error of the first step.
module qf_dcc
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    implicit none
    private

    integer, parameter, public :: dcc_np = 7
    integer, parameter, public :: dcc_a = 1, dcc_b = 2, dcc_g = 3, dcc_nu = 4, dcc_c0 = 5, dcc_c1 = 6, dcc_c2 = 7
    character(len=3), parameter, public :: dcc_names(dcc_np) = [character(len=3) :: 'a', 'b', 'g', 'nu', 'c0', &
        'c1', 'c2']

    type, public :: dcc_params
        real(dp) :: a = 0.03_dp, b = 0.9_dp, g = 0, nu = 0, c(0:2) = 0
        real(dp) :: sgn(2) = [1, 1]
    end type dcc_params

    type, public :: dcc_result
        type(dcc_params) :: p
        real(dp) :: loglik = 0
        integer :: iterations = 0
        logical :: converged = .false.
        logical :: free(dcc_np) = .false.
        real(dp) :: value(dcc_np) = 0, se(dcc_np) = 0, se_naive(dcc_np) = 0
    end type dcc_result

    public :: dcc_filter, dcc_fit, dcc_logpdf
contains
    ! log density of e with unit variances and correlation rho
    pure real(dp) function dcc_logpdf(e1, e2, rho, nu) result(l)
        real(dp), intent(in) :: e1, e2, rho, nu
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: q, om

        om = 1 - rho*rho
        q = (e1*e1 - 2*rho*e1*e2 + e2*e2)/om
        if (nu <= 0) then
            l = -log(2*pi) - 0.5_dp*log(om) - 0.5_dp*q
        else
            l = log_gamma(0.5_dp*(nu + 2)) - log_gamma(0.5_dp*nu) - log(pi*(nu - 2)) - 0.5_dp*log(om) &
                - 0.5_dp*(nu + 2)*log(1 + q/(nu - 2))
        end if
    end function dcc_logpdf

    ! correlation rho(t) and log density ll(t) (0 where not used); ok false if
    ! Q leaves the positive-definite cone
    pure subroutine dcc_filter(p, e, x, use, rho, ll, ok)
        type(dcc_params), intent(in) :: p
        real(dp), intent(in) :: e(:, :), x(:, :)   ! e(2, n), x(2, n): covariates at the start of t
        logical, intent(in) :: use(:)
        real(dp), intent(out) :: rho(:), ll(:)
        logical, intent(out) :: ok
        real(dp) :: q11, q22, q12, nbar(3), n1, n2, s, w
        integer :: t, nt

        nt = size(e, 2)
        ! Nbar over the days in the likelihood only (no look-ahead when the
        ! filter runs past the estimation window)
        nbar = 0
        do t = 1, nt
            if (.not. use(t)) cycle
            n1 = e(1, t)*merge(1.0_dp, 0.0_dp, p%sgn(1)*e(1, t) < 0)
            n2 = e(2, t)*merge(1.0_dp, 0.0_dp, p%sgn(2)*e(2, t) < 0)
            nbar = nbar + [n1*n1, n2*n2, n1*n2]
        end do
        nbar = nbar/max(1, count(use))
        ok = .true.
        w = 1 - p%a - p%b
        do t = 1, nt
            s = tanh(p%c(0) + p%c(1)*x(1, t) + p%c(2)*x(2, t))
            if (t == 1) then
                q11 = 1
                q22 = 1
                q12 = s
            else
                n1 = e(1, t - 1)*merge(1.0_dp, 0.0_dp, p%sgn(1)*e(1, t - 1) < 0)
                n2 = e(2, t - 1)*merge(1.0_dp, 0.0_dp, p%sgn(2)*e(2, t - 1) < 0)
                q11 = w - p%g*nbar(1) + p%a*e(1, t - 1)**2 + p%g*n1*n1 + p%b*q11
                q22 = w - p%g*nbar(2) + p%a*e(2, t - 1)**2 + p%g*n2*n2 + p%b*q22
                q12 = w*s - p%g*nbar(3) + p%a*e(1, t - 1)*e(2, t - 1) + p%g*n1*n2 + p%b*q12
            end if
            if (q11 <= 0 .or. q22 <= 0) then
                ok = .false.
                rho(t:) = 0
                ll(t:) = 0
                return
            end if
            rho(t) = q12/sqrt(q11*q22)
            if (abs(rho(t)) >= 0.9999_dp) then
                ok = .false.
                rho(t:) = 0
                ll(t:) = 0
                return
            end if
            if (use(t)) then
                ll(t) = dcc_logpdf(e(1, t), e(2, t), rho(t), p%nu)
            else
                ll(t) = 0
            end if
        end do
    end subroutine dcc_filter

    ! Maximum likelihood from start; parameters not free are held. For nu = 0
    ! in start the density is normal and nu is not free.
    subroutine dcc_fit(e, x, use, start, free, res)
        real(dp), intent(in) :: e(:, :), x(:, :)
        logical, intent(in) :: use(:)
        type(dcc_params), intent(in) :: start
        logical, intent(in) :: free(dcc_np)
        type(dcc_result), intent(out) :: res
        real(dp) :: t0(dcc_np), f
        real(dp), allocatable :: v(:)
        logical :: fr(dcc_np)

        fr = free
        if (start%nu <= 0) fr(dcc_nu) = .false.
        t0 = pack_p(start)
        v = pack(t0, fr)
        call bfgs_minimize_fd(objective, v, 1000, 1.0e-4_dp, f, res%iterations, res%converged, h_fd=1.0e-5_dp)
        res%p = unpack_p(unpack(v, fr, t0), start)
        res%loglik = -f
        res%free = fr
        call standard_errors(e, x, use, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff

            ff = -total(unpack_p(unpack(vv, fr, t0), start), e, x, use)
        end subroutine objective
    end subroutine dcc_fit

    real(dp) function total(p, e, x, use) result(l)
        type(dcc_params), intent(in) :: p
        real(dp), intent(in) :: e(:, :), x(:, :)
        logical, intent(in) :: use(:)
        real(dp) :: rho(size(e, 2)), ll(size(e, 2))
        logical :: ok

        if (p%a + p%b >= 0.999_dp .or. (p%nu > 0 .and. p%nu <= 2.01_dp)) then
            l = -huge(1.0_dp)
            return
        end if
        call dcc_filter(p, e, x, use, rho, ll, ok)
        if (.not. ok) then
            l = -huge(1.0_dp)
        else
            l = sum(ll)
            if (l /= l) l = -huge(1.0_dp)
        end if
    end function total

    ! a, b, g: logs (a = b = 0 held exactly by not freeing them at 0)
    pure function pack_p(p) result(t)
        type(dcc_params), intent(in) :: p
        real(dp) :: t(dcc_np)

        t(dcc_a) = log(max(p%a, 1.0e-300_dp))
        t(dcc_b) = log(max(p%b, 1.0e-300_dp))
        t(dcc_g) = log(max(p%g, 1.0e-300_dp))
        t(dcc_nu) = log(max(p%nu - 2, 1.0e-6_dp))
        t(dcc_c0:dcc_c2) = p%c
    end function pack_p

    pure function unpack_p(t, like) result(p)
        real(dp), intent(in) :: t(dcc_np)
        type(dcc_params), intent(in) :: like
        type(dcc_params) :: p

        p = like
        p%a = merge(0.0_dp, exp(t(dcc_a)), t(dcc_a) < -600)
        p%b = merge(0.0_dp, exp(t(dcc_b)), t(dcc_b) < -600)
        p%g = merge(0.0_dp, exp(t(dcc_g)), t(dcc_g) < -600)
        if (like%nu > 0) p%nu = 2 + exp(t(dcc_nu))
        p%c = t(dcc_c0:dcc_c2)
    end function unpack_p

    pure function natural(p) result(v)
        type(dcc_params), intent(in) :: p
        real(dp) :: v(dcc_np)

        v = [p%a, p%b, p%g, p%nu, p%c]
    end function natural

    subroutine standard_errors(e, x, use, res)
        real(dp), intent(in) :: e(:, :), x(:, :)
        logical, intent(in) :: use(:)
        type(dcc_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: th(dcc_np), tp(dcc_np), tm(dcc_np), f0, fpp, fpm, fmp, fmm, rho(size(e, 2)), lp(size(e, 2)), &
            lm(size(e, 2))
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k
        logical :: ok

        res%value = natural(res%p)
        th = pack_p(res%p)
        ix = pack([(i, i = 1, dcc_np)], res%free)
        m = size(ix)
        allocate(hs(m, m), hi(m, m), sc(size(e, 2), m), jac(dcc_np, m))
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
            call dcc_filter(unpack_p(tp, res%p), e, x, use, rho, lp, ok)
            tm = th
            tm(ix(i)) = tm(ix(i)) - hd
            call dcc_filter(unpack_p(tm, res%p), e, x, use, rho, lm, ok)
            sc(:, i) = (lp - lm)/(2*hd)
            jac(:, i) = (natural(unpack_p(tp, res%p)) - natural(unpack_p(tm, res%p)))/(2*hd)
        end do
        call invert(hs, hi, ok)
        if (.not. ok) return
        vc = matmul(hi, matmul(matmul(transpose(sc), sc), hi))
        do k = 1, dcc_np
            res%se(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(vc, jac(k, :)))))
            res%se_naive(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(hi, jac(k, :)))))
        end do
    contains
        real(dp) function ll_at(t) result(l)
            real(dp), intent(in) :: t(dcc_np)

            l = total(unpack_p(t, res%p), e, x, use)
        end function ll_at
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
end module qf_dcc

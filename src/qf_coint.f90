! Unit-root and cointegration tests: augmented Dickey-Fuller (ADF) with BIC
! lag choice, Engle-Granger, Johansen trace and maximum-eigenvalue tests
! (constant restricted to the cointegration space, optional unrestricted
! exogenous regressors such as centered seasonal dummies) with a
! likelihood-ratio test of a known cointegrating vector, and simulated null
! distributions at the sample size.
!
! ADF: dy_t = a y_{t-1} + sum_{i<=p} c_i dy_{t-i} + d_t' delta + e_t, with
! t = a/se(a); p chosen by BIC over 0..pmax on a common sample. Under the
! unit-root null t has a Dickey-Fuller distribution that depends on the
! deterministic terms d; coint_adf_sim simulates it with Gaussian random
! walks of the same length and the same d.
! Engle-Granger: y_1 is regressed on d and y_2..y_n, and the residual's ADF
! t (no deterministic terms) is compared with its simulated distribution for
! n independent random walks.
! Johansen: the VECM dy_t = alpha beta' (y_{t-1}, 1) + sum_{i<k} G_i dy_{t-i}
! + D_t' phi + e_t (Johansen's case 2, the constant only inside the
! cointegrating relations; D centered exogenous regressors). The
! eigenvalues lambda_1 >= ... solve |lambda S11 - S10 S00^-1 S01| = 0;
! trace(r) = -T sum_{i>r} log(1 - lambda_i) and max(r) = -T log(1 -
! lambda_{r+1}). Under rank r the statistics have the distributions of the
! rank-0 statistics in dimension n - r, which coint_johansen_sim simulates.
! coint_johansen_lr tests beta = H phi for rank 1: LR = T log((1 -
! lambda*_1)/(1 - lambda_1)), chi-square with n + 1 - s degrees of freedom
! (s the columns of H).
module qf_coint
    use qf_equity, only: dp
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    private

    type, public :: adf_result
        real(dp) :: t = 0, a = 0, se = 0
        integer :: p = 0, nobs = 0
        logical :: ok = .false.
    end type adf_result

    type, public :: johansen_result
        integer :: n = 0, k = 1, nobs = 0
        real(dp), allocatable :: lambda(:)       ! (n) eigenvalues, descending
        real(dp), allocatable :: trace(:), maxeig(:)   ! (n) for r = 0..n-1
        real(dp), allocatable :: beta(:, :)      ! (n+1, n) eigenvectors (last row: constant), column j for lambda_j
        real(dp), allocatable :: alpha(:, :)     ! (n, n) loadings, column j for beta_j
        logical :: ok = .false.
    end type johansen_result

    public :: coint_ols, coint_adf, coint_adf_sim, coint_eg, coint_eg_sim, coint_johansen, coint_johansen_sim, &
        coint_johansen_lr, coint_var_bic, coint_seed, coint_left_p, coint_right_p, coint_quantile, coint_chi2_p

contains

    ! ------------------------------------------------------------ linear algebra

    ! OLS of y on x: coefficients b, residuals e, standard errors se
    ! (homoskedastic), ok false if x'x is singular
    pure subroutine coint_ols(x, y, b, e, se, ok)
        real(dp), intent(in) :: x(:, :), y(:)
        real(dp), intent(out) :: b(size(x, 2)), e(size(y)), se(size(x, 2))
        logical, intent(out) :: ok
        real(dp) :: xx(size(x, 2), size(x, 2)), xi(size(x, 2), size(x, 2)), s2
        integer :: k, j

        k = size(x, 2)
        if (k == 0) then
            e = y
            ok = .true.
            return
        end if
        xx = matmul(transpose(x), x)
        call spd_inverse(xx, xi, ok)
        if (.not. ok) then
            b = 0
            e = y
            se = 0
            return
        end if
        b = matmul(xi, matmul(transpose(x), y))
        e = y - matmul(x, b)
        s2 = sum(e**2)/max(size(y) - k, 1)
        do j = 1, k
            se(j) = sqrt(max(s2*xi(j, j), 0.0_dp))
        end do
    end subroutine coint_ols

    ! residuals of each column of y on x (y unchanged if x has no columns)
    pure subroutine resid_on(x, y, r, ok)
        real(dp), intent(in) :: x(:, :), y(:, :)
        real(dp), intent(out) :: r(size(y, 1), size(y, 2))
        logical, intent(out) :: ok
        real(dp) :: xx(size(x, 2), size(x, 2)), xi(size(x, 2), size(x, 2))

        ok = .true.
        if (size(x, 2) == 0) then
            r = y
            return
        end if
        xx = matmul(transpose(x), x)
        call spd_inverse(xx, xi, ok)
        if (.not. ok) then
            r = y
            return
        end if
        r = y - matmul(x, matmul(xi, matmul(transpose(x), y)))
    end subroutine resid_on

    pure subroutine cholesky(a, l, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: l(size(a, 1), size(a, 1))
        logical, intent(out) :: ok
        integer :: i, j, n
        real(dp) :: s

        n = size(a, 1)
        l = 0
        ok = .false.
        do j = 1, n
            s = a(j, j) - sum(l(j, 1:j - 1)**2)
            if (s <= 0) return
            l(j, j) = sqrt(s)
            do i = j + 1, n
                l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
        ok = .true.
    end subroutine cholesky

    ! inverse of a lower-triangular matrix
    pure subroutine lower_inverse(l, li)
        real(dp), intent(in) :: l(:, :)
        real(dp), intent(out) :: li(size(l, 1), size(l, 1))
        integer :: i, j, n

        n = size(l, 1)
        li = 0
        do j = 1, n
            li(j, j) = 1/l(j, j)
            do i = j + 1, n
                li(i, j) = -sum(l(i, j:i - 1)*li(j:i - 1, j))/l(i, i)
            end do
        end do
    end subroutine lower_inverse

    pure subroutine spd_inverse(a, ai, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: ai(size(a, 1), size(a, 1))
        logical, intent(out) :: ok
        real(dp) :: l(size(a, 1), size(a, 1)), li(size(a, 1), size(a, 1))

        call cholesky(a, l, ok)
        if (.not. ok) then
            ai = 0
            return
        end if
        call lower_inverse(l, li)
        ai = matmul(transpose(li), li)
    end subroutine spd_inverse

    ! eigenvalues (descending) and orthonormal eigenvectors of a symmetric
    ! matrix by cyclic Jacobi rotations
    pure subroutine sym_eigen(a0, w, v)
        real(dp), intent(in) :: a0(:, :)
        real(dp), intent(out) :: w(size(a0, 1)), v(size(a0, 1), size(a0, 1))
        real(dp) :: a(size(a0, 1), size(a0, 1)), th, t, c, s, tmp(size(a0, 1))
        integer :: n, p, q, sweep, i, j
        integer :: idx(size(a0, 1))

        n = size(a0, 1)
        a = a0
        v = 0
        do i = 1, n
            v(i, i) = 1
        end do
        do sweep = 1, 100
            if (sum(a**2) - sum([(a(i, i)**2, i = 1, n)]) < 1.0e-24_dp*max(sum(a**2), tiny(1.0_dp))) exit
            do p = 1, n - 1
                do q = p + 1, n
                    if (abs(a(p, q)) < tiny(1.0_dp)) cycle
                    th = (a(q, q) - a(p, p))/(2*a(p, q))
                    t = sign(1.0_dp, th)/(abs(th) + sqrt(th*th + 1))
                    c = 1/sqrt(t*t + 1)
                    s = t*c
                    tmp = a(:, p)
                    a(:, p) = c*tmp - s*a(:, q)
                    a(:, q) = s*tmp + c*a(:, q)
                    tmp = a(p, :)
                    a(p, :) = c*tmp - s*a(q, :)
                    a(q, :) = s*tmp + c*a(q, :)
                    tmp = v(:, p)
                    v(:, p) = c*tmp - s*v(:, q)
                    v(:, q) = s*tmp + c*v(:, q)
                end do
            end do
        end do
        w = [(a(i, i), i = 1, n)]
        ! sort descending
        idx = [(i, i = 1, n)]
        do i = 2, n
            j = i
            do while (j > 1)
                if (w(idx(j - 1)) >= w(idx(j))) exit
                p = idx(j)
                idx(j) = idx(j - 1)
                idx(j - 1) = p
                j = j - 1
            end do
        end do
        w = w(idx)
        v = v(:, idx)
    end subroutine sym_eigen

    ! ------------------------------------------------------------------- ADF

    ! ADF regression of y with deterministic regressors d (T x kd, aligned
    ! with y; kd may be 0); p >= 0 fixes the lags, p < 0 chooses 0..pmax by BIC
    pure subroutine coint_adf(y, d, pmax, res, pfix)
        real(dp), intent(in) :: y(:), d(:, :)
        integer, intent(in) :: pmax
        type(adf_result), intent(out) :: res
        integer, intent(in), optional :: pfix
        integer :: nt, p, plo, phi, t0, m, best
        real(dp) :: bic, bbest
        type(adf_result) :: r1

        nt = size(y)
        plo = 0
        phi = pmax
        if (present(pfix)) then
            if (pfix >= 0) then
                plo = pfix
                phi = pfix
            end if
        end if
        t0 = phi + 2                     ! first t with dy_{t-phi} available
        m = nt - t0 + 1
        bbest = huge(1.0_dp)
        best = plo
        do p = plo, phi
            call adf_fit(y, d, p, t0, r1, bic)
            if (r1%ok .and. bic < bbest) then
                bbest = bic
                best = p
                res = r1
            end if
        end do
        if (m < 10) res%ok = .false.
    end subroutine coint_adf

    pure subroutine adf_fit(y, d, p, t0, res, bic)
        real(dp), intent(in) :: y(:), d(:, :)
        integer, intent(in) :: p, t0
        type(adf_result), intent(out) :: res
        real(dp), intent(out) :: bic
        real(dp), allocatable :: x(:, :), dy(:), b(:), e(:), se(:)
        integer :: nt, m, k, i, t, j

        nt = size(y)
        m = nt - t0 + 1
        k = 1 + p + size(d, 2)
        allocate(x(m, k), dy(m), b(k), e(m), se(k))
        do t = t0, nt
            i = t - t0 + 1
            dy(i) = y(t) - y(t - 1)
            x(i, 1) = y(t - 1)
            do j = 1, p
                x(i, 1 + j) = y(t - j) - y(t - j - 1)
            end do
            if (size(d, 2) > 0) x(i, 2 + p:) = d(t, :)
        end do
        call coint_ols(x, dy, b, e, se, res%ok)
        res%a = b(1)
        res%se = se(1)
        res%t = b(1)/max(se(1), tiny(1.0_dp))
        res%p = p
        res%nobs = m
        bic = m*log(sum(e**2)/m) + k*log(real(m, dp))
    end subroutine adf_fit

    ! simulated ADF t statistics under the unit-root null: Gaussian random
    ! walks of length size(d, 1) (or nt), fixed lag p, the same d
    subroutine coint_adf_sim(nt, d, p, reps, tsim)
        integer, intent(in) :: nt, p, reps
        real(dp), intent(in) :: d(:, :)
        real(dp), intent(out) :: tsim(reps)
        real(dp) :: y(nt)
        type(adf_result) :: r
        integer :: i

        do i = 1, reps
            call random_walk(y)
            call coint_adf(y, d, p, r, pfix=p)
            tsim(i) = r%t
        end do
    end subroutine coint_adf_sim

    ! ------------------------------------------------------------- Engle-Granger

    ! y(:, 1) on d and y(:, 2:); residual ADF (no deterministic terms) with
    ! BIC lags up to pmax; b holds the coefficients on d then y(:, 2:)
    pure subroutine coint_eg(y, d, pmax, b, res)
        real(dp), intent(in) :: y(:, :), d(:, :)
        integer, intent(in) :: pmax
        real(dp), intent(out) :: b(size(d, 2) + size(y, 2) - 1)
        type(adf_result), intent(out) :: res
        real(dp) :: x(size(y, 1), size(d, 2) + size(y, 2) - 1), e(size(y, 1)), se(size(b)), none(size(y, 1), 0)
        logical :: ok

        x(:, 1:size(d, 2)) = d
        x(:, size(d, 2) + 1:) = y(:, 2:)
        call coint_ols(x, y(:, 1), b, e, se, ok)
        call coint_adf(e, none, pmax, res)
        if (.not. ok) res%ok = .false.
    end subroutine coint_eg

    subroutine coint_eg_sim(nt, n, d, p, reps, tsim)
        integer, intent(in) :: nt, n, p, reps
        real(dp), intent(in) :: d(:, :)
        real(dp), intent(out) :: tsim(reps)
        real(dp) :: y(nt, n), b(size(d, 2) + n - 1)
        type(adf_result) :: r
        integer :: i, j

        do i = 1, reps
            do j = 1, n
                call random_walk(y(:, j))
            end do
            call coint_eg(y, d, p, b, r)
            if (p >= 0) then
                ! fixed lag: refit the residual ADF at lag p
                call eg_fixed(y, d, p, r)
            end if
            tsim(i) = r%t
        end do
    end subroutine coint_eg_sim

    subroutine eg_fixed(y, d, p, r)
        real(dp), intent(in) :: y(:, :), d(:, :)
        integer, intent(in) :: p
        type(adf_result), intent(out) :: r
        real(dp) :: x(size(y, 1), size(d, 2) + size(y, 2) - 1), e(size(y, 1)), b(size(x, 2)), se(size(x, 2)), &
            none(size(y, 1), 0)
        logical :: ok

        x(:, 1:size(d, 2)) = d
        x(:, size(d, 2) + 1:) = y(:, 2:)
        call coint_ols(x, y(:, 1), b, e, se, ok)
        call coint_adf(e, none, p, r, pfix=p)
    end subroutine eg_fixed

    ! ---------------------------------------------------------------- Johansen

    ! the moment matrices of the case-2 VECM with k lags in levels
    pure subroutine johansen_moments(y, k, d, s00, s01, s11, nobs, ok, r0, r1)
        real(dp), intent(in) :: y(:, :), d(:, :)
        integer, intent(in) :: k
        real(dp), intent(out) :: s00(size(y, 2), size(y, 2)), s01(size(y, 2), size(y, 2) + 1), &
            s11(size(y, 2) + 1, size(y, 2) + 1)
        integer, intent(out) :: nobs
        logical, intent(out) :: ok
        real(dp), allocatable, intent(out), optional :: r0(:, :), r1(:, :)
        real(dp), allocatable :: z(:, :), dy(:, :), yl(:, :), a0(:, :), a1(:, :)
        integer :: nt, n, t, i, j, m

        nt = size(y, 1)
        n = size(y, 2)
        m = nt - k
        nobs = m
        allocate(z(m, n*(k - 1) + size(d, 2)), dy(m, n), yl(m, n + 1), a0(m, n), a1(m, n + 1))
        do t = k + 1, nt
            i = t - k
            dy(i, :) = y(t, :) - y(t - 1, :)
            yl(i, 1:n) = y(t - 1, :)
            yl(i, n + 1) = 1
            do j = 1, k - 1
                z(i, (j - 1)*n + 1:j*n) = y(t - j, :) - y(t - j - 1, :)
            end do
            if (size(d, 2) > 0) z(i, n*(k - 1) + 1:) = d(t, :)
        end do
        call resid_on(z, dy, a0, ok)
        if (.not. ok) return
        call resid_on(z, yl, a1, ok)
        if (.not. ok) return
        s00 = matmul(transpose(a0), a0)/m
        s01 = matmul(transpose(a0), a1)/m
        s11 = matmul(transpose(a1), a1)/m
        if (present(r0)) r0 = a0
        if (present(r1)) r1 = a1
    end subroutine johansen_moments

    ! eigenvalues and vectors of |lambda S11 - S10 S00^-1 S01| = 0 for the
    ! columns of h (beta = h phi); returns the leading n eigenpairs
    pure subroutine johansen_eigen(s00, s01, s11, h, lam, vec, ok)
        real(dp), intent(in) :: s00(:, :), s01(:, :), s11(:, :), h(:, :)
        real(dp), intent(out) :: lam(size(h, 2)), vec(size(h, 1), size(h, 2))
        logical, intent(out) :: ok
        real(dp) :: s00i(size(s00, 1), size(s00, 1)), a(size(h, 2), size(h, 2)), b(size(h, 2), size(h, 2)), &
            l(size(h, 2), size(h, 2)), li(size(h, 2), size(h, 2)), c(size(h, 2), size(h, 2)), w(size(h, 2), size(h, 2))

        call spd_inverse(s00, s00i, ok)
        if (.not. ok) return
        a = matmul(transpose(h), matmul(transpose(s01), matmul(s00i, matmul(s01, h))))
        b = matmul(transpose(h), matmul(s11, h))
        call cholesky(b, l, ok)
        if (.not. ok) return
        call lower_inverse(l, li)
        c = matmul(li, matmul(a, transpose(li)))
        c = 0.5_dp*(c + transpose(c))
        call sym_eigen(c, lam, w)
        vec = matmul(h, matmul(transpose(li), w))
        lam = max(0.0_dp, min(lam, 1 - 1.0e-12_dp))
    end subroutine johansen_eigen

    pure subroutine coint_johansen(y, k, d, res)
        real(dp), intent(in) :: y(:, :), d(:, :)
        integer, intent(in) :: k
        type(johansen_result), intent(out) :: res
        real(dp) :: s00(size(y, 2), size(y, 2)), s01(size(y, 2), size(y, 2) + 1), s11(size(y, 2) + 1, size(y, 2) + 1), &
            h(size(y, 2) + 1, size(y, 2) + 1), lam(size(y, 2) + 1), vec(size(y, 2) + 1, size(y, 2) + 1)
        integer :: n, i, r

        n = size(y, 2)
        res%n = n
        res%k = k
        call johansen_moments(y, k, d, s00, s01, s11, res%nobs, res%ok)
        if (.not. res%ok) return
        h = 0
        do i = 1, n + 1
            h(i, i) = 1
        end do
        call johansen_eigen(s00, s01, s11, h, lam, vec, res%ok)
        if (.not. res%ok) return
        res%lambda = lam(1:n)
        allocate(res%trace(n), res%maxeig(n))
        do r = 0, n - 1
            res%trace(r + 1) = -res%nobs*sum(log(1 - lam(r + 1:n)))
            res%maxeig(r + 1) = -res%nobs*log(1 - lam(r + 1))
        end do
        res%beta = vec(:, 1:n)
        ! with beta' S11 beta = I, alpha = S01 beta
        res%alpha = matmul(s01, res%beta)
    end subroutine coint_johansen

    ! LR test of beta = h phi for cointegrating rank 1 (h: (n+1) x s);
    ! lr, its degrees of freedom and the restricted vector
    pure subroutine coint_johansen_lr(y, k, d, h, lr, df, brest, ok)
        real(dp), intent(in) :: y(:, :), d(:, :), h(:, :)
        integer, intent(in) :: k
        real(dp), intent(out) :: lr, brest(size(h, 1))
        integer, intent(out) :: df
        logical, intent(out) :: ok
        real(dp) :: s00(size(y, 2), size(y, 2)), s01(size(y, 2), size(y, 2) + 1), s11(size(y, 2) + 1, size(y, 2) + 1), &
            hi(size(y, 2) + 1, size(y, 2) + 1), lam(size(y, 2) + 1), vec(size(y, 2) + 1, size(y, 2) + 1), &
            lr_(size(h, 2)), vr(size(h, 1), size(h, 2))
        integer :: n, i, nobs

        n = size(y, 2)
        call johansen_moments(y, k, d, s00, s01, s11, nobs, ok)
        if (.not. ok) return
        hi = 0
        do i = 1, n + 1
            hi(i, i) = 1
        end do
        call johansen_eigen(s00, s01, s11, hi, lam, vec, ok)
        if (.not. ok) return
        call johansen_eigen(s00, s01, s11, h, lr_, vr, ok)
        if (.not. ok) return
        lr = nobs*log((1 - lr_(1))/(1 - lam(1)))
        df = n + 1 - size(h, 2)
        brest = vr(:, 1)
    end subroutine coint_johansen_lr

    ! simulated trace and maximum-eigenvalue statistics for rank 0 in
    ! dimension m (independent random walks), lag k, regressors d
    subroutine coint_johansen_sim(nt, m, k, d, reps, trs, mxs)
        integer, intent(in) :: nt, m, k, reps
        real(dp), intent(in) :: d(:, :)
        real(dp), intent(out) :: trs(reps), mxs(reps)
        real(dp) :: y(nt, m)
        type(johansen_result) :: r
        integer :: i, j

        do i = 1, reps
            do j = 1, m
                call random_walk(y(:, j))
            end do
            call coint_johansen(y, k, d, r)
            trs(i) = r%trace(1)
            mxs(i) = r%maxeig(1)
        end do
    end subroutine coint_johansen_sim

    ! VAR lag order in levels (1..kmax) by BIC, on a common sample, with a
    ! constant and the regressors d
    pure integer function coint_var_bic(y, kmax, d) result(kbest)
        real(dp), intent(in) :: y(:, :), d(:, :)
        integer, intent(in) :: kmax
        real(dp), allocatable :: x(:, :), yy(:, :), e(:, :)
        real(dp) :: bic, bbest, sig(size(y, 2), size(y, 2)), l(size(y, 2), size(y, 2))
        integer :: nt, n, k, m, t, i, j
        logical :: ok

        nt = size(y, 1)
        n = size(y, 2)
        m = nt - kmax
        bbest = huge(1.0_dp)
        kbest = 1
        do k = 1, kmax
            allocate(x(m, 1 + n*k + size(d, 2)), yy(m, n), e(m, n))
            do t = kmax + 1, nt
                i = t - kmax
                yy(i, :) = y(t, :)
                x(i, 1) = 1
                do j = 1, k
                    x(i, 1 + (j - 1)*n + 1:1 + j*n) = y(t - j, :)
                end do
                if (size(d, 2) > 0) x(i, 2 + n*k:) = d(t, :)
            end do
            call resid_on(x, yy, e, ok)
            sig = matmul(transpose(e), e)/m
            call cholesky(sig, l, ok)
            if (ok) then
                bic = m*2*sum(log([(l(j, j), j = 1, n)])) + n*size(x, 2)*log(real(m, dp))
                if (bic < bbest) then
                    bbest = bic
                    kbest = k
                end if
            end if
            deallocate(x, yy, e)
        end do
    end function coint_var_bic

    ! ---------------------------------------------------------------- helpers

    subroutine coint_seed(s)
        integer, intent(in) :: s
        integer :: n, i
        integer, allocatable :: sd(:)

        call random_seed(size=n)
        allocate(sd(n))
        sd = [(s*7919 + 104729*i, i = 1, n)]
        call random_seed(put=sd)
    end subroutine coint_seed

    subroutine random_walk(y)
        real(dp), intent(out) :: y(:)
        real(dp) :: u(2*((size(y) + 1)/2)), z(size(u))
        integer :: i, n

        n = size(u)/2
        call random_number(u)
        u = max(u, 1.0e-300_dp)
        do i = 1, n
            z(2*i - 1) = sqrt(-2*log(u(2*i - 1)))*cos(6.283185307179586_dp*u(2*i))
            z(2*i) = sqrt(-2*log(u(2*i - 1)))*sin(6.283185307179586_dp*u(2*i))
        end do
        y(1) = z(1)
        do i = 2, size(y)
            y(i) = y(i - 1) + z(i)
        end do
    end subroutine random_walk

    ! share of simulated values at or below x (left-tail p-value)
    pure real(dp) function coint_left_p(x, sim) result(p)
        real(dp), intent(in) :: x, sim(:)
        p = (count(sim <= x) + 1.0_dp)/(size(sim) + 1)
    end function coint_left_p

    pure real(dp) function coint_right_p(x, sim) result(p)
        real(dp), intent(in) :: x, sim(:)
        p = (count(sim >= x) + 1.0_dp)/(size(sim) + 1)
    end function coint_right_p

    pure real(dp) function coint_quantile(sim, q) result(v)
        real(dp), intent(in) :: sim(:), q
        real(dp) :: s(size(sim)), t
        integer :: i, j, n

        s = sim
        n = size(s)
        do i = 2, n
            t = s(i)
            j = i - 1
            do while (j >= 1)
                if (s(j) <= t) exit
                s(j + 1) = s(j)
                j = j - 1
            end do
            s(j + 1) = t
        end do
        v = s(max(1, min(n, nint(q*(n - 1)) + 1)))
    end function coint_quantile

    ! upper-tail chi-square probability for integer df (series for the
    ! regularized incomplete gamma)
    pure real(dp) function coint_chi2_p(x, df) result(p)
        real(dp), intent(in) :: x
        integer, intent(in) :: df
        real(dp) :: a, s, term, xx
        integer :: i

        if (x <= 0) then
            p = 1
            return
        end if
        a = 0.5_dp*df
        xx = 0.5_dp*x
        ! lower regularized gamma P(a, xx) by series
        term = 1/a
        s = term
        do i = 1, 1000
            term = term*xx/(a + i)
            s = s + term
            if (term < 1.0e-15_dp*s) exit
        end do
        p = 1 - exp(-xx + a*log(xx) - log_gamma(a))*s
        p = max(0.0_dp, min(1.0_dp, p))
    end function coint_chi2_p

end module qf_coint

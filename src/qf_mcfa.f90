! The multi-commodity feedback affine (MCFA) model of Casassus, Liu and Tang
! ("Economic linkages, relative scarcity, and commodity futures returns",
! Review of Financial Studies 26(5), 2013, Section 2; the maximal
! multi-commodity model of their 2012 note, SSRN 2143561), for two
! commodities, estimated by Kalman filter from two panels of log futures.
!
! State Y = (x1, x2, eta1, eta2), x_i = ln S_i. Risk-neutral dynamics (their
! eqs. 16-21), constant rate r:
!   dY = (U_Q(t) + Q Y) dt + dZ,  Q = [[B_Q, A], [0, K]],
!   A = [[-1, a12], [a21, -1]], K = diag(-k1, -k2),
!   U_Q(t) = (r - s1^2/2, r - s2^2/2, chi1_Q + w1(t), chi2_Q + w2(t)),
!   w_i(t) = sc_i cos(2 pi t) + ss_i sin(2 pi t),
! Z with covariance {rho_ij s_i s_j} (i, j = 1..4). The convenience yields
! are delta = -B_Q x - A eta (their eqs. 14 and 18), so b_Q(i, j), j /= i,
! is the dependence of delta_i on the relative scarcity x_i - x_j.
! Physical dynamics (their eqs. 22-25): Q_P = [[B_P, A], [0, K]] and
! U_P(t) = (mu1_P, mu2_P, chi1_P + w1(t), chi2_P + w2(t)).
! Nested models: correlated CCD (b12 = b21 = 0 under Q and P, a12 = a21 = 0)
! and correlated Gibson-Schwartz (all b and a zero).
!
! Futures (their Proposition 3, with the seasonal integrated exactly):
!   ln F_i(t, t + tau) = G_i(tau) Y + int_0^tau G_i(u) U_Q(t + tau - u) du
!                        + 1/2 int_0^tau G_i(u) Sigma G_i(u)' du,
! G = exp(Q tau). Q is block triangular, so its eigenvalues are those of
! B_Q and -k1, -k2, with eigenvectors (v, 0) for B_Q's and
! (-(B_Q + k_j I)^{-1} A e_j, e_j) for -k_j; with Q = V diag(lam) V^{-1} the
! three integrals are sums of int_0^tau e^{c u} du over complex c. When V is
! ill-conditioned (a defective B_Q, or k_j close to minus an eigenvalue of
! B_Q) the coefficients come instead from the exponential of the augmented
! 7 x 7 drift of (Y, 1, cos 2 pi t, sin 2 pi t) and Van Loan's integral.
! The physical transition is exact the same way. Measurement: ln F plus
! N(0, e^2), one e for all series (their Appendix C), e >= 1e-4. The state
! starts at the first date's nearest log futures prices, eta solving
! delta = 0, with P = diag(0.1^2, 0.1^2, 1, 1); the first date's likelihood is
! dropped.
!
! Parameter vector (natural units): 1-4 b11_Q, b12_Q, b21_Q, b22_Q, 5 a12,
! 6 a21, 7 k1, 8 k2, 9-10 chi_Q, 11-14 s1..s4, 15-20 rho12, rho13, rho14,
! rho23, rho24, rho34, 21-24 b11_P, b12_P, b21_P, b22_P, 25-26 mu_P,
! 27-28 chi_P, 29 sc1, 30 ss1, 31 sc2, 32 ss2, 33 e. The optimizer works in
! coordinates where chi_Q, chi_P and mu_P are replaced by the long-run
! convenience yields, the gap between the physical and risk-neutral eta
! means, and the physical drift of x at the sample centre (mcfa_get_means),
! so that a free chi or mu moves with the feedbacks; with b or a fixed the
! mapping is the same, and a fixed chi or mu is not supported.
module qf_mcfa
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_kalman, only: kalman_predict, kalman_update
    use qf_ccd, only: ccd_expm
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    integer, parameter, public :: mc_np = 33
    integer, parameter, public :: mc_b11q = 1, mc_b12q = 2, mc_b21q = 3, mc_b22q = 4, mc_a12 = 5, mc_a21 = 6, &
        mc_k1 = 7, mc_k2 = 8, mc_chi1q = 9, mc_chi2q = 10, mc_s1 = 11, mc_rho12 = 15, mc_rho13 = 16, &
        mc_rho14 = 17, mc_rho23 = 18, mc_rho24 = 19, mc_rho34 = 20, mc_b11p = 21, mc_b12p = 22, mc_b21p = 23, &
        mc_b22p = 24, mc_mu1p = 25, mc_mu2p = 26, mc_chi1p = 27, mc_chi2p = 28, mc_sc1 = 29, mc_ss1 = 30, &
        mc_sc2 = 31, mc_ss2 = 32, mc_e = 33
    real(dp), parameter, public :: mc_e_floor = 1.0e-4_dp
    character(len=6), parameter, public :: mc_names(mc_np) = [character(len=6) :: &
        'b11Q', 'b12Q', 'b21Q', 'b22Q', 'a12', 'a21', 'k1', 'k2', 'chi1Q', 'chi2Q', 's1', 's2', 's3', 's4', &
        'rho12', 'rho13', 'rho14', 'rho23', 'rho24', 'rho34', 'b11P', 'b12P', 'b21P', 'b22P', 'mu1P', 'mu2P', &
        'chi1P', 'chi2P', 'sc1', 'ss1', 'sc2', 'ss2', 'e']
    real(dp), parameter :: twopi = 6.283185307179586477_dp

    ! ns series on n dates t (years): commodity com(j) (1 or 2), years to
    ! expiry tau and log futures lf (NaN = missing); r the constant rate.
    type, public :: mcfa_data
        integer :: n = 0, ns = 0
        real(dp) :: r = 0.04_dp, xbar(2) = 0          ! xbar: centre of the log prices
        character(len=10), allocatable :: date(:)
        integer, allocatable :: com(:)
        real(dp), allocatable :: t(:), tau(:, :), lf(:, :)
    end type mcfa_data

    type, public :: mcfa_result
        real(dp), allocatable :: p(:), se(:), se_naive(:)
        logical, allocatable :: free(:)
        real(dp) :: loglik = 0
        integer :: iterations = 0
        logical :: converged = .false.
    end type mcfa_result

    ! eigen-decomposition of Q and the projected drift and covariance
    type, public :: mcfa_eigen
        logical :: ok = .false.
        complex(dp) :: lam(4), v(4, 4), vi(4, 4), wu(4), ws(4), s(4, 4)
    end type mcfa_eigen

    public :: mcfa_corr, mcfa_cov, mcfa_drift, mcfa_eig, mcfa_futures_coef, mcfa_futures_ref, mcfa_transition
    public :: mcfa_filter, mcfa_loglik, mcfa_fit, mcfa_valid, mcfa_futures_corr, mcfa_rho_from_chol
    public :: mcfa_get_means, mcfa_set_means

contains

    pure function mcfa_corr(p) result(rr)
        real(dp), intent(in) :: p(:)
        real(dp) :: rr(4, 4)
        integer :: i

        rr = 0
        do i = 1, 4
            rr(i, i) = 1
        end do
        rr(1, 2) = p(mc_rho12)
        rr(1, 3) = p(mc_rho13)
        rr(1, 4) = p(mc_rho14)
        rr(2, 3) = p(mc_rho23)
        rr(2, 4) = p(mc_rho24)
        rr(3, 4) = p(mc_rho34)
        rr = rr + transpose(rr)
        do i = 1, 4
            rr(i, i) = 1
        end do
    end function mcfa_corr

    pure function mcfa_cov(p) result(cc)
        real(dp), intent(in) :: p(:)
        real(dp) :: cc(4, 4), rr(4, 4)
        integer :: i, j

        rr = mcfa_corr(p)
        do j = 1, 4
            do i = 1, 4
                cc(i, j) = rr(i, j)*p(mc_s1 + i - 1)*p(mc_s1 + j - 1)
            end do
        end do
    end function mcfa_cov

    ! Drift matrix and constant drift (seasonal excluded) under Q or P.
    pure subroutine mcfa_drift(p, r, physical, qm, u)
        real(dp), intent(in) :: p(:), r
        logical, intent(in) :: physical
        real(dp), intent(out) :: qm(4, 4), u(4)
        integer :: o

        o = merge(mc_b11p - 1, mc_b11q - 1, physical)
        qm = 0
        qm(1, 1:2) = [p(o + 1), p(o + 2)]
        qm(2, 1:2) = [p(o + 3), p(o + 4)]
        qm(1, 3:4) = [-1.0_dp, p(mc_a12)]
        qm(2, 3:4) = [p(mc_a21), -1.0_dp]
        qm(3, 3) = -p(mc_k1)
        qm(4, 4) = -p(mc_k2)
        if (physical) then
            u = [p(mc_mu1p), p(mc_mu2p), p(mc_chi1p), p(mc_chi2p)]
        else
            u = [r - 0.5_dp*p(mc_s1)**2, r - 0.5_dp*p(mc_s1 + 1)**2, p(mc_chi1q), p(mc_chi2q)]
        end if
    end subroutine mcfa_drift

    ! The 7 x 7 drift of (Y, 1, cos 2 pi t, sin 2 pi t)
    pure function augmented(p, r, physical) result(m)
        real(dp), intent(in) :: p(:), r
        logical, intent(in) :: physical
        real(dp) :: m(7, 7), qm(4, 4), u(4)

        call mcfa_drift(p, r, physical, qm, u)
        m = 0
        m(1:4, 1:4) = qm
        m(1:4, 5) = u
        m(3:4, 6) = [p(mc_sc1), p(mc_sc2)]
        m(3:4, 7) = [p(mc_ss1), p(mc_ss2)]
        m(6, 7) = -twopi
        m(7, 6) = twopi
    end function augmented

    ! int_0^tau e^{c u} du
    pure elemental complex(dp) function cint(c, tau)
        complex(dp), intent(in) :: c
        real(dp), intent(in) :: tau
        complex(dp) :: z

        z = c*tau
        if (abs(z) < 1.0e-4_dp) then
            cint = tau*(1 + z/2 + z*z/6 + z*z*z/24)
        else
            cint = (exp(z) - 1)/c
        end if
    end function cint

    ! int_0^tau e^{c u} du given ez = e^{c tau}
    pure elemental complex(dp) function cfrac(ez, c, tau)
        complex(dp), intent(in) :: ez, c
        real(dp), intent(in) :: tau
        complex(dp) :: z

        z = c*tau
        if (abs(z) < 1.0e-4_dp) then
            cfrac = tau*(1 + z/2 + z*z/6 + z*z*z/24)
        else
            cfrac = (ez - 1)/c
        end if
    end function cfrac

    ! Eigen-decomposition of Q and the drift, seasonal and covariance in its
    ! basis; e%ok is false when V is ill-conditioned.
    pure subroutine mcfa_eig(p, r, e)
        real(dp), intent(in) :: p(:), r
        type(mcfa_eigen), intent(out) :: e
        real(dp) :: qm(4, 4), u(4), b(2, 2), am(2, 2), scale, dj
        complex(dp) :: tr, disc, lb(2), c1(2), c2(2), vb(2, 2), vbi(2, 2), det, um(2, 2), sig(4, 4)
        integer :: k, j

        call mcfa_drift(p, r, .false., qm, u)
        b = qm(1:2, 1:2)
        am = qm(1:2, 3:4)
        scale = max(maxval(abs(b)), 1.0e-3_dp)
        tr = b(1, 1) + b(2, 2)
        disc = sqrt(cmplx(0.25_dp*(b(1, 1) - b(2, 2))**2 + b(1, 2)*b(2, 1), 0.0_dp, dp))
        lb = [tr/2 + disc, tr/2 - disc]
        if (maxval(abs(b - 0.5_dp*real(tr)*reshape([1, 0, 0, 1], [2, 2]))) < 1.0e-12_dp*scale) then
            vb = reshape([cmplx(1, 0, dp), cmplx(0, 0, dp), cmplx(0, 0, dp), cmplx(1, 0, dp)], [2, 2])
        else
            do k = 1, 2
                c1 = [cmplx(b(1, 2), 0.0_dp, dp), lb(k) - b(1, 1)]
                c2 = [lb(k) - b(2, 2), cmplx(b(2, 1), 0.0_dp, dp)]
                if (sum(abs(c1)**2) >= sum(abs(c2)**2)) then
                    vb(:, k) = c1/sqrt(sum(abs(c1)**2))
                else
                    vb(:, k) = c2/sqrt(sum(abs(c2)**2))
                end if
            end do
        end if
        det = vb(1, 1)*vb(2, 2) - vb(1, 2)*vb(2, 1)
        if (abs(det) < 1.0e-7_dp) return
        vbi = reshape([vb(2, 2), -vb(2, 1), -vb(1, 2), vb(1, 1)], [2, 2])/det
        do j = 1, 2
            ! (B + k_j I) u = -A e_j, k_j = -qm(2 + j, 2 + j)
            dj = (b(1, 1) - qm(2 + j, 2 + j))*(b(2, 2) - qm(2 + j, 2 + j)) - b(1, 2)*b(2, 1)
            if (abs(dj) < 1.0e-6_dp*max(scale, abs(qm(2 + j, 2 + j)))**2) return
            um(1, j) = -((b(2, 2) - qm(2 + j, 2 + j))*am(1, j) - b(1, 2)*am(2, j))/dj
            um(2, j) = -(-b(2, 1)*am(1, j) + (b(1, 1) - qm(2 + j, 2 + j))*am(2, j))/dj
        end do
        e%lam = [lb(1), lb(2), cmplx(qm(3, 3), 0.0_dp, dp), cmplx(qm(4, 4), 0.0_dp, dp)]
        e%v = 0
        e%v(1:2, 1:2) = vb
        e%v(1:2, 3:4) = um
        e%v(3, 3) = 1
        e%v(4, 4) = 1
        e%vi = 0
        e%vi(1:2, 1:2) = vbi
        e%vi(1:2, 3:4) = -matmul(vbi, um)
        e%vi(3, 3) = 1
        e%vi(4, 4) = 1
        e%wu = matmul(e%vi, cmplx(u, 0.0_dp, dp))
        e%ws = matmul(e%vi, [cmplx(0, 0, dp), cmplx(0, 0, dp), cmplx(p(mc_sc1), -p(mc_ss1), dp), &
            cmplx(p(mc_sc2), -p(mc_ss2), dp)])
        sig = cmplx(mcfa_cov(p), 0.0_dp, dp)
        e%s = matmul(e%vi, matmul(sig, transpose(e%vi)))
        e%ok = .true.
    end subroutine mcfa_eig

    ! ln F_i(t, t + tau) = d + g . Y, by the eigen-decomposition when e%ok,
    ! otherwise by mcfa_futures_ref.
    pure subroutine mcfa_futures_coef(p, r, e, i, t, tau, d, g)
        real(dp), intent(in) :: p(:), r, t, tau
        type(mcfa_eigen), intent(in) :: e
        integer, intent(in) :: i
        real(dp), intent(out) :: d, g(4)
        complex(dp) :: ex(4), mean, seas, var, ph(4), rot, vi_(4)
        integer :: k, l

        if (.not. e%ok) then
            call mcfa_futures_ref(p, r, i, t, tau, d, g)
            return
        end if
        ex = exp(e%lam*tau)
        vi_ = e%v(i, :)
        do l = 1, 4
            g(l) = real(sum(vi_*ex*e%vi(:, l)))
        end do
        ph = cfrac(ex, e%lam, tau)
        mean = sum(vi_*e%wu*ph)
        seas = 0
        if (any(e%ws /= 0)) then
            rot = exp(cmplx(0.0_dp, -twopi*tau, dp))
            seas = exp(cmplx(0.0_dp, twopi*(t + tau), dp))*sum(vi_*e%ws*cfrac(ex*rot, &
                e%lam - cmplx(0.0_dp, twopi, dp), tau))
        end if
        var = 0
        do l = 1, 4
            var = var + vi_(l)*vi_(l)*e%s(l, l)*cfrac(ex(l)*ex(l), 2*e%lam(l), tau)
            do k = l + 1, 4
                var = var + 2*vi_(k)*vi_(l)*e%s(k, l)*cfrac(ex(k)*ex(l), e%lam(k) + e%lam(l), tau)
            end do
        end do
        d = real(mean) + real(seas) + 0.5_dp*real(var)
    end subroutine mcfa_futures_coef

    ! The same by the matrix exponential of the augmented drift (mean) and
    ! Van Loan's block exponential (variance).
    pure subroutine mcfa_futures_ref(p, r, i, t, tau, d, g)
        real(dp), intent(in) :: p(:), r, t, tau
        integer, intent(in) :: i
        real(dp), intent(out) :: d, g(4)
        real(dp) :: m(7, 7), em(7, 7), vl(8, 8), ev(8, 8), cv(4, 4)

        m = augmented(p, r, .false.)
        em = ccd_expm(m*tau)
        g = em(i, 1:4)
        vl = 0
        vl(1:4, 1:4) = -m(1:4, 1:4)*tau
        vl(1:4, 5:8) = mcfa_cov(p)*tau
        vl(5:8, 5:8) = transpose(m(1:4, 1:4))*tau
        ev = ccd_expm(vl)
        cv = matmul(em(1:4, 1:4), ev(1:4, 5:8))
        d = em(i, 5) + em(i, 6)*cos(twopi*t) + em(i, 7)*sin(twopi*t) + 0.5_dp*cv(i, i)
    end subroutine mcfa_futures_ref

    ! Exact physical transition from time t over dt: Y' = c + T Y + N(0, Qc).
    ! ec(:, 1:4) = T and ec(:, 5:7) the constant and seasonal columns are
    ! returned so the caller can reuse them for other t with the same dt.
    pure subroutine mcfa_transition(p, r, t, dt, c, tt, qc, ec)
        real(dp), intent(in) :: p(:), r, t, dt
        real(dp), intent(out) :: c(4), tt(4, 4), qc(4, 4)
        real(dp), intent(out), optional :: ec(4, 7)
        real(dp) :: m(7, 7), em(7, 7), vl(8, 8), ev(8, 8)

        m = augmented(p, r, .true.)
        em = ccd_expm(m*dt)
        tt = em(1:4, 1:4)
        c = em(1:4, 5) + em(1:4, 6)*cos(twopi*t) + em(1:4, 7)*sin(twopi*t)
        vl = 0
        vl(1:4, 1:4) = -m(1:4, 1:4)*dt
        vl(1:4, 5:8) = mcfa_cov(p)*dt
        vl(5:8, 5:8) = transpose(m(1:4, 1:4))*dt
        ev = ccd_expm(vl)
        qc = matmul(tt, ev(1:4, 5:8))
        qc = 0.5_dp*(qc + transpose(qc))
        if (present(ec)) ec = em(1:4, 1:7)
    end subroutine mcfa_transition

    ! Instantaneous correlation of the two commodities' futures returns at
    ! maturity tau (their eq. 30-31): G_1 Sigma G_2' / sqrt(...), G = e^{Q tau}.
    pure real(dp) function mcfa_futures_corr(p, r, tau) result(c)
        real(dp), intent(in) :: p(:), r, tau
        real(dp) :: qm(4, 4), u(4), g(4, 4), s(4, 4), v12, v11, v22

        call mcfa_drift(p, r, .false., qm, u)
        g = ccd_expm(qm*tau)
        s = mcfa_cov(p)
        v12 = dot_product(g(1, :), matmul(s, g(2, :)))
        v11 = dot_product(g(1, :), matmul(s, g(1, :)))
        v22 = dot_product(g(2, :), matmul(s, g(2, :)))
        c = v12/sqrt(v11*v22)
    end function mcfa_futures_corr

    ! correlation matrix positive definite and scales positive
    pure logical function mcfa_valid(p) result(ok)
        real(dp), intent(in) :: p(:)
        real(dp) :: l(4, 4)

        ok = all(p(mc_s1:mc_s1 + 3) > 0) .and. p(mc_k1) > 0 .and. p(mc_k2) > 0 .and. p(mc_e) > 0
        if (.not. ok) return
        call cholesky(mcfa_corr(p), l, ok)
    end function mcfa_valid

    pure subroutine cholesky(a, l, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: l(size(a, 1), size(a, 1))
        logical, intent(out) :: ok
        integer :: i, j, n
        real(dp) :: s

        n = size(a, 1)
        l = 0
        ok = .true.
        do j = 1, n
            s = a(j, j) - sum(l(j, 1:j - 1)**2)
            if (s <= 1.0e-10_dp) then
                ok = .false.
                return
            end if
            l(j, j) = sqrt(s)
            do i = j + 1, n
                l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end subroutine cholesky

    ! Correlations from unconstrained w (the strictly lower Cholesky entries
    ! divided by the diagonal, order (2,1), (3,1), (4,1), (3,2), (4,2), (4,3)):
    ! row i of L is (w_i1, ..., w_i,i-1, 1) normalized, R = L L'.
    pure function mcfa_rho_from_chol(w) result(rho)
        real(dp), intent(in) :: w(6)
        real(dp) :: rho(6), l(4, 4), rr(4, 4)
        integer :: i

        l = 0
        l(1, 1) = 1
        l(2, 1:2) = [w(1), 1.0_dp]
        l(3, 1:3) = [w(2), w(4), 1.0_dp]
        l(4, 1:4) = [w(3), w(5), w(6), 1.0_dp]
        do i = 1, 4
            l(i, :) = l(i, :)/sqrt(sum(l(i, :)**2))
        end do
        rr = matmul(l, transpose(l))
        rho = [rr(1, 2), rr(1, 3), rr(1, 4), rr(2, 3), rr(2, 4), rr(3, 4)]
    end function mcfa_rho_from_chol

    pure function chol_from_rho(p) result(w)
        real(dp), intent(in) :: p(:)
        real(dp) :: w(6), l(4, 4)
        logical :: ok

        call cholesky(mcfa_corr(p), l, ok)
        if (.not. ok) then
            w = 0
            return
        end if
        w = [l(2, 1)/l(2, 2), l(3, 1)/l(3, 3), l(4, 1)/l(4, 4), l(3, 2)/l(3, 3), l(4, 2)/l(4, 4), l(4, 3)/l(4, 4)]
    end function chol_from_rho

    ! Kalman filter: ll(i) is date i's log-likelihood (0 for date 1),
    ! state(:, i) the filtered state, perr(:, i) the pricing errors at the
    ! filtered state.
    subroutine mcfa_filter(p, dat, ll, ok, state, perr)
        real(dp), intent(in) :: p(:)
        type(mcfa_data), intent(in) :: dat
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: state(:, :), perr(:, :)
        integer, parameter :: ncache = 64
        type(mcfa_eigen) :: e
        real(dp) :: a(4), pp(4, 4), c(4), tt(4, 4), q(4, 4), obs(dat%ns), d(dat%ns), z(dat%ns, 4), h(dat%ns), &
            dt, lli, cdt(ncache), cec(4, 7, ncache), cq(4, 4, ncache), ec(4, 7), am(2, 2), bq(2, 2), x0(2)
        integer :: i, j, nobs, nc, ic
        logical :: got(2)

        ll = 0
        ok = mcfa_valid(p)
        if (.not. ok) return
        call mcfa_eig(p, dat%r, e)
        h = p(mc_e)**2
        nc = 0
        do i = 1, dat%n
            do j = 1, dat%ns
                obs(j) = dat%lf(i, j)
                if (ieee_is_nan(dat%tau(i, j)) .or. ieee_is_nan(obs(j))) then
                    obs(j) = ieee_value(0.0_dp, ieee_quiet_nan)
                    d(j) = 0
                    z(j, :) = 0
                else
                    call mcfa_futures_coef(p, dat%r, e, dat%com(j), dat%t(i), dat%tau(i, j), d(j), z(j, :))
                end if
            end do
            if (i == 1) then
                got = .false.
                x0 = 0
                do j = 1, dat%ns
                    if (got(dat%com(j)) .or. ieee_is_nan(obs(j))) cycle
                    x0(dat%com(j)) = obs(j)
                    got(dat%com(j)) = .true.
                end do
                a(1:2) = x0
                bq = reshape([p(mc_b11q), p(mc_b21q), p(mc_b12q), p(mc_b22q)], [2, 2])
                am = reshape([-1.0_dp, p(mc_a21), p(mc_a12), -1.0_dp], [2, 2])
                ! delta = -B x - A eta = 0
                a(3:4) = solve2(am, -matmul(bq, x0))
                pp = 0
                pp(1, 1) = 0.01_dp
                pp(2, 2) = 0.01_dp
                pp(3, 3) = 1
                pp(4, 4) = 1
            else
                dt = dat%t(i) - dat%t(i - 1)
                ic = 0
                do j = 1, nc
                    if (abs(cdt(j) - dt) < 1.0e-9_dp) then
                        ic = j
                        exit
                    end if
                end do
                if (ic > 0) then
                    ec = cec(:, :, ic)
                    q = cq(:, :, ic)
                    tt = ec(:, 1:4)
                    c = ec(:, 5) + ec(:, 6)*cos(twopi*dat%t(i - 1)) + ec(:, 7)*sin(twopi*dat%t(i - 1))
                else
                    call mcfa_transition(p, dat%r, dat%t(i - 1), dt, c, tt, q, ec)
                    if (nc < ncache) then
                        nc = nc + 1
                        cdt(nc) = dt
                        cec(:, :, nc) = ec
                        cq(:, :, nc) = q
                    end if
                end if
                call kalman_predict(a, pp, c, tt, q)
            end if
            call kalman_update(a, pp, obs, d, z, h, lli, nobs, ok=ok)
            if (.not. ok) then
                ll = -huge(1.0_dp)
                return
            end if
            if (i > 1) ll(i) = lli
            if (present(state)) state(:, i) = a
            if (present(perr)) then
                do j = 1, dat%ns
                    perr(j, i) = obs(j) - d(j) - dot_product(z(j, :), a)
                end do
            end if
        end do
    end subroutine mcfa_filter

    pure function solve2(m, b) result(x)
        real(dp), intent(in) :: m(2, 2), b(2)
        real(dp) :: x(2), det

        det = m(1, 1)*m(2, 2) - m(1, 2)*m(2, 1)
        if (abs(det) < 1.0e-12_dp) then
            x = 0
            return
        end if
        x = [m(2, 2)*b(1) - m(1, 2)*b(2), -m(2, 1)*b(1) + m(1, 1)*b(2)]/det
    end function solve2

    real(dp) function mcfa_loglik(p, dat) result(l)
        real(dp), intent(in) :: p(:)
        type(mcfa_data), intent(in) :: dat
        real(dp) :: ll(dat%n)
        logical :: ok

        call mcfa_filter(p, dat, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function mcfa_loglik

    ! Level coordinates at the centre x = xbar: dbar the risk-neutral
    ! long-run convenience yields -B_Q xbar - A eta_Q (eta_Q = chi_Q/k), etad
    ! = chi_P/k - chi_Q/k, and mdrift the physical drift of x at (xbar,
    ! chi_P/k), mu_P + B_P xbar + A chi_P/k. With the feedbacks free these
    ! keep the mean curve in place when b or a move.
    pure subroutine mcfa_get_means(p, xbar, dbar, etad, mdrift)
        real(dp), intent(in) :: p(:), xbar(2)
        real(dp), intent(out) :: dbar(2), etad(2), mdrift(2)
        real(dp) :: bq(2, 2), bp(2, 2), am(2, 2), eq(2), ep(2), k(2)

        call blocks(p, bq, bp, am, k)
        eq = [p(mc_chi1q), p(mc_chi2q)]/k
        ep = [p(mc_chi1p), p(mc_chi2p)]/k
        dbar = -matmul(bq, xbar) - matmul(am, eq)
        etad = ep - eq
        mdrift = [p(mc_mu1p), p(mc_mu2p)] + matmul(bp, xbar) + matmul(am, ep)
    end subroutine mcfa_get_means

    pure subroutine mcfa_set_means(p, xbar, dbar, etad, mdrift)
        real(dp), intent(inout) :: p(:)
        real(dp), intent(in) :: xbar(2), dbar(2), etad(2), mdrift(2)
        real(dp) :: bq(2, 2), bp(2, 2), am(2, 2), eq(2), ep(2), k(2), mu(2)

        call blocks(p, bq, bp, am, k)
        eq = solve2(am, -dbar - matmul(bq, xbar))
        ep = eq + etad
        mu = mdrift - matmul(bp, xbar) - matmul(am, ep)
        p(mc_chi1q:mc_chi2q) = k*eq
        p(mc_chi1p:mc_chi2p) = k*ep
        p(mc_mu1p:mc_mu2p) = mu
    end subroutine mcfa_set_means

    pure subroutine blocks(p, bq, bp, am, k)
        real(dp), intent(in) :: p(:)
        real(dp), intent(out) :: bq(2, 2), bp(2, 2), am(2, 2), k(2)

        bq = reshape([p(mc_b11q), p(mc_b21q), p(mc_b12q), p(mc_b22q)], [2, 2])
        bp = reshape([p(mc_b11p), p(mc_b21p), p(mc_b12p), p(mc_b22p)], [2, 2])
        am = reshape([-1.0_dp, p(mc_a21), p(mc_a12), -1.0_dp], [2, 2])
        k = [p(mc_k1), p(mc_k2)]
    end subroutine blocks

    ! unconstrained coordinates: logs of k1, k2, s1..s4, log(e - floor), the
    ! correlations as normalized Cholesky ratios, (dbar, etad, mdrift) in
    ! place of (chi_Q, chi_P, mu_P), the rest as is
    pure function to_theta(p, xbar) result(th)
        real(dp), intent(in) :: p(:), xbar(2)
        real(dp) :: th(size(p)), dbar(2), etad(2), mdrift(2)

        th = p
        call mcfa_get_means(p, xbar, dbar, etad, mdrift)
        th(mc_chi1q:mc_chi2q) = dbar
        th(mc_chi1p:mc_chi2p) = etad
        th(mc_mu1p:mc_mu2p) = mdrift
        th(mc_k1:mc_k2) = log(p(mc_k1:mc_k2))
        th(mc_s1:mc_s1 + 3) = log(p(mc_s1:mc_s1 + 3))
        th(mc_e) = log(max(p(mc_e) - mc_e_floor, 1.0e-12_dp))
        th(mc_rho12:mc_rho34) = chol_from_rho(p)
    end function to_theta

    pure function from_theta(th, xbar) result(p)
        real(dp), intent(in) :: th(:), xbar(2)
        real(dp) :: p(size(th))

        p = th
        p(mc_k1:mc_k2) = exp(min(th(mc_k1:mc_k2), 50.0_dp))
        p(mc_s1:mc_s1 + 3) = exp(min(th(mc_s1:mc_s1 + 3), 50.0_dp))
        p(mc_e) = mc_e_floor + exp(min(th(mc_e), 50.0_dp))
        p(mc_rho12:mc_rho34) = mcfa_rho_from_chol(th(mc_rho12:mc_rho34))
        call mcfa_set_means(p, xbar, th(mc_chi1q:mc_chi2q), th(mc_chi1p:mc_chi2p), th(mc_mu1p:mc_mu2p))
    end function from_theta

    ! Maximum likelihood from each start (columns of starts); free marks the
    ! estimated values, the others stay at the start's. The correlations are
    ! estimated jointly: free must be all true or all false on 15-20.
    ! Standard errors: inverse Hessian (se_naive) and sandwich with the outer
    ! product of the dates' scores, central differences in natural units.
    subroutine mcfa_fit(dat, starts, free, res, max_iter)
        type(mcfa_data), intent(in) :: dat
        real(dp), intent(in) :: starts(:, :)
        logical, intent(in) :: free(:)
        type(mcfa_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        real(dp), allocatable :: t0(:), v(:), tbest(:)
        real(dp) :: f, fbest, fprev
        integer :: k, it, limit, r, itsum
        logical :: conv

        limit = 3000
        if (present(max_iter)) limit = max_iter
        fbest = huge(1.0_dp)
        allocate(tbest(size(starts, 1)))
        tbest = to_theta(starts(:, 1), dat%xbar)
        res%iterations = 0
        res%converged = .false.
        do k = 1, size(starts, 2)
            if (mcfa_loglik(starts(:, k), dat) <= -huge(1.0_dp)) cycle
            t0 = to_theta(starts(:, k), dat%xbar)
            v = pack(t0, free)
            call bhhh(v, itsum)
            fprev = huge(1.0_dp)
            do r = 1, 4
                call bfgs_minimize_fd(objective, v, limit, 1.0e-6_dp, f, it, conv, h_fd=1.0e-6_dp)
                itsum = itsum + it
                if (conv .or. fprev - f < 1.0e-9_dp) exit
                fprev = f
            end do
            if (f < fbest) then
                fbest = f
                tbest = unpack(v, free, t0)
                res%iterations = itsum
                res%converged = conv
            end if
        end do
        res%p = from_theta(tbest, dat%xbar)
        res%free = free
        res%loglik = mcfa_loglik(res%p, dat)
        call standard_errors(dat, res)
    contains
        ! Levenberg-damped BHHH: curvature from the outer product of the
        ! dates' scores (central differences in theta), so the first steps are
        ! scaled to the likelihood's sharp ridges, which an identity start for
        ! BFGS is not.
        subroutine bhhh(vv, iters)
            real(dp), intent(inout) :: vv(:)
            integer, intent(out) :: iters
            real(dp) :: sc(dat%n, size(vv)), hh(size(vv), size(vv)), g(size(vv)), dd(size(vv)), lp(dat%n), &
                lm(dat%n), l0, l1, mu, hstep, vt(size(vv))
            integer :: it2, i, tries
            logical :: ok1, ok2, okinv

            iters = 0
            hstep = 1.0e-5_dp
            mu = 1.0e-3_dp
            l0 = loglik_v(vv)
            if (l0 <= -huge(1.0_dp)) return
            do it2 = 1, 300
                do i = 1, size(vv)
                    vt = vv
                    vt(i) = vv(i) + hstep
                    call mcfa_filter(from_theta(unpack(vt, free, t0), dat%xbar), dat, lp, ok1)
                    vt(i) = vv(i) - hstep
                    call mcfa_filter(from_theta(unpack(vt, free, t0), dat%xbar), dat, lm, ok2)
                    if (ok1 .and. ok2) then
                        sc(:, i) = (lp - lm)/(2*hstep)
                    else
                        sc(:, i) = 0
                    end if
                end do
                g = sum(sc, dim=1)
                hh = matmul(transpose(sc), sc)
                do tries = 1, 12
                    block
                        real(dp) :: hm(size(vv), size(vv))
                        hm = hh
                        do i = 1, size(vv)
                            hm(i, i) = hh(i, i)*(1 + mu) + 1.0e-12_dp
                        end do
                        dd = matmul(inverse(hm, okinv), g)
                    end block
                    if (.not. okinv) then
                        mu = mu*10
                        cycle
                    end if
                    vt = vv + dd
                    l1 = -huge(1.0_dp)
                    if (maxval(abs(vt)) <= 40) l1 = loglik_v(vt)
                    if (l1 > l0) exit
                    mu = mu*10
                end do
                if (.not. (l1 > l0)) exit
                vv = vt
                iters = it2
                if (l1 - l0 < 1.0e-6_dp) exit
                l0 = l1
                mu = max(mu/5, 1.0e-6_dp)
            end do
        end subroutine bhhh

        real(dp) function loglik_v(vv) result(l)
            real(dp), intent(in) :: vv(:)
            l = mcfa_loglik(from_theta(unpack(vv, free, t0), dat%xbar), dat)
        end function loglik_v

        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l

            ! beyond |theta| = 40 the exponentials are capped and the surface
            ! flat: treat it as infeasible so the line search backs off
            if (maxval(abs(vv)) > 40) then
                ff = huge(1.0_dp)/4
                return
            end if
            l = mcfa_loglik(from_theta(unpack(vv, free, t0), dat%xbar), dat)
            ff = merge(huge(1.0_dp)/4, -l/dat%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine mcfa_fit

    subroutine standard_errors(dat, res)
        type(mcfa_data), intent(in) :: dat
        type(mcfa_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: hs(:, :), sc(:, :), hi(:, :), vc(:, :), step(:)
        real(dp) :: lp(dat%n), lm(dat%n), fpp, fpm, fmp, fmm
        integer :: m, i, j, np
        logical :: ok

        np = size(res%p)
        allocate(res%se(np), res%se_naive(np))
        res%se = 0
        res%se_naive = 0
        ix = pack([(i, i = 1, np)], res%free)
        m = size(ix)
        if (m == 0) return
        allocate(step(m), hs(m, m), sc(dat%n, m))
        do i = 1, m
            step(i) = 1.0e-4_dp*max(abs(res%p(ix(i))), 1.0e-2_dp)
        end do
        do i = 1, m
            call mcfa_filter(shifted(i, step(i), 0, 0.0_dp), dat, lp, ok)
            call mcfa_filter(shifted(i, -step(i), 0, 0.0_dp), dat, lm, ok)
            sc(:, i) = (lp - lm)/(2*step(i))
        end do
        do i = 1, m
            do j = i, m
                fpp = mcfa_loglik(shifted(i, step(i), j, step(j)), dat)
                fpm = mcfa_loglik(shifted(i, step(i), j, -step(j)), dat)
                fmp = mcfa_loglik(shifted(i, -step(i), j, step(j)), dat)
                fmm = mcfa_loglik(shifted(i, -step(i), j, -step(j)), dat)
                hs(i, j) = -(fpp - fpm - fmp + fmm)/(4*step(i)*step(j))
                hs(j, i) = hs(i, j)
            end do
        end do
        hi = inverse(hs, ok)
        if (.not. ok) return
        vc = matmul(hi, matmul(matmul(transpose(sc), sc), hi))
        do i = 1, m
            res%se_naive(ix(i)) = sqrt(max(hi(i, i), 0.0_dp))
            res%se(ix(i)) = sqrt(max(vc(i, i), 0.0_dp))
        end do
    contains
        function shifted(i1, d1, i2, d2) result(q)
            integer, intent(in) :: i1, i2
            real(dp), intent(in) :: d1, d2
            real(dp) :: q(np)

            q = res%p
            q(ix(i1)) = q(ix(i1)) + d1
            if (i2 > 0) q(ix(i2)) = q(ix(i2)) + d2
        end function shifted
    end subroutine standard_errors

    function inverse(a, ok) result(b)
        real(dp), intent(in) :: a(:, :)
        logical, intent(out) :: ok
        real(dp) :: b(size(a, 1), size(a, 1)), w(size(a, 1), 2*size(a, 1)), piv
        integer :: n, i, r, pv

        n = size(a, 1)
        w = 0
        w(:, 1:n) = a
        do i = 1, n
            w(i, n + i) = 1
        end do
        ok = .true.
        do i = 1, n
            pv = maxloc(abs(w(i:n, i)), 1) + i - 1
            if (abs(w(pv, i)) < 1.0e-300_dp) then
                ok = .false.
                b = 0
                return
            end if
            if (pv /= i) w([i, pv], :) = w([pv, i], :)
            piv = w(i, i)
            w(i, :) = w(i, :)/piv
            do r = 1, n
                if (r /= i) w(r, :) = w(r, :) - w(r, i)*w(i, :)
            end do
        end do
        b = w(:, n + 1:2*n)
    end function inverse

end module qf_mcfa

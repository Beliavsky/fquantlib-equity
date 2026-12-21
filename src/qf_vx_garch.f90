! Pooled univariate GARCH for VIX futures returns (all monthly contracts, one
! parameter set), with a parametric Samuelson effect.
!
! For contract i on trading day t with tau calendar days to expiry,
!   r_{i,t} = mu + g(tau_{i,t}) (F_{i,t}/20)^gamma sqrt(h_{i,t}) z_{i,t},
!   E z = 0, E z^2 = 1, F_{i,t} the contract's price at the start of the return,
!   u_{i,t} = (r_{i,t} - mu)/(g(tau_{i,t}) (F_{i,t}/20)^gamma),
!   h_{i,t+1} = omega + (a_neg 1[u < 0] + a_pos 1[u >= 0]) u_{i,t}^2 + beta h_{i,t}   (GJR)
! or, with z = u/sqrt(h),
!   h_{i,t+1} = omega + alpha h_{i,t} (z_{i,t} - theta)^2 + beta h_{i,t}             (NAGARCH),
! whose news impact is a parabola with its minimum at z = theta (theta < 0:
! rises raise the variance more than falls). An external shock s (for example
! the S&P 500 return over its implied volatility) may add
!   (delta_neg 1[s < 0] + delta_pos 1[s >= 0]) s_{i,t}^2 h_{i,t}
! to either recursion (GARCH-X); the deltas are unconstrained.
! gamma > 0 makes returns more volatile at higher prices (gamma = 0: no level
! effect). Up to vxg_ncov further covariates x_k, known at the start of the
! return, scale the volatility by exp(sum_k gx_k x_k) (for example x = log of
! an implied volatility index, so that the volatility is proportional to
! that index^gx). h is the daily variance of a contract 30 days from expiry priced at
! 20: g(30) = 1, with
!   g(tau)^2 = s(tau)/s(30),
!   s(tau) = e^{-2 k1 t} + b^2 e^{-2 k2 t} + 2 rho b e^{-(k1 + k2) t},  t = tau/365,
! the variance of d ln F at time to expiry tau when ln VIX is driven by two
! correlated Ornstein-Uhlenbeck factors of speeds k1 and k2 a year (Bergomi's
! two-factor model; one factor when b = 0). rho = 1 (held, not free, since
! the bound is not an interior point) makes g a sum of two exponentials.
!
! Each contract has its own state h_i, started on its first return from the
! state of the next shorter contract on that day (the unconditional variance
! for the front contract), and run through all of its returns. Only returns
! with tau in [tau_lo, tau_hi] enter the likelihood; earlier ones (contracts
! list about 345 days before expiry) are a burn-in. z is normal or a Student t
! scaled to unit variance.
!
! Same-day returns of different contracts are strongly correlated, so the
! likelihood is a composite (independence) quasi-likelihood. Its estimates are
! consistent, but the usual inverse-Hessian standard errors are too small;
! vx_garch_fit also returns sandwich standard errors clustered by date,
! H^{-1} (sum_d s_d s_d') H^{-1}, s_d the score of day d's returns.
module qf_vx_garch
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    implicit none
    private

    integer, parameter, public :: vxg_ncov = 4
    integer, parameter, public :: vxg_np = 15 + vxg_ncov
    integer, parameter, public :: vxg_gjr = 1, vxg_nagarch = 2
    ! positions in the parameter vector
    integer, parameter, public :: vxg_mu = 1, vxg_omega = 2, vxg_aneg = 3, vxg_apos = 4, vxg_beta = 5, &
        vxg_nu = 6, vxg_k1 = 7, vxg_k2 = 8, vxg_b = 9, vxg_rho = 10, vxg_gamma = 11, vxg_alpha = 12, vxg_theta = 13, vxg_gx = 14, &
        vxg_dneg = 14 + vxg_ncov, vxg_dpos = 15 + vxg_ncov
    real(dp), parameter, public :: vxg_fref = 20
    character(len=6), parameter, public :: vxg_names(vxg_np) = &
        [character(len=6) :: 'mu', 'omega', 'a_neg', 'a_pos', 'beta', 'nu', 'k1', 'k2', 'b', 'rho', 'gamma', 'alpha', 'theta', 'gx1', 'gx2', 'gx3', 'gx4', 'd_neg', 'd_pos']

    ! one return of one contract; data sorted by date, then expiry
    type, public :: vx_garch_data
        integer :: n = 0, ncontract = 0, ndate = 0
        integer, allocatable :: date(:)       ! day number of the return's start
        integer, allocatable :: day(:)        ! index of that date, 1..ndate
        integer, allocatable :: contract(:)   ! 1..ncontract
        real(dp), allocatable :: tau(:)       ! calendar days to expiry at the start
        real(dp), allocatable :: ret(:)       ! log return
        real(dp), allocatable :: price(:)     ! price at the start (vxg_fref if not given)
        real(dp), allocatable :: x(:, :)      ! covariates (vxg_ncov, n), 0 if not given
        real(dp), allocatable :: s(:)         ! external shock, 0 if not given
        logical, allocatable :: used(:)       ! in the likelihood
    end type vx_garch_data

    type, public :: vx_garch_params
        real(dp) :: mu = 0, omega = 1.0e-4_dp, a_neg = 0.05_dp, a_pos = 0.05_dp, beta = 0.9_dp
        real(dp) :: nu = 0             ! 0: normal shocks; else Student t, nu > 2
        real(dp) :: k1 = 1, k2 = 12, b = 1, rho = 0.3_dp
        real(dp) :: gamma = 0          ! level elasticity of the volatility
        logical :: constant = .false.  ! h constant (no GARCH): a_neg = a_pos = beta = 0
        integer :: kind = vxg_gjr      ! vxg_gjr: a_neg, a_pos; vxg_nagarch: alpha, theta
        real(dp) :: alpha = 0.1_dp, theta = 0
        real(dp) :: gx(vxg_ncov) = 0   ! covariate coefficients
        real(dp) :: d_neg = 0, d_pos = 0 ! external-shock coefficients
    end type vx_garch_params

    type, public :: vx_garch_result
        type(vx_garch_params) :: p
        real(dp) :: loglik = 0
        integer :: nobs = 0, iterations = 0
        logical :: converged = .false.
        real(dp) :: value(vxg_np) = 0, se_naive(vxg_np) = 0, se_cluster(vxg_np) = 0
        logical :: free(vxg_np) = .false.
        ! persistence, half-life (days), unconditional annualized vol at 30 days
        real(dp) :: derived(3) = 0, derived_se_naive(3) = 0, derived_se_cluster(3) = 0
    end type vx_garch_result

    public :: vx_garch_g, vx_garch_s, vx_garch_filter, vx_garch_fit, vx_garch_persistence, vx_garch_logpdf, &
        vx_garch_set_data, vx_garch_sort2
contains
    ! data from arrays in any order: sorted by (date, expiry), dates and
    ! contracts numbered; used = tau in [tau_lo, tau_hi]
    subroutine vx_garch_set_data(date, expiry, tau, ret, tau_lo, tau_hi, d, price, x, use, s)
        integer, intent(in) :: date(:), expiry(:)
        real(dp), intent(in) :: tau(:), ret(:), tau_lo, tau_hi
        type(vx_garch_data), intent(out) :: d
        real(dp), intent(in), optional :: price(:)
        real(dp), intent(in), optional :: x(:, :)
        logical, intent(in), optional :: use(:)   ! further restriction of the likelihood
        real(dp), intent(in), optional :: s(:)    ! external shock on the return's day
        integer, allocatable :: idx(:), ex(:)
        integer :: i, n, j

        n = size(date)
        allocate(idx(n))
        idx = [(i, i = 1, n)]
        call vx_garch_sort2(date, expiry, idx)
        d%n = n
        d%date = date(idx)
        d%tau = tau(idx)
        d%ret = ret(idx)
        if (present(price)) then
            d%price = price(idx)
        else
            allocate(d%price(n))
            d%price = vxg_fref
        end if
        allocate(d%x(vxg_ncov, n))
        d%x = 0
        if (present(x)) d%x(:size(x, 1), :) = x(:, idx)
        allocate(d%s(n))
        d%s = 0
        if (present(s)) d%s = s(idx)
        d%used = d%tau >= tau_lo .and. d%tau <= tau_hi
        if (present(use)) d%used = d%used .and. use(idx)
        allocate(d%day(n), d%contract(n))
        d%ndate = 0
        do i = 1, n
            if (i == 1) then
                d%ndate = 1
            else if (d%date(i) /= d%date(i - 1)) then
                d%ndate = d%ndate + 1
            end if
            d%day(i) = d%ndate
        end do
        ex = expiry(idx)
        ! contracts numbered by expiry
        block
            integer, allocatable :: u(:), o(:), z(:)
            o = [(i, i = 1, n)]
            z = [(0, i = 1, n)]
            call vx_garch_sort2(ex, z, o)
            allocate(u(n))
            d%ncontract = 0
            do j = 1, n
                if (j == 1) then
                    d%ncontract = 1
                else if (ex(o(j)) /= ex(o(j - 1))) then
                    d%ncontract = d%ncontract + 1
                end if
                d%contract(o(j)) = d%ncontract
            end do
        end block
    end subroutine vx_garch_set_data

    ! g(tau)^2 relative to tau = 30 days
    pure real(dp) function vx_garch_g(p, tau) result(g)
        type(vx_garch_params), intent(in) :: p
        real(dp), intent(in) :: tau

        g = sqrt(vx_garch_s(p, tau)/vx_garch_s(p, 30.0_dp))
    end function vx_garch_g

    ! s(tau), unnormalized
    pure real(dp) function vx_garch_s(p, tau) result(s)
        type(vx_garch_params), intent(in) :: p
        real(dp), intent(in) :: tau
        real(dp) :: t, e1, e2

        t = tau/365
        e1 = exp(-p%k1*t)
        e2 = exp(-p%k2*t)
        s = e1*e1 + p%b**2*e2*e2 + 2*p%rho*p%b*e1*e2
    end function vx_garch_s

    ! GJR: beta + a_neg E[z^2; z < 0] + a_pos E[z^2; z >= 0], symmetric z;
    ! NAGARCH: beta + alpha (1 + theta^2), exact for any z of mean 0; plus
    ! (d_neg + d_pos)/2 for an external shock with E s^2 = 1, symmetric
    pure real(dp) function vx_garch_persistence(p) result(pers)
        type(vx_garch_params), intent(in) :: p

        if (p%constant) then
            pers = 0
        else if (p%kind == vxg_nagarch) then
            pers = p%beta + p%alpha*(1 + p%theta**2)
        else
            pers = p%beta + 0.5_dp*(p%a_neg + p%a_pos)
        end if
        if (.not. p%constant) pers = pers + 0.5_dp*(p%d_neg + p%d_pos)
    end function vx_garch_persistence

    ! log density of e with variance v
    pure real(dp) function vx_garch_logpdf(e, v, nu) result(l)
        real(dp), intent(in) :: e, v, nu
        real(dp), parameter :: log2pi = 1.8378770664093453_dp, pi = acos(-1.0_dp)

        if (nu <= 0) then
            l = -0.5_dp*(log2pi + log(v) + e*e/v)
        else
            l = log_gamma(0.5_dp*(nu + 1)) - log_gamma(0.5_dp*nu) - 0.5_dp*log(pi*(nu - 2)) - 0.5_dp*log(v) &
                - 0.5_dp*(nu + 1)*log(1 + e*e/((nu - 2)*v))
        end if
    end function vx_garch_logpdf

    ! variance h (at 30 days), standardized shock z and log-likelihood
    ! contribution ll (0 where not used) of every return
    pure subroutine vx_garch_filter(p, d, h, z, ll)
        type(vx_garch_params), intent(in) :: p
        type(vx_garch_data), intent(in) :: d
        real(dp), intent(out) :: h(:), z(:), ll(:)
        real(dp) :: state(d%ncontract), hbar, g, u, pers, prev, s30
        logical :: started(d%ncontract)
        integer :: i, c

        s30 = vx_garch_s(p, 30.0_dp)
        pers = vx_garch_persistence(p)
        if (p%constant) then
            hbar = p%omega
        else if (pers < 1) then
            hbar = p%omega/(1 - pers)
        else
            hbar = p%omega/1.0e-3_dp
        end if
        started = .false.
        prev = hbar
        do i = 1, d%n
            if (i == 1) then
                prev = hbar
            else if (d%day(i) /= d%day(i - 1)) then
                prev = hbar
            end if
            c = d%contract(i)
            if (.not. started(c)) then
                state(c) = prev
                started(c) = .true.
            end if
            h(i) = state(c)
            prev = h(i)
            g = sqrt(vx_garch_s(p, d%tau(i))/s30)
            if (p%gamma /= 0) g = g*(d%price(i)/vxg_fref)**p%gamma
            if (any(p%gx /= 0)) g = g*exp(dot_product(p%gx, d%x(:, i)))
            u = (d%ret(i) - p%mu)/g
            z(i) = u/sqrt(h(i))
            if (d%used(i)) then
                ll(i) = vx_garch_logpdf(d%ret(i) - p%mu, g*g*h(i), p%nu)
            else
                ll(i) = 0
            end if
            if (p%constant) then
                state(c) = p%omega
            else if (p%kind == vxg_nagarch) then
                state(c) = p%omega + (p%alpha*(z(i) - p%theta)**2 + p%beta)*h(i)
            else if (u < 0) then
                state(c) = p%omega + p%a_neg*u*u + p%beta*h(i)
            else
                state(c) = p%omega + p%a_pos*u*u + p%beta*h(i)
            end if
            if (.not. p%constant .and. (p%d_neg /= 0 .or. p%d_pos /= 0)) then
                state(c) = state(c) + merge(p%d_neg, p%d_pos, d%s(i) < 0)*d%s(i)**2*h(i)
                state(c) = max(state(c), 1.0e-12_dp)
            end if
        end do
    end subroutine vx_garch_filter

    ! Quasi-maximum likelihood. start gives the starting values and, for the
    ! parameters not free, the held values; free(vxg_nu) is ignored for normal
    ! shocks (start%nu = 0), and a_neg, a_pos, beta for start%constant.
    subroutine vx_garch_fit(d, start, free, res, starts)
        type(vx_garch_data), intent(in) :: d
        type(vx_garch_params), intent(in) :: start
        logical, intent(in) :: free(vxg_np)
        type(vx_garch_result), intent(out) :: res
        type(vx_garch_params), intent(in), optional :: starts(:)
        logical :: fr(vxg_np)
        real(dp), allocatable :: x(:), xbest(:)
        real(dp) :: theta0(vxg_np), f, fbest
        integer :: nf, it, k, ns, best_it
        logical :: conv, best_conv
        type(vx_garch_params) :: s

        fr = free
        if (start%nu <= 0) fr(vxg_nu) = .false.
        if (start%kind == vxg_nagarch) then
            fr([vxg_aneg, vxg_apos]) = .false.
        else
            fr([vxg_alpha, vxg_theta]) = .false.
        end if
        if (start%constant) fr([vxg_aneg, vxg_apos, vxg_beta, vxg_alpha, vxg_theta, vxg_dneg, vxg_dpos]) = .false.
        nf = count(fr)
        ns = 1
        if (present(starts)) ns = size(starts)
        fbest = huge(1.0_dp)
        do k = 1, ns
            s = start
            if (present(starts)) then
                s = starts(k)
                if (start%nu <= 0) then
                    s%nu = 0
                else if (s%nu <= 2) then
                    s%nu = start%nu
                end if
                s%constant = start%constant
                s%kind = start%kind
            end if
            theta0 = pack_params(s)
            x = pack(theta0, fr)
            call bfgs_minimize_fd(objective, x, 1000, 2.0e-3_dp, f, it, conv, h_fd=1.0e-5_dp)
            if (f < fbest) then
                fbest = f
                xbest = x
                best_it = it
                best_conv = conv
                res%p = unpack_into(theta0, fr, x, s)
            end if
        end do
        res%free = fr
        res%loglik = -fbest
        res%iterations = best_it
        res%converged = best_conv
        res%nobs = count(d%used)
        call standard_errors(d, res, pack_params(res%p))
    contains
        subroutine objective(xx, ff)
            real(dp), intent(in) :: xx(:)
            real(dp), intent(out) :: ff
            type(vx_garch_params) :: q

            q = unpack_into(theta0, fr, xx, s)
            ff = -total_loglik(q, d)
        end subroutine objective
    end subroutine vx_garch_fit

    real(dp) function total_loglik(q, d) result(l)
        type(vx_garch_params), intent(in) :: q
        type(vx_garch_data), intent(in) :: d
        real(dp) :: h(d%n), z(d%n), ll(d%n)

        if (q%nu > 0 .and. q%nu <= 2) then
            l = -huge(1.0_dp)
            return
        end if
        call vx_garch_filter(q, d, h, z, ll)
        l = sum(ll)
        if (l /= l) l = -huge(1.0_dp)
    end function total_loglik

    ! the unconstrained parameter vector
    pure function pack_params(p) result(t)
        type(vx_garch_params), intent(in) :: p
        real(dp) :: t(vxg_np)

        t(vxg_mu) = 1000*p%mu
        t(vxg_omega) = log(p%omega)
        t(vxg_aneg) = log(max(p%a_neg, 1.0e-12_dp))
        t(vxg_apos) = log(max(p%a_pos, 1.0e-12_dp))
        t(vxg_beta) = log(max(p%beta, 1.0e-12_dp))
        t(vxg_nu) = log(max(p%nu - 2, 1.0e-6_dp))
        t(vxg_k1) = log(p%k1)
        t(vxg_k2) = log(p%k2)
        t(vxg_b) = log(max(p%b, 1.0e-12_dp))
        t(vxg_rho) = atanh(max(-0.999999_dp, min(0.999999_dp, p%rho)))
        if (p%rho >= 1) t(vxg_rho) = huge(1.0_dp)
        t(vxg_gamma) = p%gamma
        t(vxg_alpha) = log(max(p%alpha, 1.0e-12_dp))
        t(vxg_theta) = p%theta
        t(vxg_gx:vxg_gx + vxg_ncov - 1) = p%gx
        t(vxg_dneg) = p%d_neg
        t(vxg_dpos) = p%d_pos
    end function pack_params

    pure function unpack_params(t, like) result(p)
        real(dp), intent(in) :: t(vxg_np)
        type(vx_garch_params), intent(in) :: like
        type(vx_garch_params) :: p

        p = like
        p%mu = t(vxg_mu)/1000
        p%omega = exp(t(vxg_omega))
        if (.not. like%constant) then
            p%beta = exp(t(vxg_beta))
            if (like%kind == vxg_nagarch) then
                p%a_neg = 0
                p%a_pos = 0
                p%alpha = exp(t(vxg_alpha))
                p%theta = t(vxg_theta)
            else
                p%a_neg = exp(t(vxg_aneg))
                p%a_pos = exp(t(vxg_apos))
                p%alpha = 0
                p%theta = 0
            end if
        else
            p%a_neg = 0
            p%a_pos = 0
            p%beta = 0
            p%alpha = 0
            p%theta = 0
        end if
        if (like%nu > 0) p%nu = 2 + exp(t(vxg_nu))
        p%k1 = exp(t(vxg_k1))
        p%k2 = exp(t(vxg_k2))
        p%b = exp(t(vxg_b))
        p%gamma = t(vxg_gamma)
        p%gx = t(vxg_gx:vxg_gx + vxg_ncov - 1)
        p%d_neg = t(vxg_dneg)
        p%d_pos = t(vxg_dpos)
        if (t(vxg_rho) >= huge(1.0_dp)) then
            p%rho = 1
        else
            p%rho = tanh(t(vxg_rho))
        end if
    end function unpack_params

    pure function unpack_into(theta0, fr, x, like) result(p)
        real(dp), intent(in) :: theta0(vxg_np), x(:)
        logical, intent(in) :: fr(vxg_np)
        type(vx_garch_params), intent(in) :: like
        type(vx_garch_params) :: p
        real(dp) :: t(vxg_np)

        t = unpack(x, fr, theta0)
        p = unpack_params(t, like)
    end function unpack_into

    ! natural parameter values, in the order of vxg_names
    pure function natural(p) result(v)
        type(vx_garch_params), intent(in) :: p
        real(dp) :: v(vxg_np)

        v = [p%mu, p%omega, p%a_neg, p%a_pos, p%beta, p%nu, p%k1, p%k2, p%b, p%rho, p%gamma, p%alpha, p%theta, p%gx, p%d_neg, p%d_pos]
    end function natural

    pure function derived(p) result(v)
        type(vx_garch_params), intent(in) :: p
        real(dp) :: v(3), pers

        pers = vx_garch_persistence(p)
        v(1) = pers
        if (pers > 0 .and. pers < 1) then
            v(2) = log(0.5_dp)/log(pers)
            v(3) = sqrt(252*p%omega/(1 - pers))
        else if (p%constant) then
            v(2) = 0
            v(3) = sqrt(252*p%omega)
        else
            v(2) = huge(1.0_dp)
            v(3) = huge(1.0_dp)
        end if
    end function derived

    ! Inverse-Hessian (independence) and date-clustered sandwich standard
    ! errors of the free parameters, mapped to natural parameters and the
    ! derived quantities by the delta method.
    subroutine standard_errors(d, res, theta)
        type(vx_garch_data), intent(in) :: d
        type(vx_garch_result), intent(inout) :: res
        real(dp), intent(in) :: theta(vxg_np)
        integer, allocatable :: ix(:)
        real(dp), allocatable :: hess(:, :), hinv(:, :), sc(:, :), meat(:, :), vn(:, :), vc(:, :), jac(:, :)
        real(dp), allocatable :: llp(:), llm(:), jd(:, :)
        real(dp) :: tp(vxg_np), tm(vxg_np), f0, fpp, fpm, fmp, fmm, e, nat(vxg_np), natp(vxg_np), natm(vxg_np)
        real(dp) :: dp3(3), dm3(3)
        integer :: m, a, b, i
        logical :: ok
        real(dp), parameter :: hh = 1.0e-3_dp, hs = 1.0e-4_dp

        res%value = natural(res%p)
        res%derived = derived(res%p)
        ix = pack([(i, i = 1, vxg_np)], res%free)
        m = size(ix)
        allocate(hess(m, m), hinv(m, m), sc(d%ndate, m), meat(m, m), llp(d%n), llm(d%n))
        f0 = ll_at(theta)
        do a = 1, m
            do b = a, m
                if (a == b) then
                    tp = theta
                    tp(ix(a)) = tp(ix(a)) + hh
                    tm = theta
                    tm(ix(a)) = tm(ix(a)) - hh
                    hess(a, a) = -(ll_at(tp) - 2*f0 + ll_at(tm))/hh**2
                else
                    tp = theta
                    tp(ix(a)) = tp(ix(a)) + hh
                    tp(ix(b)) = tp(ix(b)) + hh
                    fpp = ll_at(tp)
                    tp(ix(b)) = tp(ix(b)) - 2*hh
                    fpm = ll_at(tp)
                    tp(ix(a)) = tp(ix(a)) - 2*hh
                    fmm = ll_at(tp)
                    tp(ix(b)) = tp(ix(b)) + 2*hh
                    fmp = ll_at(tp)
                    hess(a, b) = -(fpp - fpm - fmp + fmm)/(4*hh*hh)
                    hess(b, a) = hess(a, b)
                end if
            end do
            ! scores by date
            tp = theta
            tp(ix(a)) = tp(ix(a)) + hs
            call ll_vector(tp, llp)
            tm = theta
            tm(ix(a)) = tm(ix(a)) - hs
            call ll_vector(tm, llm)
            sc(:, a) = 0
            do i = 1, d%n
                sc(d%day(i), a) = sc(d%day(i), a) + (llp(i) - llm(i))/(2*hs)
            end do
        end do
        call invert(hess, hinv, ok)
        if (.not. ok) return
        meat = matmul(transpose(sc), sc)
        vc = matmul(hinv, matmul(meat, hinv))
        vn = hinv
        ! Jacobian of natural parameters (and derived quantities) in the free
        ! unconstrained ones
        nat = natural(unpack_params(theta, res%p))
        res%value = nat
        allocate(jac(vxg_np, m), jd(3, m))
        do a = 1, m
            e = hs
            tp = theta
            tp(ix(a)) = tp(ix(a)) + e
            tm = theta
            tm(ix(a)) = tm(ix(a)) - e
            natp = natural(unpack_params(tp, res%p))
            natm = natural(unpack_params(tm, res%p))
            jac(:, a) = (natp - natm)/(2*e)
            dp3 = derived(unpack_params(tp, res%p))
            dm3 = derived(unpack_params(tm, res%p))
            jd(:, a) = (dp3 - dm3)/(2*e)
        end do
        res%se_naive = sqrt(max(0.0_dp, diag(matmul(jac, matmul(vn, transpose(jac))))))
        res%se_cluster = sqrt(max(0.0_dp, diag(matmul(jac, matmul(vc, transpose(jac))))))
        res%derived = derived(res%p)
        res%derived_se_naive = sqrt(max(0.0_dp, diag(matmul(jd, matmul(vn, transpose(jd))))))
        res%derived_se_cluster = sqrt(max(0.0_dp, diag(matmul(jd, matmul(vc, transpose(jd))))))
    contains
        real(dp) function ll_at(t) result(l)
            real(dp), intent(in) :: t(vxg_np)

            l = total_loglik(unpack_params(t, res%p), d)
        end function ll_at

        subroutine ll_vector(t, ll)
            real(dp), intent(in) :: t(vxg_np)
            real(dp), intent(out) :: ll(:)
            real(dp) :: h(d%n), z(d%n)

            call vx_garch_filter(unpack_params(t, res%p), d, h, z, ll)
        end subroutine ll_vector

        pure function diag(x) result(v)
            real(dp), intent(in) :: x(:, :)
            real(dp) :: v(size(x, 1))
            integer :: j

            v = [(x(j, j), j = 1, size(x, 1))]
        end function diag
    end subroutine standard_errors

    ! Gauss-Jordan inverse with partial pivoting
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

    ! sort idx by (k1, k2) of the original positions (stable merge sort)
    subroutine vx_garch_sort2(k1, k2, idx)
        integer, intent(in) :: k1(:), k2(:)
        integer, intent(inout) :: idx(:)
        integer :: tmp(size(idx))

        call msort(1, size(idx))
    contains
        recursive subroutine msort(lo, hi)
            integer, intent(in) :: lo, hi
            integer :: mid, i, j, k

            if (hi <= lo) return
            mid = (lo + hi)/2
            call msort(lo, mid)
            call msort(mid + 1, hi)
            i = lo
            j = mid + 1
            k = lo
            do while (i <= mid .and. j <= hi)
                if (less(idx(j), idx(i))) then
                    tmp(k) = idx(j)
                    j = j + 1
                else
                    tmp(k) = idx(i)
                    i = i + 1
                end if
                k = k + 1
            end do
            do while (i <= mid)
                tmp(k) = idx(i)
                i = i + 1
                k = k + 1
            end do
            do while (j <= hi)
                tmp(k) = idx(j)
                j = j + 1
                k = k + 1
            end do
            idx(lo:hi) = tmp(lo:hi)
        end subroutine msort

        logical function less(a, b)
            integer, intent(in) :: a, b

            less = k1(a) < k1(b) .or. (k1(a) == k1(b) .and. k2(a) < k2(b))
        end function less
    end subroutine vx_garch_sort2
end module qf_vx_garch

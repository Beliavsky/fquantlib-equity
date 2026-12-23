! N-factor Gaussian model of commodity futures (Cortazar and Naranjo 2006),
! with a deterministic seasonal in the delivery month, estimated by Kalman
! filter from a futures panel (the s97_panel of qf_schwartz97).
!
!   ln S_t = x_1 + ... + x_N + s(t),
!   P:  dx_1 = mu dt + sigma_1 dW_1,   dx_i = -kappa_i x_i dt + sigma_i dW_i  (i >= 2),
!   Q:  the drifts lose lambda_i:  dx_i = (-kappa_i x_i - lambda_i) dt + sigma_i dW_i*,
!   dW_i dW_j = rho_ij dt.
! With k = (0, kappa_2, ..., kappa_N) and B_k(T) = (1 - e^{-kT})/k (B_0 = T),
!   ln F(t, T) = s(t_del) + sum_i e^{-k_i tau} x_i + mu tau - sum_i lambda_i B_{k_i}(tau)
!                + 1/2 sum_ij sigma_i sigma_j rho_ij B_{k_i + k_j}(tau),
! and the exact P transition over dt has T = diag(e^{-k_i dt}), c = (mu dt, 0, ...),
! Q_ij = sigma_i sigma_j rho_ij B_{k_i + k_j}(dt).
! N = 1 is a geometric random walk; N = 2 is Schwartz and Smith (2000),
! equivalent to Schwartz's (1997) model 2 (x_1 = ln S - (delta - alpha)/kappa,
! x_2 = (delta - alpha)/kappa); N = 3 adds a second transitory factor.
! 0 < kappa_2 < kappa_3 < ... identifies the factors.
!
! Seasonal s(t_del), t_del the middle of the delivery month in years:
!   none; monthly: one value per delivery month that occurs in the panel,
!   summing to zero over those months (the last is minus the sum of the
!   others, months that never occur are 0); or K harmonics
!   sum_k c_k cos 2 pi k t + d_k sin 2 pi k t.
! Stochastic seasonal (sseas): two more states y_c, y_s, independent OU
! processes (speed kappa_s, volatility sigma_s, no risk premium) with
!   ln S_t gains y_c(t) cos 2 pi t + y_s(t) sin 2 pi t,
!   ln F gains e^{-kappa_s tau} (y_c cos 2 pi t_del + y_s sin 2 pi t_del)
!              + 1/2 sigma_s^2 B_{2 kappa_s}(tau),
! so the amplitude and phase of the annual cycle move around s(t_del).
! Seasonal volatility (nvharm = K > 0): the instantaneous variance of every
! price factor x_i is sigma_i^2 v(u), u calendar time in years, with
!   v(u) = 1 + sum_h a_h cos 2 pi h u + b_h sin 2 pi h u   (h = 1..K),
! so sigma_i is the year-average volatility (Back, Prokopczuk and Rudolf
! 2013 put the seasonal in calendar time). B_k(.) becomes
!   V_k(t0, t1) = int_t0^t1 e^{-k (t1 - u)} v(u) du
!               = B_k(t1 - t0) + sum_h Re/Im of (e^{i w_h t1} - e^{-k (t1-t0)} e^{i w_h t0}) / (k + i w_h)
! (w_h = 2 pi h; a_h takes the real part, b_h the imaginary), in the
! transition covariance (V over [t, t + dt]) and the convexity of ln F at
! time t (V over [t, t + tau]), which then depends on t. v > 0 is checked on
! a grid of the year.
! Measurement: ln F per contract plus N(0, me_j^2), one me per tenor.
! Tenors can be held out: they do not enter the likelihood (their me stays
! at its start value) but their pricing errors at the filtered state are
! reported, the out-of-sample test of Schwartz (1997).
module qf_commodity_nf
    use qf_equity, only: dp
    use qf_bfgs, only: bfgs_minimize_fd
    use qf_kalman, only: kalman_predict, kalman_update
    use qf_schwartz97, only: s97_panel, s97_b
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    implicit none
    private

    integer, parameter, public :: cnf_max_factors = 4, cnf_max_states = cnf_max_factors + 2
    integer, parameter, public :: cnf_season_none = 0, cnf_season_monthly = 1, cnf_season_harmonic = 2
    real(dp), parameter, public :: cnf_kappa_floor = 1.0e-3_dp, cnf_me_floor = 1.0e-5_dp
    real(dp), parameter :: twopi = 6.283185307179586477_dp

    type, public :: cnf_params
        integer :: n = 2
        integer :: season = cnf_season_none, nharm = 0
        logical :: months(12) = .true.          ! delivery months present (monthly seasonal)
        logical :: sseas = .false.              ! stochastic seasonal (y_c, y_s)
        real(dp) :: kappa_s = 1, sigma_s = 0.05_dp
        integer :: nvharm = 0                   ! seasonal volatility harmonics (0 to 3)
        real(dp) :: vseas(6) = 0                ! a_1, b_1, a_2, b_2, ...
        real(dp) :: mu = 0
        real(dp) :: lambda(cnf_max_factors) = 0, sigma(cnf_max_factors) = 0.3_dp, kappa(cnf_max_factors) = 0
        real(dp) :: corr(cnf_max_factors, cnf_max_factors) = 0
        real(dp) :: seas(12) = 0                ! monthly values or harmonic coefficients
        real(dp), allocatable :: me(:)
    end type cnf_params

    type, public :: cnf_result
        type(cnf_params) :: p
        real(dp) :: loglik = 0
        integer :: nvalues = 0, iterations = 0
        logical :: converged = .false.
        character(len=8), allocatable :: names(:)
        logical, allocatable :: free(:)
        real(dp), allocatable :: value(:), se(:), se_naive(:)
    end type cnf_result

    public :: cnf_init, cnf_size, cnf_names, cnf_vector, cnf_from_vector, cnf_seasonal, cnf_month_values
    public :: cnf_measurement, cnf_transition, cnf_log_futures, cnf_filter, cnf_loglik, cnf_fit
    public :: cnf_panel_months, cnf_states, cnf_vol_factor, cnf_vint, cnf_predict_state, cnf_forecast

contains

    pure real(dp) function nan()
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan

    ! A model with n factors, m tenors and the given seasonal; correlations
    ! identity, kappa_i = 0.5 i^2 (i >= 2), me 0.01.
    pure function cnf_init(n, m, season, nharm, months) result(p)
        integer, intent(in) :: n, m, season, nharm
        logical, intent(in), optional :: months(12)
        type(cnf_params) :: p
        integer :: i

        p%n = n
        p%season = season
        p%nharm = merge(nharm, 0, season == cnf_season_harmonic)
        if (present(months)) p%months = months
        p%corr = 0
        do i = 1, cnf_max_factors
            p%corr(i, i) = 1
            p%kappa(i) = merge(0.0_dp, 0.5_dp*i*i, i == 1)
        end do
        allocate(p%me(m))
        p%me = 0.01_dp
    end function cnf_init

    ! delivery months that occur in the panel
    pure function cnf_panel_months(panel) result(mo)
        type(s97_panel), intent(in) :: panel
        logical :: mo(12)
        integer :: i, j

        mo = .false.
        do j = 1, panel%m
            do i = 1, panel%n
                if (ieee_is_nan(panel%y(i, j))) cycle
                mo(month_of(panel%tdel(i, j))) = .true.
            end do
        end do
    end function cnf_panel_months

    pure elemental integer function month_of(tdel) result(mo)
        real(dp), intent(in) :: tdel

        mo = min(12, max(1, int(modulo(tdel, 1.0_dp)*12) + 1))
    end function month_of

    pure integer function nseas(p)
        type(cnf_params), intent(in) :: p

        select case (p%season)
        case (cnf_season_monthly)
            nseas = max(0, count(p%months) - 1)
        case (cnf_season_harmonic)
            nseas = 2*p%nharm
        case default
            nseas = 0
        end select
    end function nseas

    ! mu, lambda(1:n), sigma(1:n), kappa(2:n), rho_ij (i < j), [kappa_s, sigma_s],
    ! [vcos_h, vsin_h], seasonal, me
    pure integer function cnf_size(p) result(k)
        type(cnf_params), intent(in) :: p

        k = 1 + 2*p%n + (p%n - 1) + p%n*(p%n - 1)/2 + merge(2, 0, p%sseas) + 2*p%nvharm + nseas(p) + size(p%me)
    end function cnf_size

    pure function cnf_names(p) result(nm)
        type(cnf_params), intent(in) :: p
        character(len=8) :: nm(cnf_size(p))
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', &
            'Oct', 'Nov', 'Dec']
        integer :: k, i, j, c

        nm(1) = 'mu'
        k = 1
        do i = 1, p%n
            write(nm(k + i), '(a,i0)') 'lambda', i
            write(nm(k + p%n + i), '(a,i0)') 'sigma', i
        end do
        k = k + 2*p%n
        do i = 2, p%n
            k = k + 1
            write(nm(k), '(a,i0)') 'kappa', i
        end do
        do i = 1, p%n
            do j = i + 1, p%n
                k = k + 1
                write(nm(k), '(a,2i0)') 'rho', i, j
            end do
        end do
        if (p%sseas) then
            nm(k + 1) = 'kappa_s'
            nm(k + 2) = 'sigma_s'
            k = k + 2
        end if
        do i = 1, p%nvharm
            write(nm(k + 2*i - 1), '(a,i0)') 'vcos', i
            write(nm(k + 2*i), '(a,i0)') 'vsin', i
        end do
        k = k + 2*p%nvharm
        if (p%season == cnf_season_monthly) then
            c = 0
            do i = 1, 12
                if (.not. p%months(i) .or. c == count(p%months) - 1) cycle
                c = c + 1
                nm(k + c) = 's_'//mon(i)
            end do
        else if (p%season == cnf_season_harmonic) then
            do i = 1, p%nharm
                write(nm(k + 2*i - 1), '(a,i0)') 'cos', i
                write(nm(k + 2*i), '(a,i0)') 'sin', i
            end do
        end if
        k = k + nseas(p)
        do i = 1, size(p%me)
            write(nm(k + i), '(a,i0)') 'me', i
        end do
    end function cnf_names

    pure function cnf_vector(p) result(v)
        type(cnf_params), intent(in) :: p
        real(dp), allocatable :: v(:)
        integer :: i, j

        v = [p%mu, p%lambda(1:p%n), p%sigma(1:p%n), p%kappa(2:p%n)]
        do i = 1, p%n
            do j = i + 1, p%n
                v = [v, p%corr(i, j)]
            end do
        end do
        if (p%sseas) v = [v, p%kappa_s, p%sigma_s]
        v = [v, p%vseas(1:2*p%nvharm)]
        if (p%season == cnf_season_monthly) then
            v = [v, pack(p%seas, p%months .and. last_free_mask(p%months))]
        else if (p%season == cnf_season_harmonic) then
            v = [v, p%seas(1:2*p%nharm)]
        end if
        v = [v, p%me]
    end function cnf_vector

    ! the present months except the last one (whose value is minus the sum)
    pure function last_free_mask(mo) result(f)
        logical, intent(in) :: mo(12)
        logical :: f(12)
        integer :: last

        f = mo
        last = findloc(mo, .true., 1, back=.true.)
        if (last > 0) f(last) = .false.
    end function last_free_mask

    pure function cnf_from_vector(template, v) result(p)
        type(cnf_params), intent(in) :: template
        real(dp), intent(in) :: v(:)
        type(cnf_params) :: p
        integer :: k, i, j, ns, last, n
        logical :: f(12)

        p = template
        n = p%n
        p%mu = v(1)
        p%lambda(1:n) = v(2:1 + n)
        p%sigma(1:n) = v(2 + n:1 + 2*n)
        p%kappa(1) = 0
        p%kappa(2:n) = v(2 + 2*n:3*n)
        k = 3*n
        do i = 1, n
            p%corr(i, i) = 1
            do j = i + 1, n
                k = k + 1
                p%corr(i, j) = v(k)
                p%corr(j, i) = v(k)
            end do
        end do
        if (p%sseas) then
            p%kappa_s = v(k + 1)
            p%sigma_s = v(k + 2)
            k = k + 2
        end if
        p%vseas = 0
        p%vseas(1:2*p%nvharm) = v(k + 1:k + 2*p%nvharm)
        k = k + 2*p%nvharm
        ns = nseas(p)
        p%seas = 0
        if (p%season == cnf_season_monthly) then
            f = last_free_mask(p%months)
            p%seas = unpack(v(k + 1:k + ns), f, p%seas)
            last = findloc(p%months, .true., 1, back=.true.)
            if (last > 0) p%seas(last) = -sum(p%seas, mask=f)
        else if (p%season == cnf_season_harmonic) then
            p%seas(1:ns) = v(k + 1:k + ns)
        end if
        k = k + ns
        p%me = v(k + 1:)
    end function cnf_from_vector

    ! Search scale: log sigma; kappa_2 = floor + e^t, kappa_i = kappa_{i-1} + e^t;
    ! the correlation matrix is L L' with row i of L = (z_i1, ..., z_i,i-1, 1)
    ! normalized, z free; me = floor + e^t.
    pure function to_theta(p) result(th)
        type(cnf_params), intent(in) :: p
        real(dp), allocatable :: th(:)
        real(dp) :: l(cnf_max_factors, cnf_max_factors)
        integer :: n, i, j, k

        n = p%n
        th = cnf_vector(p)
        th(2 + n:1 + 2*n) = log(p%sigma(1:n))
        do i = 2, n
            th(2*n + i) = log(max(p%kappa(i) - merge(cnf_kappa_floor, p%kappa(i - 1), i == 2), tiny(1.0_dp)))
        end do
        call cholesky(p%corr(1:n, 1:n), l(1:n, 1:n))
        k = 3*n
        do i = 1, n
            do j = i + 1, n
                k = k + 1
                th(k) = l(j, i)/l(j, j)
            end do
        end do
        if (p%sseas) then
            th(k + 1) = log(max(p%kappa_s - cnf_kappa_floor, tiny(1.0_dp)))
            th(k + 2) = log(p%sigma_s)
        end if
        k = size(th) - size(p%me)
        th(k + 1:) = log(max(p%me - cnf_me_floor, tiny(1.0_dp)))
    end function to_theta

    pure function from_theta(template, th) result(p)
        type(cnf_params), intent(in) :: template
        real(dp), intent(in) :: th(:)
        type(cnf_params) :: p
        real(dp) :: v(size(th)), l(cnf_max_factors, cnf_max_factors), kap
        integer :: n, i, j, k

        n = template%n
        v = th
        v(2 + n:1 + 2*n) = exp(th(2 + n:1 + 2*n))
        kap = cnf_kappa_floor
        do i = 2, n
            kap = kap + exp(th(2*n + i))
            v(2*n + i) = kap
        end do
        l = 0
        do i = 1, n
            l(i, i) = 1
        end do
        k = 3*n
        do i = 1, n
            do j = i + 1, n
                k = k + 1
                l(j, i) = th(k)
            end do
        end do
        do i = 1, n
            l(i, 1:i) = l(i, 1:i)/norm2(l(i, 1:i))
        end do
        l(1:n, 1:n) = matmul(l(1:n, 1:n), transpose(l(1:n, 1:n)))
        k = 3*n
        do i = 1, n
            do j = i + 1, n
                k = k + 1
                v(k) = l(i, j)
            end do
        end do
        if (template%sseas) then
            v(k + 1) = cnf_kappa_floor + exp(th(k + 1))
            v(k + 2) = exp(th(k + 2))
        end if
        k = size(th) - size(template%me)
        v(k + 1:) = cnf_me_floor + exp(th(k + 1:))
        p = cnf_from_vector(template, v)
    end function from_theta

    pure subroutine cholesky(a, l)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: l(:, :)
        integer :: i, j

        l = 0
        do j = 1, size(a, 1)
            l(j, j) = sqrt(max(a(j, j) - sum(l(j, 1:j - 1)**2), tiny(1.0_dp)))
            do i = j + 1, size(a, 1)
                l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
            end do
        end do
    end subroutine cholesky

    pure logical function valid(p)
        type(cnf_params), intent(in) :: p
        integer :: i

        valid = p%n >= 1 .and. p%n <= cnf_max_factors .and. all(p%sigma(1:p%n) > 0) .and. &
            all(p%me >= cnf_me_floor) .and. all(abs(cnf_vector(p)) < huge(1.0_dp))
        do i = 2, p%n
            valid = valid .and. p%kappa(i) >= cnf_kappa_floor .and. p%kappa(i) > p%kappa(i - 1) &
                .and. p%kappa(i) < 500
        end do
        if (p%sseas) valid = valid .and. p%kappa_s >= cnf_kappa_floor .and. p%kappa_s < 500 .and. p%sigma_s > 0
        if (p%nvharm > 0) then
            valid = valid .and. p%nvharm <= 3
            do i = 0, 364
                valid = valid .and. vmult(p, i/365.0_dp) > 0.01_dp
            end do
        end if
    end function valid

    ! seasonal variance multiplier v(u)
    pure real(dp) function vmult(p, u) result(v)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: u
        integer :: h
        real(dp) :: f

        v = 1
        f = modulo(u, 1.0_dp)
        do h = 1, p%nvharm
            v = v + p%vseas(2*h - 1)*cos(twopi*h*f) + p%vseas(2*h)*sin(twopi*h*f)
        end do
    end function vmult

    ! volatility relative to its year average, sqrt(v(u)), at calendar time u
    pure elemental real(dp) function cnf_vol_factor(p, u) result(r)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: u

        r = sqrt(max(vmult(p, u), 0.0_dp))
    end function cnf_vol_factor

    ! V_k(t0, t1) = int_t0^t1 e^{-k (t1 - u)} v(u) du (B_k(t1 - t0) without seasonal volatility)
    pure real(dp) function cnf_vint(p, k, t0, t1) result(r)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: k, t0, t1
        complex(dp) :: c
        real(dp) :: f0, f1, e
        integer :: h

        r = s97_b(k, t1 - t0)
        if (p%nvharm == 0) return
        f0 = modulo(t0, 1.0_dp)
        f1 = f0 + (t1 - t0)
        e = exp(-k*(t1 - t0))
        do h = 1, p%nvharm
            c = (exp(cmplx(0.0_dp, twopi*h*f1, dp)) - e*exp(cmplx(0.0_dp, twopi*h*f0, dp))) &
                /cmplx(k, twopi*h, dp)
            r = r + p%vseas(2*h - 1)*real(c, dp) + p%vseas(2*h)*aimag(c)
        end do
    end function cnf_vint

    ! B_k(tau) from e = e^{-k tau} (the series of s97_b for small k tau)
    pure real(dp) function b_of(k, tau, e) result(b)
        real(dp), intent(in) :: k, tau, e
        real(dp) :: x

        x = k*tau
        if (abs(x) < 1.0e-3_dp) then
            b = tau*(1 - x/2 + x*x/6 - x**3/24 + x**4/120)
        else
            b = (1 - e)/k
        end if
    end function b_of

    ! sum_ij sigma_i sigma_j rho_ij V_{k_i + k_j}(t0, t0 + dt), given
    ! e(i) = e^{-k_i dt}: e^{-(k_i + k_j) dt} = e(i) e(j), the pairs (i, j)
    ! and (j, i) are equal, and e^{i w_h t} = (e^{i w_1 t})^h, so the seasonal
    ! volatility needs two sin/cos evaluations, at t0 and t0 + dt. With q
    ! present, q(i, j) receives the term sigma_i sigma_j rho_ij V (the
    ! transition covariance).
    pure subroutine pair_sum(p, t0, dt, e, total, q)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: t0, dt, e(:)
        real(dp), intent(out) :: total
        real(dp), intent(out), optional :: q(:, :)
        complex(dp) :: w0(3), w1(3), c
        real(dp) :: k, v, f0
        integer :: i, j, h, n

        n = p%n
        if (p%nvharm > 0) then
            f0 = modulo(t0, 1.0_dp)
            w0(1) = cmplx(cos(twopi*f0), sin(twopi*f0), dp)
            w1(1) = cmplx(cos(twopi*(f0 + dt)), sin(twopi*(f0 + dt)), dp)
            do h = 2, p%nvharm
                w0(h) = w0(h - 1)*w0(1)
                w1(h) = w1(h - 1)*w1(1)
            end do
        end if
        total = 0
        do i = 1, n
            do j = i, n
                k = p%kappa(i) + p%kappa(j)
                v = b_of(k, dt, e(i)*e(j))
                do h = 1, p%nvharm
                    c = (w1(h) - (e(i)*e(j))*w0(h))/cmplx(k, twopi*h, dp)
                    v = v + p%vseas(2*h - 1)*real(c, dp) + p%vseas(2*h)*aimag(c)
                end do
                v = p%sigma(i)*p%sigma(j)*p%corr(i, j)*v
                total = total + merge(v, 2*v, i == j)
                if (present(q)) then
                    q(i, j) = v
                    q(j, i) = v
                end if
            end do
        end do
    end subroutine pair_sum

    pure integer function nstates(p)
        type(cnf_params), intent(in) :: p

        nstates = p%n + merge(2, 0, p%sseas)
    end function nstates

    ! number of states: factors, plus 2 with the stochastic seasonal
    pure integer function cnf_states(p)
        type(cnf_params), intent(in) :: p

        cnf_states = nstates(p)
    end function cnf_states

    ! ------------------------------------------------------------ the model

    pure elemental real(dp) function cnf_seasonal(p, tdel) result(s)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: tdel
        integer :: k

        s = 0
        if (p%season == cnf_season_monthly) then
            s = p%seas(month_of(tdel))
        else if (p%season == cnf_season_harmonic) then
            do k = 1, p%nharm
                s = s + p%seas(2*k - 1)*cos(twopi*k*tdel) + p%seas(2*k)*sin(twopi*k*tdel)
            end do
        end if
    end function cnf_seasonal

    ! the seasonal of each delivery month (mid-month), 0 for absent months
    pure function cnf_month_values(p) result(s)
        type(cnf_params), intent(in) :: p
        real(dp) :: s(12)
        integer :: i

        do i = 1, 12
            s(i) = cnf_seasonal(p, (i - 0.5_dp)/12)
        end do
    end function cnf_month_values

    ! ln F = d + dot(z, x); with the stochastic seasonal the last two states
    ! (y_c, y_s) load cos 2 pi t_del and sin 2 pi t_del, damped by e^{-kappa_s tau}.
    ! t (default 0) is the current time, needed with seasonal volatility.
    pure subroutine cnf_measurement(p, tau, tdel, d, z, t)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: tau, tdel
        real(dp), intent(out) :: d, z(:)
        real(dp), intent(in), optional :: t
        real(dp) :: e, t0, conv
        integer :: i, n

        t0 = 0
        if (present(t)) t0 = t
        n = p%n
        d = p%mu*tau + cnf_seasonal(p, tdel)
        do i = 1, n
            z(i) = exp(-p%kappa(i)*tau)
            d = d - p%lambda(i)*b_of(p%kappa(i), tau, z(i))
        end do
        call pair_sum(p, t0, tau, z(1:n), conv)
        d = d + 0.5_dp*conv
        if (p%sseas) then
            e = exp(-p%kappa_s*tau)
            z(n + 1) = e*cos(twopi*tdel)
            z(n + 2) = e*sin(twopi*tdel)
            ! variance of the seasonal at delivery: (cos^2 + sin^2) sigma_s^2 B_{2 kappa_s}
            d = d + 0.5_dp*p%sigma_s**2*s97_b(2*p%kappa_s, tau)
        end if
    end subroutine cnf_measurement

    pure real(dp) function cnf_log_futures(p, x, tau, tdel, t) result(lf)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: x(:), tau, tdel
        real(dp), intent(in), optional :: t
        real(dp) :: d, z(cnf_max_states)
        integer :: ns

        ns = nstates(p)
        call cnf_measurement(p, tau, tdel, d, z(1:ns), t)
        lf = d + dot_product(z(1:ns), x(1:ns))
    end function cnf_log_futures

    ! t0 (default 0) is the start of the step, needed with seasonal volatility.
    pure subroutine cnf_transition(p, dt, c, t, q, t0)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: c(:), t(:, :), q(:, :)
        real(dp), intent(in), optional :: t0
        real(dp) :: s0, e(cnf_max_factors), total
        integer :: i, n

        s0 = 0
        if (present(t0)) s0 = t0
        n = p%n
        c = 0
        c(1) = p%mu*dt
        t = 0
        q = 0
        do i = 1, n
            e(i) = exp(-p%kappa(i)*dt)
            t(i, i) = e(i)
        end do
        call pair_sum(p, s0, dt, e(1:n), total, q(1:n, 1:n))
        if (p%sseas) then
            do i = n + 1, n + 2
                t(i, i) = exp(-p%kappa_s*dt)
                q(i, i) = p%sigma_s**2*s97_b(2*p%kappa_s, dt)
            end do
        end if
    end subroutine cnf_transition

    ! ---------------------------------------------------------------- filter

    ! use(j) false holds tenor j out of the likelihood. ll(i) is date i's
    ! term (0 for the first). Optional: state(:, i) filtered, perr(i, :)
    ! pricing errors at the filtered state (all tenors), innov(i, :) one-step
    ! prediction errors (used tenors; NaN for held-out ones).
    subroutine cnf_filter(p, panel, use, ll, ok, state, perr, innov, pcov)
        type(cnf_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: state(:, :), perr(:, :), innov(:, :), pcov(:, :, :)
        integer :: n, ns, i, j, j1, nobs
        real(dp) :: a(cnf_max_states), pp(cnf_max_states, cnf_max_states), c(cnf_max_states), &
            tt(cnf_max_states, cnf_max_states), q(cnf_max_states, cnf_max_states), d(panel%m), &
            z(panel%m, cnf_max_states), h(panel%m), v(panel%m), y(panel%m), lli
        logical :: good

        n = p%n
        ns = nstates(p)
        ll = 0
        ok = valid(p)
        if (.not. ok) return
        h = p%me**2
        a = 0
        pp = 0
        j1 = findloc(.not. ieee_is_nan(panel%y(1, :)), .true., 1)
        a(1) = panel%y(1, j1) - cnf_seasonal(p, panel%tdel(1, j1))
        pp(1, 1) = 1
        do i = 2, n
            pp(i, i) = p%sigma(i)**2/(2*p%kappa(i)) + 0.01_dp
        end do
        do i = n + 1, ns
            pp(i, i) = p%sigma_s**2/(2*p%kappa_s) + 1.0e-4_dp
        end do
        do i = 1, panel%n
            if (i > 1) then
                call cnf_transition(p, panel%t(i) - panel%t(i - 1), c(1:ns), tt(1:ns, 1:ns), q(1:ns, 1:ns), &
                    panel%t(i - 1))
                call kalman_predict(a(1:ns), pp(1:ns, 1:ns), c(1:ns), tt(1:ns, 1:ns), q(1:ns, 1:ns))
            end if
            do j = 1, panel%m
                y(j) = panel%y(i, j)
                if (ieee_is_nan(y(j))) then
                    d(j) = 0
                    z(j, 1:ns) = 0
                else
                    call cnf_measurement(p, panel%tau(i, j), panel%tdel(i, j), d(j), z(j, 1:ns), panel%t(i))
                end if
                if (.not. use(j)) y(j) = nan()
            end do
            call kalman_update(a(1:ns), pp(1:ns, 1:ns), y, d, z(:, 1:ns), h, lli, nobs, v=v, ok=good)
            if (.not. good .or. lli /= lli) then
                ok = .false.
                ll = 0
                return
            end if
            if (i > 1) ll(i) = lli
            if (present(state)) state(1:ns, i) = a(1:ns)
            if (present(pcov)) pcov(1:ns, 1:ns, i) = pp(1:ns, 1:ns)
            if (present(innov)) innov(i, :) = v
            if (present(perr)) then
                do j = 1, panel%m
                    perr(i, j) = panel%y(i, j) - d(j) - dot_product(z(j, 1:ns), a(1:ns))
                end do
            end if
        end do
    end subroutine cnf_filter

    ! ------------------------------------------------------------- forecast

    ! Predict the state h years ahead of time t from the filtered mean a and
    ! covariance pc (cnf_filter's state and pcov): a_h = c + T a,
    ! P_h = T P T' + Q, with the exact transition over [t, t + h] under P.
    pure subroutine cnf_predict_state(p, a, pc, t, h, ah, ph)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: a(:), pc(:, :), t, h
        real(dp), intent(out) :: ah(:), ph(:, :)
        real(dp) :: c(cnf_max_states), tt(cnf_max_states, cnf_max_states), q(cnf_max_states, cnf_max_states)
        integer :: ns

        ns = nstates(p)
        call cnf_transition(p, h, c(1:ns), tt(1:ns, 1:ns), q(1:ns, 1:ns), t)
        ah(1:ns) = c(1:ns) + matmul(tt(1:ns, 1:ns), a(1:ns))
        ph(1:ns, 1:ns) = matmul(tt(1:ns, 1:ns), matmul(pc(1:ns, 1:ns), transpose(tt(1:ns, 1:ns)))) + q(1:ns, 1:ns)
    end subroutine cnf_predict_state

    ! Forecast at time t, h years ahead, of ln F(t + h, T) for the contract
    ! with T - t = tau and delivery tdel: mean and s.d. given the filtered
    ! state (a, pc). The s.d. covers state and process uncertainty, not the
    ! measurement error (add me_j^2 to the variance to forecast a quoted
    ! price). NaN if the contract has expired by t + h (h > tau).
    pure subroutine cnf_forecast(p, a, pc, t, h, tau, tdel, mean, sd)
        type(cnf_params), intent(in) :: p
        real(dp), intent(in) :: a(:), pc(:, :), t, h, tau, tdel
        real(dp), intent(out) :: mean, sd
        real(dp) :: ah(cnf_max_states), ph(cnf_max_states, cnf_max_states), d, z(cnf_max_states)
        integer :: ns

        if (h > tau .or. h < 0) then
            mean = nan()
            sd = nan()
            return
        end if
        ns = nstates(p)
        call cnf_predict_state(p, a, pc, t, h, ah, ph)
        call cnf_measurement(p, tau - h, tdel, d, z(1:ns), t + h)
        mean = d + dot_product(z(1:ns), ah(1:ns))
        sd = sqrt(max(dot_product(z(1:ns), matmul(ph(1:ns, 1:ns), z(1:ns))), 0.0_dp))
    end subroutine cnf_forecast

    real(dp) function cnf_loglik(p, panel, use) result(l)
        type(cnf_params), intent(in) :: p
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        real(dp) :: ll(panel%n)
        logical :: ok

        call cnf_filter(p, panel, use, ll, ok)
        l = sum(ll)
        if (.not. ok .or. l /= l) l = -huge(1.0_dp)
    end function cnf_loglik

    ! ----------------------------------------------------------------- fit

    ! Maximum likelihood from each start (same n, seasonal and tenors),
    ! keeping the best; the me of held-out tenors are held.
    subroutine cnf_fit(panel, starts, use, res, max_iter)
        type(s97_panel), intent(in) :: panel
        type(cnf_params), intent(in) :: starts(:)
        logical, intent(in) :: use(:)
        type(cnf_result), intent(out) :: res
        integer, intent(in), optional :: max_iter
        real(dp), allocatable :: t0(:), v(:)
        real(dp) :: f, fbest
        integer :: k, it, limit, np
        logical :: conv
        logical, allocatable :: free(:)
        type(cnf_params) :: tmpl

        limit = 3000
        if (present(max_iter)) limit = max_iter
        np = cnf_size(starts(1))
        allocate(free(np))
        free = .true.
        free(np - panel%m + 1:) = use
        fbest = huge(1.0_dp)
        res%p = starts(1)
        do k = 1, size(starts)
            tmpl = starts(k)
            if (cnf_loglik(tmpl, panel, use) <= -huge(1.0_dp)) cycle
            t0 = to_theta(tmpl)
            v = pack(t0, free)
            call bfgs_minimize_fd(objective, v, limit, 1.0e-5_dp, f, it, conv, h_fd=1.0e-6_dp)
            if (f < fbest) then
                fbest = f
                res%iterations = it
                res%converged = conv
                res%p = from_theta(tmpl, unpack(v, free, t0))
            end if
        end do
        res%free = free
        res%names = cnf_names(res%p)
        res%loglik = cnf_loglik(res%p, panel, use)
        res%nvalues = count(.not. ieee_is_nan(panel%y(2:, :)) .and. spread(use, 1, panel%n - 1))
        call standard_errors(panel, use, res)
    contains
        subroutine objective(vv, ff)
            real(dp), intent(in) :: vv(:)
            real(dp), intent(out) :: ff
            real(dp) :: l

            l = cnf_loglik(from_theta(tmpl, unpack(vv, free, t0)), panel, use)
            ff = merge(huge(1.0_dp)/4, -l/panel%n, l <= -huge(1.0_dp))
        end subroutine objective
    end subroutine cnf_fit

    subroutine standard_errors(panel, use, res)
        type(s97_panel), intent(in) :: panel
        logical, intent(in) :: use(:)
        type(cnf_result), intent(inout) :: res
        integer, allocatable :: ix(:)
        real(dp), allocatable :: th(:), tp(:), tm(:), hs(:, :), hi(:, :), sc(:, :), jac(:, :), vc(:, :)
        real(dp) :: f0, fpp, fpm, fmp, fmm, lp(panel%n), lm(panel%n)
        real(dp), parameter :: hh = 1.0e-3_dp, hd = 1.0e-4_dp
        integer :: m, i, j, k, np
        logical :: ok

        res%value = cnf_vector(res%p)
        np = size(res%value)
        allocate(res%se(np), res%se_naive(np))
        res%se = 0
        res%se_naive = 0
        th = to_theta(res%p)
        ix = pack([(i, i = 1, np)], res%free)
        m = size(ix)
        allocate(hs(m, m), hi(m, m), sc(panel%n, m), jac(np, m))
        f0 = ll_at(th)
        do i = 1, m
            do j = i, m
                tp = th
                if (i == j) then
                    tp(ix(i)) = tp(ix(i)) + hh
                    tm = th
                    tm(ix(i)) = tm(ix(i)) - hh
                    hs(i, i) = -(ll_at(tp) - 2*f0 + ll_at(tm))/hh**2
                else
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
            call per_date(tp, lp)
            tm = th
            tm(ix(i)) = tm(ix(i)) - hd
            call per_date(tm, lm)
            sc(:, i) = (lp - lm)/(2*hd)
            jac(:, i) = (cnf_vector(from_theta(res%p, tp)) - cnf_vector(from_theta(res%p, tm)))/(2*hd)
        end do
        call invert(hs, hi, ok)
        if (.not. ok) return
        vc = matmul(hi, matmul(matmul(transpose(sc), sc), hi))
        do k = 1, np
            res%se(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(vc, jac(k, :)))))
            res%se_naive(k) = sqrt(max(0.0_dp, dot_product(jac(k, :), matmul(hi, jac(k, :)))))
        end do
    contains
        real(dp) function ll_at(t) result(l)
            real(dp), intent(in) :: t(:)

            l = cnf_loglik(from_theta(res%p, t), panel, use)
        end function ll_at

        subroutine per_date(t, l)
            real(dp), intent(in) :: t(:)
            real(dp), intent(out) :: l(:)
            logical :: good

            call cnf_filter(from_theta(res%p, t), panel, use, l, good)
        end subroutine per_date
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
end module qf_commodity_nf

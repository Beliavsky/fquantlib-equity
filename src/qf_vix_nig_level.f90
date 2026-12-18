! Displaced VIX with NIG shocks whose skew depends on the level of VIX:
! a discrete-time Markov model at step dt (the sampling it was fitted on),
!   VIX = c + exp(x),
!   x' = mu + b (x - mu) + e,   b = e^{-kappa dt},
!   e ~ NIG(alpha, beta(VIX), delta h, -delta h beta/gamma),
!   beta(VIX) = alpha tanh(r0 + r1 ln(L/20)),  L = VIX clamped to [5, 100],
! with gamma = sqrt(alpha^2 - beta^2) and h = (1 - b^2)/(2 kappa). The shock
! has mean 0; its skewness 3 beta/(alpha sqrt(delta h gamma)) moves with the
! level: r1 < 0 makes upward shocks relatively larger at low VIX, where a
! large fall is implausible, and the distribution more symmetric at high
! VIX, where falls of the same size are possible. r1 = 0 is the
! constant-skew NIG model (qf_vix_nig), in its discrete-time form. The clamp
! keeps beta/alpha below 1, so the upper tail of every step decays at rate
! alpha - beta(L) >= alpha (1 - max rho) and the future exists when that is
! above 1.
!
! The model is not affine, so pricing propagates the distribution of x on a
! grid (nig_level_strip): ns = max(1, nint(tau/dt)) steps of tau/ns; 1600
! cells over the mean -8 and +12 OU standard deviations; the transition
! from cell i to cell j is the NIG mass of cell j (3-point Gauss-Legendre
! within the cell) given x_i, rows renormalized for the mass beyond the
! grid. The first step starts from x_0 exactly. Future and calls are sums
! over the cells.
!
! Estimation (nig_level_fit). With c given (default: the constant-skew
! nig_fit), x = ln(VIX - c), the AR(1) by least squares, then the
! innovations by maximum likelihood with the skew depending on the level at
! the start of each step: (alpha, r0, r1, delta), and again with r1 = 0, for
! the likelihood-ratio test of a constant skew.
module qf_vix_nig_level
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid
    use qf_vix_nig, only: nig_log_density, nig_nelder_mead, nig_fit, nig_fit_result
    implicit none
    private

    integer, parameter, public :: nig_level_cells = 1600
    real(dp), parameter :: level_lo = 5, level_hi = 100

    type, public :: nig_level_vix
        real(dp) :: c = 0              ! floor, VIX points
        real(dp) :: kappa = 0          ! mean reversion of x = ln(VIX - c), per year
        real(dp) :: mu = 0             ! long-run mean of x
        real(dp) :: alpha = 0          ! NIG tail parameter
        real(dp) :: delta = 0          ! NIG scale per year (one step: delta h)
        real(dp) :: r0 = 0, r1 = 0     ! beta/alpha = tanh(r0 + r1 ln(L/20))
        real(dp) :: dt = 1.0_dp/252    ! model step, years
    end type nig_level_vix

    type, public :: nig_level_fit_result
        type(nig_level_vix) :: model
        real(dp) :: loglik             ! profile log likelihood of the VIX series, level-dependent skew
        real(dp) :: loglik_constant    ! the same with r1 = 0
        real(dp) :: r0_constant        ! r0 of the constant-skew fit
        integer :: n, status
    end type nig_level_fit_result

    public :: nig_level_beta, nig_level_skewness, nig_level_strip, nig_level_fit, nig_level_max_moment
contains
    pure elemental real(dp) function nig_level_beta(p, vix) result(b)
        type(nig_level_vix), intent(in) :: p
        real(dp), intent(in) :: vix

        b = p%alpha*tanh(p%r0 + p%r1*log(min(max(vix, level_lo), level_hi)/20))
    end function nig_level_beta

    pure real(dp) function step_h(p, step)
        type(nig_level_vix), intent(in) :: p
        real(dp), intent(in) :: step

        if (p%kappa*step > 1.0e-10_dp) then
            step_h = (1 - exp(-2*p%kappa*step))/(2*p%kappa)
        else
            step_h = step
        end if
    end function step_h

    ! Skewness of one model step's shock at the level vix.
    pure elemental real(dp) function nig_level_skewness(p, vix) result(s)
        type(nig_level_vix), intent(in) :: p
        real(dp), intent(in) :: vix
        real(dp) :: be, g, d

        be = nig_level_beta(p, vix)
        g = sqrt(p%alpha**2 - be**2)
        d = p%delta*step_h(p, p%dt)
        s = 3*be/(p%alpha*sqrt(d*g))
    end function nig_level_skewness

    ! The smallest upper-tail decay rate alpha - beta over the clamped levels:
    ! E[(VIX - c)^q] over one step is finite for q below it.
    pure real(dp) function nig_level_max_moment(p) result(q)
        type(nig_level_vix), intent(in) :: p

        q = p%alpha - max(nig_level_beta(p, level_lo), nig_level_beta(p, level_hi))
    end function nig_level_max_moment

    ! Future and undiscounted calls and puts on VIX_tau. status qf_invalid
    ! for bad inputs or when the future would not exist (max moment <= 1).
    pure subroutine nig_level_strip(p, vix0, tau, strike, future, call, put, status)
        type(nig_level_vix), intent(in) :: p
        real(dp), intent(in) :: vix0, tau, strike(:)
        real(dp), intent(out) :: future, call(:), put(:)
        integer, intent(out) :: status
        integer, parameter :: n = nig_level_cells
        real(dp) :: x(n), prob(n), nxt(n), row(n), step, b, h, dx, lo, hi, x0, sdt, mt, v(n)
        real(dp), allocatable :: kern(:, :)
        integer :: ns, i, k

        future = ieee_value(0.0_dp, ieee_quiet_nan)
        call = future
        put = future
        status = qf_invalid
        if (size(call) /= size(strike) .or. size(put) /= size(strike)) return
        if (.not. (p%alpha > 0 .and. p%delta > 0 .and. p%kappa >= 0 .and. p%dt > 0)) return
        if (.not. (vix0 > p%c .and. tau > 0)) return
        if (.not. (nig_level_max_moment(p) > 1)) return
        ns = max(1, nint(tau/p%dt))
        step = tau/ns
        b = exp(-p%kappa*step)
        h = step_h(p, step)
        x0 = log(vix0 - p%c)
        mt = p%mu + (x0 - p%mu)*exp(-p%kappa*tau)
        ! OU standard deviation over tau from the variance per year at beta = 0
        sdt = sqrt(p%delta/p%alpha*step_h(p, tau))
        sdt = max(sdt, 3*sqrt(p%delta/p%alpha*h))
        lo = min(x0, mt) - 8*sdt
        hi = max(x0, mt) + 12*sdt
        dx = (hi - lo)/n
        x = [(lo + (i - 0.5_dp)*dx, i = 1, n)]
        v = p%c + exp(x)
        call transition(x0, prob)
        if (ns > 1) then
            allocate(kern(n, n))
            do i = 1, n
                call transition(x(i), row)
                kern(:, i) = row               ! column i: from cell i
            end do
            do k = 2, ns
                nxt = matmul(kern, prob)
                prob = nxt
            end do
        end if
        future = sum(prob*v)
        do k = 1, size(strike)
            call(k) = sum(prob*max(v - strike(k), 0.0_dp))
            put(k) = sum(prob*max(strike(k) - v, 0.0_dp))
        end do
        status = qf_ok
    contains
        ! NIG cell masses of x' given x, renormalized over the grid.
        pure subroutine transition(xf, mass)
            real(dp), intent(in) :: xf
            real(dp), intent(out) :: mass(n)
            real(dp), parameter :: g3(3) = [-0.7745966692414834_dp, 0.0_dp, 0.7745966692414834_dp], &
                w3(3) = [5.0_dp/18, 8.0_dp/18, 5.0_dp/18]
            real(dp) :: be, ga, d, loc, m
            integer :: j, q

            be = nig_level_beta(p, p%c + exp(xf))
            ga = sqrt(p%alpha**2 - be**2)
            d = p%delta*h
            loc = -d*be/ga
            m = p%mu + b*(xf - p%mu)
            mass = 0
            do q = 1, 3
                mass = mass + w3(q)*dx*exp(nig_log_density(x + 0.5_dp*dx*g3(q) - m, p%alpha, be, d, loc))
            end do
            if (sum(mass) > 0) mass = mass/sum(mass)
            do j = 1, n
                if (.not. ieee_is_finite(mass(j))) mass(j) = 0
            end do
        end subroutine transition
    end subroutine nig_level_strip

    ! Fit to a positive series at spacing dt; c defaults to the constant-skew
    ! nig_fit floor.
    function nig_level_fit(vix, dt, c) result(out)
        real(dp), intent(in) :: vix(:), dt
        real(dp), intent(in), optional :: c
        type(nig_level_fit_result) :: out
        type(nig_fit_result) :: f0
        real(dp), allocatable :: x(:), z(:), lv(:)
        real(dp) :: cc, mx, my, sxx, sxy, a, b, s, th(4), th0(3), kap, jac
        integer :: n

        out%status = qf_invalid
        out%n = size(vix) - 1
        if (size(vix) < 30 .or. .not. (dt > 0) .or. .not. all(vix > 0)) return
        if (present(c)) then
            cc = c
        else
            f0 = nig_fit(vix, dt)
            if (f0%status /= qf_ok) return
            cc = f0%c
        end if
        if (.not. all(vix > cc)) return
        n = size(vix) - 1
        x = log(vix - cc)
        mx = sum(x(:n))/n
        my = sum(x(2:))/n
        sxx = sum((x(:n) - mx)**2)
        sxy = sum((x(:n) - mx)*(x(2:) - my))
        b = sxy/sxx
        a = my - b*mx
        if (.not. (b > 0 .and. b < 1)) return
        z = x(2:) - a - b*x(:n)
        s = sqrt(sum(z*z)/n)
        z = z/s
        lv = log(min(max(vix(:n), level_lo), level_hi)/20)
        jac = -sum(x(2:)) - n*log(s)
        th0 = [log(1.5_dp), 0.0_dp, log(1.5_dp)]
        call nig_nelder_mead(constant, th0, 0.3_dp, 5000)
        call nig_nelder_mead(constant, th0, 0.1_dp, 5000)
        out%loglik_constant = -constant(th0) + jac
        th = [th0(1), th0(2), 0.0_dp, th0(3)]
        call nig_nelder_mead(varying, th, 0.3_dp, 8000)
        call nig_nelder_mead(varying, th, 0.1_dp, 8000)
        out%loglik = -varying(th) + jac
        kap = -log(b)/dt
        out%model = nig_level_vix(cc, kap, a/(1 - b), exp(th(1))/s, exp(th(4))*s/((1 - b*b)/(2*kap)), &
            th(2), th(3), dt)
        out%r0_constant = th0(2)
        out%status = qf_ok
    contains
        real(dp) function varying(t)
            real(dp), intent(in) :: t(:)

            varying = nll(t(1), t(2), t(3), t(4))
        end function varying

        real(dp) function constant(t)
            real(dp), intent(in) :: t(:)

            constant = nll(t(1), t(2), 0.0_dp, t(3))
        end function constant

        ! Standardized units: alpha = e^{la}, delta = e^{ld}.
        real(dp) function nll(la, r0, r1, ld)
            real(dp), intent(in) :: la, r0, r1, ld
            real(dp) :: al, d, be(size(z)), ga(size(z))

            al = exp(la)
            d = exp(ld)
            nll = huge(1.0_dp)
            if (.not. (al < 1.0e4_dp .and. d < 1.0e4_dp .and. d > 1.0e-6_dp)) return
            be = al*tanh(r0 + r1*lv)
            ga = sqrt(al*al - be*be)
            if (.not. all(ga > 0)) return
            nll = -sum(nig_log_density(z, al, be, d, -d*be/ga))
            if (.not. ieee_is_finite(nll)) nll = huge(1.0_dp)
        end function nll
    end function nig_level_fit
end module qf_vix_nig_level

! Bivariate tree for Merton's jump diffusion (Hilliard and Schwartz,
! "Pricing European and American derivatives under a jump-diffusion
! process: a bivariate tree approach", SSRN 398480, 2003):
!
!   dS/S = (b - lambda kbar) dt + sigma dz + k dq,   b = r - d,
!   ln(1 + k) ~ N(gamma - delta^2/2, delta^2),        kbar = e^gamma - 1.
!
! ln(S/S0) = X + Y, with X the diffusion and Y the compound-Poisson sum
! of log jumps. Each step of length dt moves X by +-sigma sqrt(dt), up
! with probability p = (1 + sqrt(dt)/sigma (b - lambda kbar - sigma^2/2))/2
! (Nelson and Ramaswamy), and Y by j h, j = -m..m, with probabilities q_j
! matching the first 2m moments of the log-jump sum over dt. The node
! spacing is h = sqrt(gamma0^2 + delta^2), gamma0 = gamma - delta^2/2.
! X and Y are independent, so the joint probability is p q_j or (1 - p) q_j.
! At step i the nodes are (a, c), a = 0..i up moves of X and
! c = -m i..m i, with ln(S/S0) = (2a - i) sigma sqrt(dt) + c h.
!
! The moments over dt follow from the cumulants kappa_i = lambda dt
! E[J^i] (J the normal log jump). The paper notes mu'_i = kappa_i + O(dt^2)
! and allows either; jt_cumulants selects the cumulants in place of the
! moments. Discounting is e^{-r dt}, or 1/(1 + r dt) as the paper's eq. 10
! writes it (jt_simple). The probabilities can be slightly negative for
! some jump laws (the paper's Figures 5-6); jt_setup reports the smallest.
! The jump axis is cut at |c h| <= 30 (ln S/S0 within +-30 from jumps, a
! bound no practical jump law reaches with visible probability; values
! beyond it are taken flat), so that large jumps such as the paper's
! real-options example (log jump -0.8, 900 steps) cannot overflow.
module qf_jump_tree
    use qf_equity, only: dp, qf_call, qf_put
    implicit none
    private

    integer, parameter, public :: jt_exact = 0, jt_cumulants = 1
    integer, parameter, public :: jt_continuous = 0, jt_simple = 1

    type, public :: jt_model
        real(dp) :: sigma = 0.2_dp, lambda = 0, gamma = 0, delta = 0
    end type jt_model

    type, public :: jt_lattice
        integer :: n = 0, m = 0, cmax = 0
        real(dp) :: dt = 0, dx = 0, h = 0, p = 0.5_dp, disc = 1, qmin = 0
        real(dp), allocatable :: q(:)        ! q(-m:m)
    end type jt_lattice

    public :: jt_setup, jt_step, jt_price, jt_jump_probabilities, jt_log_spot, jt_width

contains

    ! probabilities q(-m:m) of the jump factor over one step of length dt
    ! with spacing h; ok is false if the moment system is singular
    pure subroutine jt_jump_probabilities(model, dt, m, h, mode, q, ok)
        type(jt_model), intent(in) :: model
        real(dp), intent(in) :: dt, h
        integer, intent(in) :: m, mode
        real(dp), intent(out) :: q(-m:m)
        logical, intent(out) :: ok
        real(dp) :: ej(0:2*m), kap(2*m), mom(0:2*m), a(2*m + 1, 2*m + 2), g0, binom, row(2*m + 2)
        integer :: i, j, k, nn, piv

        q = 0
        ok = .true.
        if (m == 0 .or. model%lambda == 0 .or. h == 0) then
            q(0) = 1
            return
        end if
        nn = 2*m + 1
        g0 = model%gamma - 0.5_dp*model%delta**2
        ! raw moments of the normal log jump
        ej(0) = 1
        ej(1) = g0
        do i = 2, 2*m
            ej(i) = g0*ej(i - 1) + (i - 1)*model%delta**2*ej(i - 2)
        end do
        kap = model%lambda*dt*ej(1:2*m)
        if (mode == jt_cumulants) then
            mom(1:) = kap
        else
            ! mu'_n = sum_k C(n-1, k-1) kappa_k mu'_{n-k}
            mom(0) = 1
            do i = 1, 2*m
                mom(i) = 0
                binom = 1
                do k = 1, i
                    mom(i) = mom(i) + binom*kap(k)*mom(i - k)
                    binom = binom*(i - k)/k
                end do
            end do
        end if
        ! sum_j j^i q_j = mom_i / h^i, i = 1..2m; sum_j q_j = 1
        do i = 1, 2*m
            do j = -m, m
                a(i, j + m + 1) = real(j, dp)**i
            end do
            a(i, nn + 1) = mom(i)/h**i
        end do
        a(nn, 1:nn) = 1
        a(nn, nn + 1) = 1
        do k = 1, nn
            piv = k - 1 + maxloc(abs(a(k:nn, k)), dim=1)
            if (abs(a(piv, k)) < 1.0e-300_dp) then
                ok = .false.
                return
            end if
            row = a(piv, :)
            a(piv, :) = a(k, :)
            a(k, :) = row
            do i = k + 1, nn
                a(i, k:) = a(i, k:) - a(i, k)/a(k, k)*a(k, k:)
            end do
        end do
        do k = nn, 1, -1
            q(k - m - 1) = (a(k, nn + 1) - dot_product(a(k, k + 1:nn), q(k - m:m)))/a(k, k)
        end do
    end subroutine jt_jump_probabilities

    ! lattice for n steps to time t with 2m + 1 jump nodes
    pure subroutine jt_setup(model, t, r, d, n, m, lat, ok, mode, discounting, h)
        type(jt_model), intent(in) :: model
        real(dp), intent(in) :: t, r, d
        integer, intent(in) :: n, m
        type(jt_lattice), intent(out) :: lat
        logical, intent(out) :: ok
        integer, intent(in), optional :: mode, discounting
        real(dp), intent(in), optional :: h
        real(dp) :: g0, alpha
        integer :: md, dc

        md = jt_exact
        if (present(mode)) md = mode
        dc = jt_continuous
        if (present(discounting)) dc = discounting
        lat%n = n
        lat%dt = t/n
        lat%dx = model%sigma*sqrt(lat%dt)
        g0 = model%gamma - 0.5_dp*model%delta**2
        lat%m = m
        lat%h = sqrt(g0**2 + model%delta**2)
        if (present(h)) lat%h = h
        if (model%lambda == 0 .or. lat%h == 0) lat%m = 0
        lat%cmax = lat%m*n
        if (lat%m > 0) lat%cmax = min(lat%cmax, max(lat%m, ceiling(30/lat%h)))
        allocate(lat%q(-lat%m:lat%m))
        call jt_jump_probabilities(model, lat%dt, lat%m, lat%h, md, lat%q, ok)
        alpha = r - d - model%lambda*(exp(model%gamma) - 1) - 0.5_dp*model%sigma**2
        lat%p = 0.5_dp*(1 + sqrt(lat%dt)/model%sigma*alpha)
        if (dc == jt_simple) then
            lat%disc = 1/(1 + r*lat%dt)
        else
            lat%disc = exp(-r*lat%dt)
        end if
        lat%qmin = min(minval(lat%q), lat%p, 1 - lat%p)
        ok = ok .and. model%sigma > 0 .and. n > 0
    end subroutine jt_setup

    ! half-width of the jump axis at step i: c = -w..w
    pure integer function jt_width(lat, i) result(w)
        type(jt_lattice), intent(in) :: lat
        integer, intent(in) :: i
        w = min(lat%m*i, lat%cmax)
    end function jt_width

    ! ln(S/S0) at node (a, c) of step i: x(0:i, -w:w), w = jt_width(lat, i)
    pure subroutine jt_log_spot(lat, i, x)
        type(jt_lattice), intent(in) :: lat
        integer, intent(in) :: i
        real(dp), intent(out) :: x(0:, -jt_width(lat, i):)
        integer :: a, c
        do c = -jt_width(lat, i), jt_width(lat, i)
            do a = 0, i
                x(a, c) = (2*a - i)*lat%dx + c*lat%h
            end do
        end do
    end subroutine jt_log_spot

    ! one step back: f(0:i, -w_i:w_i) from fnext(0:i+1, -w_{i+1}:w_{i+1})
    pure subroutine jt_step(lat, i, fnext, f)
        type(jt_lattice), intent(in) :: lat
        integer, intent(in) :: i
        real(dp), intent(in) :: fnext(0:, -jt_width(lat, i + 1):)
        real(dp), intent(out) :: f(0:, -jt_width(lat, i):)
        real(dp) :: g(0:i, -jt_width(lat, i + 1):jt_width(lat, i + 1))
        integer :: c, j, m, w0, w1, a, cj
        real(dp) :: pu, pd, qj

        m = lat%m
        w0 = jt_width(lat, i)
        w1 = jt_width(lat, i + 1)
        pu = lat%p
        pd = 1 - lat%p
        do c = -w1, w1
            do a = 0, i
                g(a, c) = pu*fnext(a + 1, c) + pd*fnext(a, c)
            end do
        end do
        do c = -w0, w0
            f(0:i, c) = 0
            do j = -m, m
                cj = max(-w1, min(w1, c + j))
                qj = lat%disc*lat%q(j)
                do a = 0, i
                    f(a, c) = f(a, c) + qj*g(a, cj)
                end do
            end do
        end do
    end subroutine jt_step

    ! European or American call or put by the bivariate tree
    pure function jt_price(side, s, k, t, r, d, model, n, m, american, mode, discounting, h) result(price)
        integer, intent(in) :: side, n, m
        real(dp), intent(in) :: s, k, t, r, d
        type(jt_model), intent(in) :: model
        logical, intent(in), optional :: american
        integer, intent(in), optional :: mode, discounting
        real(dp), intent(in), optional :: h
        real(dp) :: price
        type(jt_lattice) :: lat
        real(dp), allocatable :: f(:, :), fn(:, :), ea(:), eb(:)
        real(dp) :: w
        logical :: ok, am
        integer :: i, a, c, mm, wi

        price = -1
        am = .false.
        if (present(american)) am = american
        call jt_setup(model, t, r, d, n, m, lat, ok, mode, discounting, h)
        if (.not. ok) return
        mm = jt_width(lat, n)
        w = real(side, dp)
        allocate(fn(0:n, -mm:mm), ea(-n:n), eb(-mm:mm))
        do a = -n, n
            ea(a) = exp(a*lat%dx)
        end do
        do c = -mm, mm
            eb(c) = exp(c*lat%h)
        end do
        do c = -mm, mm
            do a = 0, n
                fn(a, c) = max(w*(s*ea(2*a - n)*eb(c) - k), 0.0_dp)
            end do
        end do
        do i = n - 1, 0, -1
            wi = jt_width(lat, i)
            allocate(f(0:i, -wi:wi))
            call jt_step(lat, i, fn, f)
            if (am) then
                do c = -wi, wi
                    do a = 0, i
                        f(a, c) = max(f(a, c), w*(s*ea(2*a - i)*eb(c) - k))
                    end do
                end do
            end if
            call move_alloc(f, fn)
        end do
        price = fn(0, 0)
    end function jt_price
end module qf_jump_tree

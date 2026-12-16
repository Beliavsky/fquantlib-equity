! BFGS quasi-Newton minimizer with a backtracking Armijo line search, from
! garch-bfgs (https://github.com/beliavsky/garch-bfgs, bfgs.f90, MIT licence,
! Copyright (c) 2026 Beliavsky).
!
! The inverse Hessian approximation starts at the identity and takes the
! standard BFGS update; the update is skipped when the curvature condition
! s'y > 0 fails, and H is reset to the identity when the search direction is
! not a descent direction. bfgs_minimize takes an objective that returns its
! gradient; bfgs_minimize_fd one that returns only f, with a central
! finite-difference gradient (step h_fd) computed once per accepted iterate.
! Both minimize over unconstrained parameters: map constrained ones first.
module qf_bfgs
    use qf_equity, only: dp
    implicit none
    private

    public :: bfgs_minimize, bfgs_minimize_fd

    abstract interface
        subroutine obj_iface(p, f, g)
            import :: dp
            real(dp), intent(in) :: p(:)
            real(dp), intent(out) :: f, g(:)
        end subroutine obj_iface
        subroutine obj_f_iface(p, f)
            import :: dp
            real(dp), intent(in) :: p(:)
            real(dp), intent(out) :: f
        end subroutine obj_f_iface
    end interface

    real(dp), parameter :: c1 = 1.0e-4_dp, shrink = 0.5_dp, alpha_min = 1.0e-12_dp
    integer, parameter :: max_ls = 60
contains
    ! Minimizes func from p (updated in place). Converged when the gradient
    ! norm falls below gtol; iterations counts accepted steps.
    subroutine bfgs_minimize(func, p, max_iter, gtol, f_opt, iterations, converged)
        procedure(obj_iface) :: func
        real(dp), intent(inout) :: p(:)
        integer, intent(in) :: max_iter
        real(dp), intent(in) :: gtol
        real(dp), intent(out) :: f_opt
        integer, intent(out) :: iterations
        logical, intent(out) :: converged
        real(dp) :: f, f_new, g(size(p)), g_new(size(p)), p_new(size(p)), h(size(p),size(p)), d(size(p))
        integer :: iter

        call identity(h)
        call func(p, f, g)
        converged = .false.
        iterations = 0
        do iter = 1, max_iter
            if (.not. (norm2(g) >= gtol)) then
                converged = norm2(g) < gtol
                exit
            end if
            iterations = iter
            call direction(h, g, d)
            call backtrack(p, f, g, d, p_new, f_new, g_new)
            call update(h, p_new - p, g_new - g)
            p = p_new
            f = f_new
            g = g_new
        end do
        f_opt = f
    contains
        subroutine backtrack(p0, f0, g0, dd, p1, f1, g1)
            real(dp), intent(in) :: p0(:), f0, g0(:), dd(:)
            real(dp), intent(out) :: p1(:), f1, g1(:)
            real(dp) :: alpha, slope
            integer :: k

            slope = dot_product(g0, dd)
            alpha = 1
            do k = 1, max_ls
                p1 = p0 + alpha*dd
                call func(p1, f1, g1)
                if (f1 <= f0 + c1*alpha*slope .or. alpha < alpha_min) return
                alpha = shrink*alpha
            end do
        end subroutine backtrack
    end subroutine bfgs_minimize

    ! As bfgs_minimize with a central-difference gradient. A non-finite f (a
    ! trial point the objective rejects) counts as no decrease in the line
    ! search. evaluations counts calls of func_f.
    subroutine bfgs_minimize_fd(func_f, p, max_iter, gtol, f_opt, iterations, converged, h_fd, evaluations)
        procedure(obj_f_iface) :: func_f
        real(dp), intent(inout) :: p(:)
        integer, intent(in) :: max_iter
        real(dp), intent(in) :: gtol
        real(dp), intent(out) :: f_opt
        integer, intent(out) :: iterations
        logical, intent(out) :: converged
        real(dp), intent(in), optional :: h_fd
        integer, intent(out), optional :: evaluations
        real(dp) :: f, f_new, g(size(p)), g_new(size(p)), p_new(size(p)), h(size(p),size(p)), d(size(p)), step
        integer :: iter, calls

        step = 1.0e-5_dp
        if (present(h_fd)) step = h_fd
        calls = 0
        call identity(h)
        call func_f(p, f)
        calls = calls + 1
        call gradient(p, g)
        converged = .false.
        iterations = 0
        do iter = 1, max_iter
            if (.not. (norm2(g) >= gtol)) then
                converged = norm2(g) < gtol
                exit
            end if
            call direction(h, g, d)
            call backtrack_f(p, f, g, d, p_new, f_new)
            if (.not. (f_new < f)) exit             ! no decrease: as far as the line search can go
            iterations = iter
            call gradient(p_new, g_new)
            call update(h, p_new - p, g_new - g)
            p = p_new
            f = f_new
            g = g_new
        end do
        f_opt = f
        if (present(evaluations)) evaluations = calls
    contains
        subroutine gradient(x, gx)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: gx(:)
            real(dp) :: xp(size(x)), fp, fm
            integer :: i

            do i = 1, size(x)
                xp = x
                xp(i) = x(i) + step
                call func_f(xp, fp)
                xp(i) = x(i) - step
                call func_f(xp, fm)
                gx(i) = (fp - fm)/(2*step)
            end do
            calls = calls + 2*size(x)
        end subroutine gradient

        subroutine backtrack_f(p0, f0, g0, dd, p1, f1)
            real(dp), intent(in) :: p0(:), f0, g0(:), dd(:)
            real(dp), intent(out) :: p1(:), f1
            real(dp) :: alpha, slope
            integer :: k

            slope = dot_product(g0, dd)
            alpha = 1
            do k = 1, max_ls
                p1 = p0 + alpha*dd
                call func_f(p1, f1)
                calls = calls + 1
                if (f1 <= f0 + c1*alpha*slope) return
                if (alpha < alpha_min) exit
                alpha = shrink*alpha
            end do
            p1 = p0
            f1 = f0
        end subroutine backtrack_f
    end subroutine bfgs_minimize_fd

    pure subroutine identity(h)
        real(dp), intent(out) :: h(:,:)
        integer :: i

        h = 0
        do i = 1, size(h, 1)
            h(i,i) = 1
        end do
    end subroutine identity

    ! d = -H g, or steepest descent (and H reset) if that is not downhill.
    pure subroutine direction(h, g, d)
        real(dp), intent(inout) :: h(:,:)
        real(dp), intent(in) :: g(:)
        real(dp), intent(out) :: d(:)

        d = -matmul(h, g)
        if (.not. (dot_product(g, d) < 0)) then
            call identity(h)
            d = -g
        end if
    end subroutine direction

    ! H <- (I - rho s y') H (I - rho y s') + rho s s', when s'y > 0.
    pure subroutine update(h, s, y)
        real(dp), intent(inout) :: h(:,:)
        real(dp), intent(in) :: s(:), y(:)
        real(dp) :: a(size(s),size(s)), sy, rho
        integer :: i, j

        sy = dot_product(s, y)
        if (.not. (sy > 1.0e-10_dp*norm2(s)*norm2(y))) return
        rho = 1/sy
        do j = 1, size(s)
            do i = 1, size(s)
                a(i,j) = -rho*s(i)*y(j)
            end do
            a(j,j) = a(j,j) + 1
        end do
        h = matmul(a, matmul(h, transpose(a))) + rho*spread(s, 2, size(s))*spread(s, 1, size(s))
    end subroutine update
end module qf_bfgs

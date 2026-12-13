! Copyright (c) 2021-2025, Jacob Williams (upstream roots-fortran).
! Adapted from roots-fortran src/root_module.F90, routine brent,
! revision 85dc6b98404a61d49944939414f7f56c3f32edd1.
! See licenses/roots-fortran.txt for upstream terms and attribution.
module qf_brent
    use iso_fortran_env, only: real64
    implicit none
    private
    public :: brent
    abstract interface
        pure function objective(x, context) result(y)
            import real64
            real(real64), intent(in) :: x, context(:)
            real(real64) :: y
        end function objective
    end interface
contains
    pure subroutine brent(fun, context, left, right, fleft, fright, root, converged)
        procedure(objective) :: fun
        real(real64), intent(in) :: context(:), left, right, fleft, fright
        real(real64), intent(out) :: root
        logical, intent(out) :: converged
        real(real64), parameter :: eps = epsilon(1.0_real64)
        real(real64) :: a, b, c, d, e, fa, fb, fc, tol, xm, p, q, r, s
        integer :: i

        a = left
        b = right
        fa = fleft
        fb = fright
        c = a
        fc = fa
        d = b-a
        e = d
        converged = .false.
        do i = 1, 256
            if (abs(fc) < abs(fb)) then
                a = b
                b = c
                c = a
                fa = fb
                fb = fc
                fc = fa
            end if
            tol = 4*eps*abs(b) + tiny(b)
            xm = 0.5_real64*(c-b)
            if (abs(xm) <= tol .or. abs(fb) <= 8*eps) then
                converged = .true.
                exit
            end if
            if (abs(e) >= tol .and. abs(fa) > abs(fb)) then
                s = fb/fa
                if (a /= c) then
                    q = fa/fc
                    r = fb/fc
                    p = s*(2*xm*q*(q-r)-(b-a)*(r-1))
                    q = (q-1)*(r-1)*(s-1)
                else
                    p = 2*xm*s
                    q = 1-s
                end if
                if (p <= 0) then
                    p = -p
                else
                    q = -q
                end if
                s = e
                e = d
                if (2*p >= 3*xm*q-abs(tol*q) .or. p >= abs(0.5_real64*s*q)) then
                    d = xm
                    e = d
                else
                    d = p/q
                end if
            else
                d = xm
                e = d
            end if
            a = b
            fa = fb
            if (abs(d) <= tol) then
                b = b + sign(tol,xm)
            else
                b = b + d
            end if
            fb = fun(b,context)
            if (sign(1.0_real64,fb) == sign(1.0_real64,fc)) then
                c = a
                fc = fa
                d = b-a
                e = d
            end if
        end do
        root = b
    end subroutine brent
end module qf_brent

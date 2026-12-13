module qf_tridiagonal
    use iso_fortran_env, only: real64
    implicit none
    private
    public :: solve_policy_tridiagonal, solve_variable_policy_tridiagonal
contains
    ! Unit diagonal and constant left/right coefficients. Replacing an
    ! exercise row with an identity row does not change neighboring rows.
    pure subroutine solve_policy_tridiagonal(left,right,rhs,obstacle,exercise,solution,work,ok)
        real(real64), intent(in) :: left,right,rhs(:),obstacle(:)
        logical, intent(in) :: exercise(:)
        real(real64), intent(out) :: solution(:),work(:)
        logical, intent(out) :: ok
        integer :: i,n
        real(real64) :: pivot,a,b,previous_c,previous_y

        ok = .false.
        n = size(rhs)
        if (n < 1) return
        if (any([size(obstacle),size(exercise),size(solution),size(work)] /= n)) return
        previous_c = 0
        previous_y = 0
        do i = 1,n
            if (exercise(i)) then
                work(i) = 0
                solution(i) = obstacle(i)
            else
                a = left
                if (i == 1) a = 0
                b = right
                if (i == n) b = 0
                pivot = 1-a*previous_c
                if (pivot <= 64*epsilon(pivot)) return
                work(i) = b/pivot
                solution(i) = (rhs(i)-a*previous_y)/pivot
            end if
            previous_c = work(i)
            previous_y = solution(i)
        end do
        do i = n-1,1,-1
            solution(i) = solution(i)-work(i)*solution(i+1)
        end do
        ok = .true.
    end subroutine solve_policy_tridiagonal
    ! Unit diagonal with independent coefficients in each row.
    pure subroutine solve_variable_policy_tridiagonal(left,right,rhs,obstacle,exercise,solution,work,ok)
        real(real64), intent(in) :: left(:),right(:),rhs(:),obstacle(:)
        logical, intent(in) :: exercise(:)
        real(real64), intent(out) :: solution(:),work(:)
        logical, intent(out) :: ok
        integer :: i,n
        real(real64) :: pivot,a,b,previous_c,previous_y

        ok = .false.
        n = size(rhs)
        if (n < 1) return
        if (any([size(left),size(right),size(obstacle),size(exercise),size(solution),size(work)] /= n)) return
        previous_c = 0
        previous_y = 0
        do i = 1,n
            if (exercise(i)) then
                work(i) = 0
                solution(i) = obstacle(i)
            else
                a = left(i)
                if (i == 1) a = 0
                b = right(i)
                if (i == n) b = 0
                pivot = 1-a*previous_c
                if (pivot <= 64*epsilon(pivot)) return
                work(i) = b/pivot
                solution(i) = (rhs(i)-a*previous_y)/pivot
            end if
            previous_c = work(i)
            previous_y = solution(i)
        end do
        do i = n-1,1,-1
            solution(i) = solution(i)-work(i)*solution(i+1)
        end do
        ok = .true.
    end subroutine solve_variable_policy_tridiagonal
end module qf_tridiagonal

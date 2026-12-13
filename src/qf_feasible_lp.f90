! Small feasible-start simplex for maximize objective*x, A*x<=b, x>=0.
module qf_feasible_lp
    use qf_equity, only: dp
    implicit none
    private
    public :: feasible_lp_max
contains
    pure subroutine feasible_lp_max(a,b,objective,x,ok)
        real(dp), intent(in) :: a(:,:),b(:),objective(:)
        real(dp), intent(out) :: x(:)
        logical, intent(out) :: ok
        real(dp), allocatable :: tab(:,:),dual(:)
        integer, allocatable :: basic(:),nonbasic(:)
        real(dp), parameter :: eps = 2.e-11_dp
        real(dp) :: step,best,inv,entry,pivot,largest
        integer :: n,m,i,j,s,r,k,iter
        n = size(objective)
        m = size(b)
        allocate(tab(m+1,n+1),basic(m),nonbasic(n),dual(m))
        tab(:m,:n) = a
        tab(:m,n+1) = max(0._dp,b)
        tab(m+1,:n) = -objective
        tab(m+1,n+1) = 0
        basic = [(n+i,i=1,m)]
        nonbasic = [(j,j=1,n)]
        ok = .false.
        do iter = 1,25000
            s = minloc(tab(m+1,:n),dim=1)
            if (tab(m+1,s) >= -eps) s = 0
            if (s == 0) then
                x = 0
                do i = 1,m
                    k = basic(i)
                    if (k <= n) x(k) = max(0._dp,tab(i,n+1))
                end do
                ! Slacks cost zero in the original LP: their reduced
                ! costs recover an independent dual certificate.
                dual = 0
                do j = 1,n
                    k = nonbasic(j)-n
                    if (k > 0) dual(k) = tab(m+1,j)
                end do
                ok = maxval(matmul(a,x)-b) <= 2.e-10_dp .and. minval(dual) >= -2.e-10_dp
                if (maxval(objective-matmul(dual,a)) > 2.e-9_dp) ok = .false.
                if (abs(dot_product(dual,b)-dot_product(objective,x)) > 2.e-9_dp) ok = .false.
                return
            end if
            ! Harris' ratio test: prefer a large pivot if a step remains
            ! feasible to working tolerance. Small degenerate pivots on
            ! adjacent strike/calendar rows otherwise amplify roundoff.
            best = huge(0._dp)
            do i = 1,m
                if (tab(i,s) <= eps) cycle
                best = min(best,(max(0._dp,tab(i,n+1))+eps)/tab(i,s))
            end do
            r = 0
            largest = eps
            do i = 1,m
                pivot = tab(i,s)
                if (pivot <= largest) cycle
                step = max(0._dp,tab(i,n+1))/pivot
                if (step <= best) then
                    largest = pivot
                    r = i
                end if
            end do
            if (r == 0) return
            inv = 1/tab(r,s)
            tab(r,:) = tab(r,:)*inv
            do j = 1,n+1
                if (j == s) cycle
                entry = tab(r,j)
                tab(:r-1,j) = tab(:r-1,j)-entry*tab(:r-1,s)
                tab(r+1:,j) = tab(r+1:,j)-entry*tab(r+1:,s)
            end do
            tab(:,s) = -tab(:,s)*inv
            tab(r,s) = inv
            k = basic(r)
            basic(r) = nonbasic(s)
            nonbasic(s) = k
        end do
    end subroutine feasible_lp_max
end module qf_feasible_lp

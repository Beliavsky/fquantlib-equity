! Euclidean projection from a feasible seed, by a primal active set.
module qf_dense_projection
    use qf_equity, only: dp
    implicit none
    private
    real(dp), parameter :: tol = 128*epsilon(1._dp)
    public :: project_polytope
contains
    pure subroutine project_polytope(a,b,mid,seed,z,iterations,ok)
        ! Inequality normals are columns of a; a^T*z <= b.
        real(dp), intent(in) :: a(:,:),b(:),mid(:),seed(:)
        real(dp), intent(out) :: z(:)
        integer, intent(out) :: iterations
        logical, intent(out) :: ok
        real(dp), allocatable :: q(:,:),r(:,:),c(:),d(:),p(:),v(:),y(:)
        integer, allocatable :: active(:)
        logical, allocatable :: used(:)
        integer :: n,total,j,k,l,drop,hit,pass,reorth
        real(dp) :: s,alpha,step,length,denom

        n = size(mid)
        total = size(b)
        iterations = 0
        ok = .false.
        allocate(q(n,n),r(n,n),c(n),d(n),p(n),v(n),y(n),active(n),used(total))
        c = seed
        used = .false.
        k = 0
        do pass = 1,40*n+200
            ! Thin QR of transposed active constraint rows. Reorthogonalize
            ! to avoid solving normal equations for clustered strikes.
            r = 0
            do j = 1,k
                v = a(:,active(j))
                do reorth = 1,2
                    do l = 1,j-1
                        s = dot_product(q(:,l),v)
                        r(l,j) = r(l,j)+s
                        v = v-s*q(:,l)
                    end do
                end do
                length = sqrt(dot_product(v,v))
                if (length < 1.e-11_dp) return
                r(j,j) = length
                q(:,j) = v/length
            end do
            d = mid-c
            p = d
            do j = 1,k
                y(j) = dot_product(q(:,j),d)
                p = p-y(j)*q(:,j)
            end do
            if (maxval(abs(p)) <= 8*tol) then
                do j = k,1,-1
                    y(j) = (y(j)-dot_product(r(j,j+1:k),y(j+1:k)))/r(j,j)
                end do
                drop = 0
                if (k > 0) then
                    j = minloc(y(:k),dim=1)
                    if (y(j) < -8*tol) drop = j
                end if
                if (drop == 0) then
                    z = c
                    if (maxval(matmul(z,a)-b) > 32*tol) return
                    iterations = pass
                    ok = .true.
                    return
                end if
                used(active(drop)) = .false.
                active(drop:k-1) = active(drop+1:k)
                k = k-1
                cycle
            end if
            alpha = 1
            hit = 0
            do j = 1,total
                if (used(j)) cycle
                denom = dot_product(a(:,j),p)
                if (denom <= 8*tol) cycle
                step = max(0._dp,b(j)-dot_product(a(:,j),c))/denom
                if (step < alpha) then
                    alpha = step
                    hit = j
                end if
            end do
            c = c+alpha*p
            if (hit == 0) cycle
            if (k == n) return
            k = k+1
            active(k) = hit
            used(hit) = .true.
        end do
    end subroutine project_polytope
end module qf_dense_projection

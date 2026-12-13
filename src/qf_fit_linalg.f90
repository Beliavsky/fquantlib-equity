! Small dense least-squares helpers originally in qf_heston_calibration.
module qf_fit_linalg
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp
    implicit none
    private
    public :: solve,jacobian_rank
contains
    pure subroutine solve(a,b,ok)
        real(dp), intent(inout) :: a(:,:),b(:)
        logical, intent(out) :: ok
        real(dp) :: f,row(size(b)),bu
        integer :: i,j,k
        ok = .false.
        do i = 1,size(b)
            k = i-1+maxloc(abs(a(i:,i)),dim=1)
            if (abs(a(k,i)) <= tiny(1.0_dp)) return
            if (k /= i) then
                row = a(i,:)
                a(i,:) = a(k,:)
                a(k,:) = row
                bu = b(i)
                b(i) = b(k)
                b(k) = bu
            end if
            do j = i+1,size(b)
                f = a(j,i)/a(i,i)
                a(j,i+1:) = a(j,i+1:)-f*a(i,i+1:)
                b(j) = b(j)-f*b(i)
            end do
        end do
        do i = size(b),1,-1
            b(i) = (b(i)-dot_product(a(i,i+1:),b(i+1:)))/a(i,i)
        end do
        ok = all(ieee_is_finite(b))
    end subroutine solve

    pure integer function jacobian_rank(jac) result(rank)
        real(dp), intent(in) :: jac(:,:)
        real(dp) :: q(size(jac,1),size(jac,2)),norms(size(jac,2)),initial,nrm,col(size(jac,1))
        integer :: i,j,k
        q = jac
        initial = maxval(sum(q*q,dim=1))
        rank = 0
        if (initial == 0) return
        do i = 1,size(jac,2)
            norms = sum(q*q,dim=1)
            k = i-1+maxloc(norms(i:),dim=1)
            nrm = norms(k)
            if (nrm <= initial*1.0e-12_dp) return
            col = q(:,k)
            q(:,k) = q(:,i)
            q(:,i) = col/sqrt(nrm)
            do j = i+1,size(jac,2)
                q(:,j) = q(:,j)-q(:,i)*dot_product(q(:,i),q(:,j))
            end do
            rank = rank+1
        end do
    end function jacobian_rank
end module qf_fit_linalg

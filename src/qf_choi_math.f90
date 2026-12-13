! No-BLAS Jacobi and Hermite helpers shared by Choi-based pricers.
module qf_choi_math
    use qf_equity, only: dp
    implicit none
    private
    public :: symmetric_eigensystem, hermite
contains
    pure subroutine symmetric_eigensystem(a,e,u,ok)
        ! Small dense symmetric Jacobi diagonalization, no BLAS dependency.
        real(dp),intent(in) :: a(:,:)
        real(dp),intent(out) :: e(:),u(:,:)
        logical,intent(out) :: ok
        real(dp) :: b(size(e),size(e)),thr,tau,t,c,s,g,h,bi,bj
        integer :: n,p,q,j,isweep,i,k
        n=size(e)
        b=a
        u=0
        do i=1,n
            u(i,i)=1
        end do
        ok=.false.
        thr=20*epsilon(1._dp)*maxval(abs(a))
        do isweep=1,50
            do p=1,n-1
                do q=p+1,n
                    h=b(p,q)
                    if (abs(h)<=thr) cycle
                    bi=b(p,p)
                    bj=b(q,q)
                    tau=(bj-bi)/(2*h)
                    t=sign(1._dp,tau)/(abs(tau)+sqrt(1+tau*tau))
                    c=1/sqrt(1+t*t)
                    s=t*c
                    b(p,p)=bi-t*h
                    b(q,q)=bj+t*h
                    b(p,q)=0
                    b(q,p)=0
                    do j=1,n
                        if (j/=p.and.j/=q) then
                            g=b(j,p)
                            h=b(j,q)
                            b(j,p)=c*g-s*h
                            b(j,q)=s*g+c*h
                            b(p,j)=b(j,p)
                            b(q,j)=b(j,q)
                        end if
                        g=u(j,p)
                        h=u(j,q)
                        u(j,p)=c*g-s*h
                        u(j,q)=s*g+c*h
                    end do
                end do
            end do
            h=0
            do p=1,n-1
                h=max(h,maxval(abs(b(p,p+1:))))
            end do
            if (h<=thr) then
                ok=.true.
                exit
            end if
        end do
        do i=1,n
            e(i)=b(i,i)
        end do
        do i=1,n-1
            k=i-1+maxloc(e(i:),dim=1)
            if (k/=i) then
                g=e(i)
                e(i)=e(k)
                e(k)=g
                do j=1,n
                    g=u(j,i)
                    u(j,i)=u(j,k)
                    u(j,k)=g
                end do
            end if
        end do
    end subroutine

    pure subroutine hermite(n,x,w,ok)
        ! Golub-Welsch with the orthonormal probabilists' Hermite recurrence.
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n),w(n)
        logical, intent(out) :: ok
        real(dp) :: jmat(n,n),u(n,n)
        integer :: j
        jmat=0
        do j=1,n-1
            jmat(j,j+1)=sqrt(real(j,dp))
            jmat(j+1,j)=jmat(j,j+1)
        end do
        call symmetric_eigensystem(jmat,x,u,ok)
        w=u(1,:)**2
    end subroutine

end module qf_choi_math

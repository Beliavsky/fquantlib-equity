! Stable lower/upper incomplete gamma ratios, factored out of qf_cev.
module qf_gamma_probability
    use qf_equity, only: dp
    implicit none
    private
    real(dp), parameter :: log_sqrt_2pi=.91893853320467274178_dp
    public :: gamma_pair
contains
    pure elemental real(dp) function gamma_log_kernel(a,x) result(g)
        ! log(x**a * exp(-x) / Gamma(a)); avoid cancellation near x=a.
        real(dp), intent(in) :: a,x
        real(dp) :: z,w,h,term
        integer :: j
        if (a<32) then
            g=a*log(x)-x-log_gamma(a)
        else
            z=(x-a)/a
            if (abs(z)<.125_dp) then
                term=-z*z/2
                h=term
                do j=3,24
                    term=term*(-z)*(j-1)/j
                    h=h+term
                end do
            else
                h=log(x)-log(a)-z
            end if
            w=1/a
            g=a*h+.5_dp*log(a)-log_sqrt_2pi-w*(1._dp/12-w*w*(1._dp/360-w*w*(1._dp/1260-w*w/1680)))
        end if
    end function gamma_log_kernel

    pure subroutine gamma_pair(a,x,p,q,u)
        ! Incomplete gamma lower/upper ratios via series and a continued fraction.
        ! u is the step in the shape recurrence, x**a * exp(-x) / Gamma(a+1).
        real(dp), intent(in) :: a,x
        real(dp), intent(out) :: p,q
        real(dp), intent(out), optional :: u
        real(dp), parameter :: tol=4*epsilon(1._dp), small=1.e-100_dp
        real(dp) :: g,y,s,b,c,d,an,delta
        integer :: j
        p=0
        q=1
        if (present(u)) u=0
        if (x<=0) return
        g=exp(gamma_log_kernel(a,x))
        if (present(u)) u=g/a
        if (g==0) then
            p=merge(1._dp,0._dp,x>a)
            q=1-p
            return
        end if
        if (x<a+1) then
            y=1/a
            s=y
            do j=1,100000
                y=y*x/(a+j)
                s=s+y
                if (abs(y)<=tol*s) exit
            end do
            p=min(1._dp,max(0._dp,g*s))
            q=1-p
        else
            b=x+1-a
            c=1/small
            d=1/b
            s=d
            do j=1,100000
                an=real(j,dp)*(a-j)
                b=b+2
                d=b+an*d
                c=b+an/c
                if (abs(d)<small) d=sign(small,d)
                if (abs(c)<small) c=sign(small,c)
                d=1/d
                delta=c*d
                s=s*delta
                if (abs(delta-1)<=tol) exit
            end do
            q=min(1._dp,max(0._dp,g*s))
            p=1-q
        end if
    end subroutine gamma_pair

end module qf_gamma_probability

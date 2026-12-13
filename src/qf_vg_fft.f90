! Carr-Madan FFT adapted from QuantLib v1.44 fftengine.cpp and fftvariancegammaengine.cpp.
! Copyright (C) 2010 Adrian O' Neill. See licenses/quantlib-variance-gamma.txt.
module qf_vg_fft
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_discount_strip
    implicit none
    private
    real(dp), parameter :: pi=acos(-1._dp),alpha=1.25_dp,p=1+alpha
    integer, parameter, public :: vg_fft_used=0,vg_fft_degenerate=1,vg_fft_moment=2, &
        vg_fft_grid_error=3,vg_fft_bad_input=4
    type, public :: vg_fft_info
        integer :: route=vg_fft_bad_input,transforms=0
    end type
    public :: variance_gamma_fft_strip,variance_gamma_fft_discount_strip,variance_gamma_fft_grid
contains
    pure subroutine variance_gamma_fft_strip(side,s,k,t,r,q,model,out,info,price_tol)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(vg_parameters), intent(in) :: model
        type(vg_result), intent(out) :: out(size(k))
        type(vg_fft_info), intent(out) :: info
        real(dp), optional, intent(in) :: price_tol
        call invalid(out,info)
        if (.not. all(ieee_is_finite([t,r,q]))) return
        if (t<0 .or. t>30 .or. max(abs(r),abs(q))>1) return
        call variance_gamma_fft_discount_strip(side,s,k,t,exp(-r*t),exp(-q*t),model,out,info,price_tol)
    end subroutine

    pure subroutine variance_gamma_fft_discount_strip(side,s,k,t,df,qdf,model,out,info,price_tol)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,df,qdf
        type(vg_parameters), intent(in) :: model
        type(vg_result), intent(out) :: out(size(k))
        type(vg_fft_info), intent(out) :: info
        real(dp), optional, intent(in) :: price_tol
        real(dp) :: tol,qtol,base(size(k)),wide(size(k)),fine(size(k)),err(size(k)),d1,da,f
        real(dp) :: parity,low,hi,eps
        logical :: valid(size(k)),ok
        integer :: j
        call invalid(out,info)
        tol=.001_dp
        if (present(price_tol)) tol=price_tol
        if (.not. ieee_is_finite(tol)) return
        if (tol<=0 .or. tol>1.e100_dp) return
        call market(side,s,k,t,df,qdf,model,f,d1,da,valid,ok)
        if (.not. ok) return
        qtol=max(1.e-13_dp,min(1.e-5_dp,.25_dp*tol/(df*max(f,maxval(k,mask=valid)))))
        if (t==0 .or. min(model%sigma,model%nu)==0 .or. model%nu<t*1.e-8_dp) then
            info%route=vg_fft_degenerate
        else if (da<=1.e-6_dp) then
            info%route=vg_fft_moment
        else
            info%route=vg_fft_grid_error
            ! First widen the log-strike span at fixed frequency cutoff, then
            ! double the cutoff without changing the wider span.
            if (maxval(abs(log(f/merge(k,f,valid))),mask=valid)<7.9_dp .and. t>=model%nu*1.e-6_dp) then
                call grid(s,k,valid,t,qdf,model,f,d1,da,.004_dp,4096,base)
                call grid(s,k,valid,t,qdf,model,f,d1,da,.004_dp,8192,wide)
                call grid(s,k,valid,t,qdf,model,f,d1,da,.002_dp,16384,fine)
                info%transforms=3
                err=2*(abs(wide-base)+abs(fine-wide))
                if (all(ieee_is_finite(fine)) .and. all(ieee_is_finite(err))) then
                    if (maxval(err,mask=valid)<=tol) then
                        info%route=vg_fft_used
                        do j=1,size(k)
                            if (.not. valid(j)) cycle
                            parity=df*(f-k(j))
                            low=max(0._dp,parity)
                            hi=s*qdf
                            eps=64*epsilon(1._dp)*max(df*k(j),hi)
                            if (fine(j)<low-eps .or. fine(j)>hi+eps .or. err(j)+eps>tol) then
                                info%route=vg_fft_grid_error
                                exit
                            end if
                            ! Remove only roundoff-sized violations, never material FFT errors.
                            if (side(j)==qf_call) then
                                out(j)=vg_result(max(low,min(hi,fine(j))),err(j)+eps,qf_ok,0)
                            else
                                out(j)=vg_result(max(0._dp,df*(k(j)-f),min(df*k(j),fine(j)-parity)),err(j)+eps,qf_ok,0)
                            end if
                        end do
                        if (info%route==vg_fft_used) return
                    end if
                end if
            end if
        end if
        out=variance_gamma_discount_strip(side,s,k,t,df,qdf,model,qtol)
        do j=1,size(k)
            if (out(j)%status/=qf_ok) cycle
            if (out(j)%estimated_error>tol) out(j)%status=qf_no_convergence
        end do
    end subroutine

    ! Fixed grid for comparison/research. No refinement, fallback, or bounds repair.
    ! A successful status means the transform ran, not that the price is accurate.
    pure subroutine variance_gamma_fft_grid(side,s,k,t,df,qdf,model,spacing,n,out)
        integer, intent(in) :: side(:),n
        real(dp), intent(in) :: s,k(:),t,df,qdf,spacing
        type(vg_parameters), intent(in) :: model
        type(vg_result), intent(out) :: out(size(k))
        real(dp) :: f,d1,da,b,values(size(k)),nan
        logical :: valid(size(k)),ok
        integer :: j
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=vg_result(nan,nan,qf_invalid,0)
        call market(side,s,k,t,df,qdf,model,f,d1,da,valid,ok)
        if (.not. ok) return
        if (.not. ieee_is_finite(spacing)) return
        if (spacing<1.e-5_dp .or. spacing>.2_dp .or. n<32 .or. n>262144) return
        if (iand(n,n-1)/=0) return
        b=n*spacing/2
        if (b>80 .or. t<model%nu*1.e-6_dp .or. t<=0 .or. min(model%sigma,model%nu)<=0) return
        if (da<=1.e-6_dp .or. model%nu<t*1.e-8_dp) return
        do j=1,size(k)
            if (.not. valid(j)) cycle
            valid(j)=abs(log(k(j)/f))<b-spacing
        end do
        if (.not. any(valid)) return
        call grid(s,k,valid,t,qdf,model,f,d1,da,spacing,n,values)
        do j=1,size(k)
            if (.not. valid(j)) cycle
            out(j)%status=qf_no_convergence
            if (.not. ieee_is_finite(values(j))) cycle
            if (side(j)==qf_put) values(j)=values(j)-df*(f-k(j))
            out(j)=vg_result(values(j),nan,qf_ok,0)
        end do
    end subroutine

    pure subroutine invalid(out,info)
        type(vg_result), intent(out) :: out(:)
        type(vg_fft_info), intent(out) :: info
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=vg_result(nan,nan,qf_invalid,0)
        info=vg_fft_info()
    end subroutine

    pure subroutine market(side,s,k,t,df,qdf,m,f,d1,da,valid,ok)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,df,qdf
        type(vg_parameters), intent(in) :: m
        real(dp), intent(out) :: f,d1,da
        logical, intent(out) :: valid(:),ok
        integer :: j
        ok=.false.
        valid=.false.
        if (size(side)/=size(k) .or. size(k)==0 .or. size(k)>4096) return
        if (.not. all(ieee_is_finite([s,t,df,qdf,m%sigma,m%nu,m%theta]))) return
        if (s<1.e-60_dp .or. s>1.e60_dp .or. t<0 .or. t>30 .or. min(df,qdf)<=0) return
        if (t==0 .and. (df/=1 .or. qdf/=1)) return
        if (max(abs(log(df)),abs(log(qdf)))>t+32*epsilon(1._dp)) return
        if (min(m%sigma,m%nu)<0 .or. m%sigma>4 .or. m%nu>10 .or. abs(m%theta)>8) return
        d1=1-m%nu*(m%theta+.5_dp*m%sigma**2)
        if (d1<=0) return
        da=1-m%nu*p*(m%theta+.5_dp*p*m%sigma**2)
        f=s*(qdf/df)
        do j=1,size(k)
            if (side(j)/=qf_call .and. side(j)/=qf_put) cycle
            if (.not. ieee_is_finite(k(j))) cycle
            if (k(j)<1.e-60_dp .or. k(j)>1.e60_dp) cycle
            valid(j)=abs(log(f/k(j)))<=12
        end do
        ok=any(valid)
    end subroutine

    pure subroutine grid(s,k,valid,t,qdf,m,f,d1,da,spacing,n,values)
        real(dp), intent(in) :: s,k(:),t,qdf,f,d1,da,spacing
        type(vg_parameters), intent(in) :: m
        logical, intent(in) :: valid(:)
        integer, intent(in) :: n
        real(dp), intent(out) :: values(:)
        complex(dp), allocatable :: z(:)
        complex(dp) :: den
        real(dp) :: shape,b,eta,v,sw,loga,prem,logmom,l0,l1,x,w,c0,c1,delta_re,im,lr
        integer :: j,i
        values=0
        shape=t/m%nu
        ! Normalize by the forward. Compute the real part of the complex log
        ! relative to its u=0 value, so the exponent magnitude is bounded.
        loga=log1p(-m%nu*p*(m%theta+.5_dp*p*m%sigma**2))
        logmom=shape*(p*log1p(-m%nu*(m%theta+.5_dp*m%sigma**2))-loga)
        if (.not. ieee_is_finite(logmom) .or. logmom>80 .or. d1<=0) then
            where (valid) values=ieee_value(0._dp,ieee_quiet_nan)
            return
        end if
        allocate(z(0:n-1))
        b=n*spacing/2
        eta=2*pi/(n*spacing)
        prem=shape*log1p(-m%nu*(m%theta+.5_dp*m%sigma**2))
        do i=0,n-1
            v=i*eta
            sw=eta*merge(4,2,mod(i,2)==1)/3
            if (i==0) sw=eta/3
            delta_re=.5_dp*m%nu*(m%sigma*v)**2/da
            im=-m%nu*(m%theta+p*m%sigma**2)*v/da
            lr=.5_dp*log1p(delta_re*(2+delta_re)+im*im)
            den=cmplx(alpha*p-v*v,(2*alpha+1)*v,dp)
            ! The QuantLib phase exp(i*b*v) is exactly (-1)**i.
            z(i)=merge(sw,-sw,mod(i,2)==0)*exp(cmplx(logmom-shape*lr, &
                v*prem-shape*atan2(im,1+delta_re),dp))/den
        end do
        call fft(z)
        do j=1,size(k)
            if (.not. valid(j)) cycle
            x=log(k(j)/f)
            i=floor((x+b)/spacing)
            l0=-b+i*spacing
            l1=l0+spacing
            w=expm1(x-l0)/expm1(spacing) ! Linear in strike, not in log-strike.
            c0=exp(-alpha*l0)*real(z(i),dp)
            c1=exp(-alpha*l1)*real(z(i+1),dp)
            values(j)=s*qdf*((1-w)*c0+w*c1)/pi
        end do
    end subroutine

    pure elemental real(dp) function log1p(x) result(y)
        real(dp), intent(in) :: x
        if (abs(x)<1.e-4_dp) then
            y=x*(1-x*(.5_dp-x*(1._dp/3-x*.25_dp)))
        else
            y=log(1+x)
        end if
    end function

    pure elemental real(dp) function expm1(x) result(y)
        real(dp), intent(in) :: x
        if (abs(x)<1.e-4_dp) then
            y=x*(1+x*(.5_dp+x*(1._dp/6+x/24)))
        else
            y=exp(x)-1
        end if
    end function

    pure subroutine fft(z)
        complex(dp), intent(inout) :: z(0:)
        complex(dp), allocatable :: root(:)
        complex(dp) :: a,b
        integer :: n,i,j,k,m,h,bit,stride
        real(dp) :: angle
        n=size(z)
        allocate(root(0:n/2-1))
        do i=0,n/2-1
            angle=-2*pi*i/n
            root(i)=cmplx(cos(angle),sin(angle),dp)
        end do
        j=0
        do i=1,n-1
            bit=n/2
            do while (iand(j,bit)/=0)
                j=ieor(j,bit)
                bit=bit/2
            end do
            j=ieor(j,bit)
            if (i>=j) cycle
            a=z(i)
            z(i)=z(j)
            z(j)=a
        end do
        m=2
        do while (m<=n)
            h=m/2
            stride=n/m
            do i=0,n-1,m
                do k=0,h-1
                    a=z(i+k)
                    b=root(k*stride)*z(i+k+h)
                    z(i+k)=a+b
                    z(i+k+h)=a-b
                end do
            end do
            m=m*2
        end do
    end subroutine
end module qf_vg_fft

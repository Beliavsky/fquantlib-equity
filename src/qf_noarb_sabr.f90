! Density and atom parametrization adapted from QuantLib 1.44 (Peter Caspers).
! See licenses/quantlib-noarb-sabr.txt. Normalized quadrature is native.
module qf_noarb_sabr
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,iv_result,bsm_implied_vol
    use qf_sabr, only: sabr_parameters
    use qf_gamma_probability, only: gamma_pair
    implicit none
    private
    integer, parameter :: count=1209600
    integer(int64), parameter :: checksum=647857029164_int64
    real(dp), parameter :: log_max=36._dp,pi=acos(-1._dp)
    real(dp), parameter :: sg(*)=[1._dp,.8_dp,.7_dp,.6_dp,.5_dp,.45_dp,.4_dp,.35_dp,.3_dp,.27_dp,.24_dp, &
                                 .21_dp,.18_dp,.15_dp,.125_dp,.1_dp,.075_dp,.05_dp]
    real(dp), parameter :: rg(*)=[.75_dp,.50_dp,.25_dp,0._dp,-.25_dp,-.50_dp,-.75_dp]
    real(dp), parameter :: bg(*)=[.01_dp,.1_dp,.2_dp,.3_dp,.4_dp,.5_dp,.6_dp,.7_dp,.8_dp,.9_dp,1._dp]
    real(dp), parameter :: x8(*)=[.1834346424956498_dp,.5255324099163290_dp,.7966664774136267_dp,.9602898564975362_dp]
    real(dp), parameter :: w8(*)=[.3626837833783620_dp,.3137066458778873_dp,.2223810344533745_dp,.1012285362903767_dp]
    real(dp), parameter :: x16(*)=[.09501250983763744_dp,.2816035507792589_dp,.4580167776572274_dp,.6178762444026438_dp, &
                                    .7554044083550030_dp,.8656312023878318_dp,.9445750230732326_dp,.9894009349916499_dp]
    real(dp), parameter :: w16(*)=[.1894506104550685_dp,.1826034150449236_dp,.1691565193950025_dp,.1495959888165767_dp, &
                                    .1246289712555339_dp,.0951585116824928_dp,.0622535239386479_dp,.0271524594117541_dp]
    type, public :: noarb_sabr_table
        private
        integer, allocatable :: n(:)
    end type
    type :: shape_data
        real(dp) :: t,beta,nu,rho,gamma,zf0,scale,rho_base,sqrt_r,k1,alpha,center,width,min_log,max_log
    end type
    type, public :: noarb_sabr_smile
        private
        type(shape_data) :: s
        real(dp) :: forward,atom,norm,mean_ratio,min_log,max_log
        integer :: status=qf_invalid
    end type
    type, public :: noarb_sabr_info
        real(dp) :: absorption,internal_forward,numerical_forward,lower_support,upper_support
        integer :: status
    end type
    type, public :: noarb_sabr_quote
        real(dp) :: price,digital,density,implied_vol
        integer :: status,iv_status
    end type
    public :: load_noarb_sabr_table,make_noarb_sabr_smile,noarb_sabr_diagnostics,noarb_sabr_price
contains
    subroutine load_noarb_sabr_table(path,table,status)
        character(*), intent(in) :: path
        type(noarb_sabr_table), intent(out) :: table
        integer,intent(out) :: status
        integer :: u,ios,n
        integer(int64) :: sum_check,total
        character(24) :: magic
        status=qf_invalid
        open(newunit=u,file=path,status='old',action='read',iostat=ios)
        if (ios/=0) return
        read(u,*,iostat=ios) magic,n,sum_check
        if (ios/=0) then
            close(u)
            return
        end if
        if (magic/='QF_SABR_D0_V1'.or.n/=count.or.sum_check/=checksum) then
            close(u)
            return
        end if
        allocate(table%n(count))
        table%n=-1
        read(u,*,iostat=ios) table%n
        close(u)
        if (ios/=0) then
            deallocate(table%n)
            return
        end if
        total=sum(int(table%n,int64))
        if (total/=checksum.or.minval(table%n)<0.or.maxval(table%n)>2500000) then
            deallocate(table%n)
            return
        end if
        status=qf_ok
    end subroutine

    pure integer function cell(grid,x,ascending) result(i)
        real(dp), intent(in) :: grid(:),x
        logical, intent(in) :: ascending
        i=1
        do while(i<size(grid)-1)
            if (ascending) then
                if (x<grid(i+1)) exit
            else
                if (x>grid(i+1)) exit
            end if
            i=i+1
        end do
    end function

    pure real(dp) function absorption(table,t,s,p) result(atom)
        type(noarb_sabr_table),intent(in) :: table
        real(dp),intent(in) :: t,s
        type(sabr_parameters),intent(in) :: p
        real(dp) :: w(5),tq,nq,phi,y,p0,dummy,g
        integer :: ids(5),e(5),i,j,n,tidx,vidx,bidx,index
        tq=max(.25_dp,t)
        nq=p%nu*10
        ids(1)=min(119,int(tq*4))
        ids(2)=cell(sg,s,.false.)
        ids(3)=cell(rg,p%rho,.false.)
        ids(4)=min(7,int(nq))
        ids(5)=cell(bg,p%beta,.true.)
        w=[tq*4-ids(1),(s-sg(ids(2)))/(sg(ids(2)+1)-sg(ids(2))), &
           (p%rho-rg(ids(3)))/(rg(ids(3)+1)-rg(ids(3))),nq-ids(4), &
           (p%beta-bg(ids(5)))/(bg(ids(5)+1)-bg(ids(5)))]
        g=.5_dp/(1-p%beta)
        phi=0
        do n=0,31
            do j=1,5
                e(j)=merge(1,0,btest(n,j-1))
            end do
            tidx=ids(1)+e(1)
            vidx=ids(4)+e(4)
            bidx=ids(5)+e(5)
            if (vidx==0) then
                y=.5_dp/(s*(1-p%beta))**2/t
            else if (bidx==size(bg)) then
                y=gamma_upper_inv(g,1.e-5_dp)
            else
                i=ids(2)+e(2)-1
                j=ids(3)+e(3)-1
                index=tidx+120*(i+18*(j+7*(vidx-1+8*(bidx-1))))
                p0=table%n(index)/2500000._dp
                y=gamma_upper_inv(g,p0)
            end if
            phi=phi+y*product(merge(w,1-w,e==1))
        end do
        call gamma_pair(g,max(0._dp,phi),dummy,atom)
    end function

    pure real(dp) function gamma_upper_inv(g,q) result(x)
        real(dp),intent(in) :: g,q
        real(dp) :: lo,hi,v,p
        integer :: i
        if (q<1.e-14_dp) then
            x=124.587_dp
            return
        end if
        if (q>=1) then
            x=0
            return
        end if
        lo=0
        hi=512
        do i=1,59
            x=(lo+hi)/2
            call gamma_pair(g,x,p,v)
            if (v>q) then
                lo=x
            else
                hi=x
            end if
        end do
        x=(lo+hi)/2
    end function

    pure function make_noarb_sabr_smile(table,forward,t,p) result(out)
        type(noarb_sabr_table),intent(in) :: table
        real(dp),intent(in) :: forward,t
        type(sabr_parameters),intent(in) :: p
        type(noarb_sabr_smile) :: out
        type(shape_data) :: sh
        real(dp) :: sigma,lo,hi,x,err,elo,ehi,norm
        integer :: i
        logical :: ok
        if (.not.allocated(table%n)) return
        if (.not.all(ieee_is_finite([forward,t,p%alpha,p%beta,p%nu,p%rho]))) return
        if (forward<1.e-30_dp.or.forward>1.e30_dp.or.t<1.e-5_dp.or.t>30.or.p%alpha<=0) return
        if (p%beta<.01_dp.or.p%beta>.99_dp.or.abs(p%rho)>.99_dp.or.p%nu<.01_dp.or.p%nu>.8_dp) return
        if (p%alpha>1.e40_dp) return
        sigma=p%alpha*forward**(p%beta-1)
        if (sigma<.05_dp-8*epsilon(1._dp).or.sigma>1+8*epsilon(1._dp)) return
        sigma=max(.05_dp,min(1._dp,sigma))
        out%status=qf_no_convergence
        out%forward=forward
        out%atom=absorption(table,t,sigma,p)
        if (out%atom>=1) return
        sh%t=t
        sh%beta=p%beta
        sh%nu=p%nu
        sh%rho=p%rho
        sh%gamma=.5_dp/(1-p%beta)
        sh%alpha=sigma
        sh%scale=1/(sigma*(1-p%beta))
        sh%rho_base=atanh(p%rho)
        sh%sqrt_r=sqrt((1-p%rho)*(1+p%rho))
        call set_center(sh,0._dp)
        call core_domain(sh,forward,ok)
        if (.not.ok) return
        call trial(sh,out%atom,err,norm,ok)
        if (.not.ok) return
        lo=0
        hi=0
        elo=err
        ehi=err
        if (abs(err)>8.e-13_dp) then
            do i=1,10
                if (elo>0) then
                    lo=lo-.125_dp*2**(i-1)
                    if (lo< -8) return
                    call set_center(sh,lo)
                    call trial(sh,out%atom,elo,norm,ok)
                else if (ehi<0) then
                    hi=hi+.125_dp*2**(i-1)
                    if (hi>8) return
                    call set_center(sh,hi)
                    call trial(sh,out%atom,ehi,norm,ok)
                else
                    exit
                end if
                if (.not.ok) return
            end do
            if (elo>0.or.ehi<0) return
            do i=1,64
                x=(lo+hi)/2
                if (mod(i,4)/=0.and.ehi-elo>tiny(1._dp)) &
                    x=max(lo+.08_dp*(hi-lo),min(hi-.08_dp*(hi-lo),(lo*ehi-hi*elo)/(ehi-elo)))
                call set_center(sh,x)
                call trial(sh,out%atom,err,norm,ok)
                if (.not.ok) return
                if (abs(err)<=8.e-13_dp) exit
                if (err<0) then
                    lo=x
                    elo=err
                else
                    hi=x
                    ehi=err
                end if
            end do
            if (abs(err)>1.e-10_dp) return
        end if
        out%s=sh
        out%norm=norm
        out%mean_ratio=1+err
        out%min_log=sh%min_log
        out%max_log=sh%max_log
        out%status=qf_ok
    end function

    pure elemental subroutine set_center(s,y)
        type(shape_data),intent(inout) :: s
        real(dp),intent(in) :: y
        s%center=y
        s%zf0=s%scale*exp((1-s%beta)*y)
        s%width=max(1.e-5_dp,.5_dp*s%alpha*exp((s%beta-1)*y)*sqrt(s%t))
        s%k1=.125_dp*s%nu**2*(2-3*s%rho**2)-.25_dp*s%rho*s%nu*s%beta/((1-s%beta)*s%zf0)
    end subroutine

    pure subroutine core_domain(s,forward,ok)
        type(shape_data),intent(inout) :: s
        real(dp),intent(in) :: forward
        logical,intent(out) :: ok
        real(dp), parameter :: step=log(2._dp)
        real(dp) :: cut,floor
        integer :: i
        ! Follow the published table-based model's near-forward integration
        ! region. For extreme parameters the asymptotic density can grow
        ! again outside this region, especially very close to zero.
        s%min_log=0
        s%max_log=0
        ok=.false.
        do i=1,52
            cut=log(max(1.e-100_dp,1.e-7_dp/max(1._dp,forward*(exp(s%max_log)-1))))
            if (log_mass_density(s%max_log,s)-s%max_log-log(forward)<=cut) exit
            s%max_log=s%max_log+step
        end do
        if (i>52.or.s%max_log>log_max) return
        floor=min(-1.e-10_dp,log(1.e-6_dp/forward))
        do i=1,115
            cut=log(max(1.e-100_dp,1.e-7_dp/max(1._dp,forward*(exp(s%max_log)-exp(s%min_log)))))
            if (log_mass_density(s%min_log,s)-s%min_log-log(forward)<=cut) exit
            if (s%min_log<=floor) exit
            s%min_log=max(floor,s%min_log-step)
        end do
        if (i>115.or.s%max_log<=s%min_log.or.s%min_log>0.or.s%max_log<0) return
        ok=.true.
    end subroutine

    pure subroutine trial(s,atom,err,norm,ok)
        type(shape_data),intent(in) :: s
        real(dp),intent(in) :: atom
        real(dp),intent(out) :: err,norm
        logical,intent(out) :: ok
        real(dp) :: v(3)
        call integrate(s,s%min_log,s%max_log,0._dp,0,v,ok)
        norm=v(1)
        err=0
        if (.not.ok.or.norm<tiny(1._dp)) then
            ok=.false.
            return
        end if
        err=(1-atom)*(v(2)/norm)-1
        ok=ieee_is_finite(err)
    end subroutine

    pure elemental real(dp) function weighted_log_i(g,x) result(logi)
        real(dp),intent(in) :: g,x
        real(dp) :: ratio,mu,sumv,v,xt,logterm
        integer :: i,m,j
        if (x>max(80._dp,.75_dp*g*g)) then
            mu=4*g*g
            sumv=1
            v=1
            do i=1,26
                v=-v*(mu-real(2*i-1,dp)**2)/(8*x*i)
                sumv=sumv+v
                if (abs(v)<2.e-16_dp*abs(sumv)) exit
            end do
            logi=log(sumv)-.5_dp*log(2*pi*x)
        else
            xt=x*x/4
            m=int(2*xt/(sqrt(g*g+x*x)+g))
            logterm=(2*m+g)*log(x/2)-x-log_gamma(m+1._dp)-log_gamma(m+g+1)
            v=1
            sumv=1
            do j=m,1,-1
                ratio=j*(j+g)/xt
                v=v*ratio
                sumv=sumv+v
                if (v<2.e-16_dp*sumv) exit
            end do
            v=1
            do j=m+1,m+10000
                v=v*xt/(j*(j+g))
                sumv=sumv+v
                if (v<2.e-16_dp*sumv) exit
            end do
            logi=logterm+log(sumv)
        end if
    end function

    pure elemental real(dp) function log_mass_density(y,s) result(f)
        real(dp),intent(in) :: y
        type(shape_data),intent(in) :: s
        real(dp) :: zf,z,jz,jf,x,h,gap,barg
        zf=s%scale*exp((1-s%beta)*y)
        z=s%nu*(s%zf0-zf)
        jz=sqrt((z-s%rho)**2+s%sqrt_r**2)
        jf=(s%nu*zf+s%rho)**2+s%sqrt_r**2
        x=(asinh((z-s%rho)/s%sqrt_r)+s%rho_base)/s%nu
        gap=(1-s%beta)*(y-s%center)
        h=.5_dp*s%beta*s%rho/((1-s%beta)*jf)* &
            (s%nu*zf*(gap+log(jz))+(1+s%rho*s%nu*zf)/s%sqrt_r* &
             (atan((z-s%rho)/s%sqrt_r)+atan(s%rho/s%sqrt_r)))
        barg=s%zf0*zf/s%t
        ! f = log(p(exp(y))*exp(y)), the log-coordinate integration density.
        f=-1.5_dp*log(jz)-log(s%alpha*s%t)+(1-s%beta)*y+log(zf)-s%gamma*gap &
            -.5_dp*x*x/s%t+h+s%k1*s%t+weighted_log_i(s%gamma,barg)
    end function

    pure subroutine integrate(s,a,b,k,side,val,ok)
        type(shape_data),intent(in) :: s
        real(dp),intent(in) :: a,b,k
        integer,intent(in) :: side
        real(dp),intent(out) :: val(3)
        logical,intent(out) :: ok
        real(dp) :: y,z,w,v(3)
        integer :: signum
        logical :: pass
        val=0
        ok=.true.
        if (b<=a) return
        do signum=-1,1,2
            if (signum<0) then
                y=min(b,s%center)
                z=a
                if (y<=z) cycle
            else
                y=max(a,s%center)
                z=b
                if (y>=z) cycle
            end if
            w=max(s%width,min(1._dp,abs(y-s%center)*.25_dp))
            do
                if (signum<0) then
                    call adapt(s,max(z,y-w),y,k,side,0,v,pass)
                    y=max(z,y-w)
                else
                    call adapt(s,y,min(z,y+w),k,side,0,v,pass)
                    y=min(z,y+w)
                end if
                val=val+v
                if (.not.pass) then
                    ok=.false.
                    return
                end if
                if (y==z) exit
                if (signum<0.and.y<s%center-6) then
                    w=min(min(32._dp,.5_dp/(1-s%beta)),w*1.5_dp)
                else
                    w=min(1._dp,w*1.5_dp)
                end if
            end do
        end do
    end subroutine

    recursive pure subroutine adapt(s,a,b,k,side,level,val,ok)
        type(shape_data),intent(in) :: s
        real(dp),intent(in) :: a,b,k
        integer,intent(in) :: side,level
        real(dp),intent(out) :: val(3)
        logical,intent(out) :: ok
        real(dp) :: other(3),v2(3),m
        logical :: second_ok
        call quad(s,a,b,k,side,x8,w8,other)
        call quad(s,a,b,k,side,x16,w16,val)
        ok=all(ieee_is_finite(val)).and.all(ieee_is_finite(other))
        if (.not.ok) return
        if (maxval(abs(val-other)/(1+abs(val)))<3.e-13_dp) return
        if (level>=13) then
            ok=.false.
            return
        end if
        m=(a+b)/2
        call adapt(s,a,m,k,side,level+1,val,ok)
        if (.not.ok) return
        call adapt(s,m,b,k,side,level+1,v2,second_ok)
        ok=second_ok
        val=val+v2
    end subroutine

    pure subroutine quad(s,a,b,k,side,x,w,v)
        type(shape_data),intent(in) :: s
        real(dp),intent(in) :: a,b,k,x(:),w(:)
        integer,intent(in) :: side
        real(dp),intent(out) :: v(3)
        real(dp) :: y,h,m,r,logf,p
        integer :: i,j
        m=(a+b)/2
        h=(b-a)/2
        v=0
        do i=1,size(x)
            do j=-1,1,2
                y=m+j*h*x(i)
                r=exp(y)
                logf=log_mass_density(y,s)
                if (logf>600) then
                    v=ieee_value(0._dp,ieee_quiet_nan)
                    return
                end if
                p=w(i)*exp(logf)
                v=v+p*[1._dp,r,max(0._dp,side*(r-k))]
            end do
        end do
        v=h*v
    end subroutine

    pure elemental function noarb_sabr_diagnostics(smile) result(out)
        type(noarb_sabr_smile),intent(in) :: smile
        type(noarb_sabr_info) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=noarb_sabr_info(nan,nan,nan,nan,nan,smile%status)
        if (smile%status/=qf_ok) return
        out=noarb_sabr_info(smile%atom,smile%forward*exp(smile%s%center),smile%forward*smile%mean_ratio, &
            exp(smile%min_log),exp(smile%max_log),qf_ok)
    end function

    pure elemental function noarb_sabr_price(smile,side,strike,discount,with_iv) result(out)
        type(noarb_sabr_smile),intent(in) :: smile
        integer,intent(in) :: side
        real(dp),intent(in) :: strike,discount
        logical,optional,intent(in) :: with_iv
        type(noarb_sabr_quote) :: out
        type(iv_result) :: iv
        real(dp) :: nan,k,y,v(3),otm,call_probability,fac,f
        integer :: otm_side
        logical :: ok,need_iv
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=noarb_sabr_quote(nan,nan,nan,nan,qf_invalid,qf_invalid)
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([strike,discount]))) return
        if (strike<0.or.discount<1.e-30_dp.or.discount>1.e30_dp) return
        if (smile%status/=qf_ok) then
            out%status=smile%status
            return
        end if
        f=smile%forward
        if (strike==0) then
            out%status=qf_ok
            out%price=merge(discount*f,0._dp,side==qf_call)
            ! Right-limit strike convention: put digital includes the mass at zero.
            out%digital=discount*merge(1-smile%atom,smile%atom,side==qf_call)
            out%density=0
            return
        end if
        k=strike/f
        if (k<1.e-12_dp.or.k>1.e8_dp) return
        y=log(k)
        otm_side=merge(qf_put,qf_call,k<=1)
        fac=(1-smile%atom)/smile%norm
        if (otm_side==qf_put) then
            call integrate(smile%s,smile%min_log,min(y,smile%max_log),k,otm_side,v,ok)
            call_probability=1-(smile%atom+fac*v(1))
            otm=smile%atom*k+fac*v(3)
        else
            call integrate(smile%s,max(y,smile%min_log),smile%max_log,k,otm_side,v,ok)
            otm=fac*v(3)
            call_probability=fac*v(1)
        end if
        if (.not.ok) then
            out%status=qf_no_convergence
            return
        end if
        call_probability=min(1._dp,max(0._dp,call_probability))
        out%status=qf_ok
        out%price=(discount*f)*(otm+max(side*(1-k),0._dp))
        out%digital=discount*merge(call_probability,1-call_probability,side==qf_call)
        out%density=0
        if (y>=smile%min_log.and.y<=smile%max_log) out%density=(discount/f)*fac*exp(log_mass_density(y,smile%s)-y)
        need_iv=.true.
        if (present(with_iv)) need_iv=with_iv
        if (.not.need_iv) return
        ! Invert the OTM quote, independently of the reported side.
        iv=bsm_implied_vol(otm_side,1._dp,k,smile%s%t,0._dp,0._dp,otm)
        out%iv_status=iv%status
        if (iv%status==qf_ok) out%implied_vol=iv%vol
    end function
end module

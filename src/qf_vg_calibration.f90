! qf-equity extension: weighted least squares on European VG quotes.
module qf_vg_calibration
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_ill_conditioned,qf_call,qf_put
    use qf_fit_linalg, only: solve,jacobian_rank
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_discount_strip
    implicit none
    private
    type, public :: vg_price_slice
        real(dp) :: spot=0,maturity=0,rate_df=1,yield_df=1
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:),price(:),weight(:)
    end type vg_price_slice
    type, public :: vg_fit_result
        type(vg_parameters) :: model,dual
        real(dp) :: normalized_rmse,price_rmse
        integer :: status,rank,iterations,pricing_calls
        integer(int64) :: evaluations
        logical :: at_bound,atm_only,has_dual
    end type vg_fit_result
    public :: fit_vg_prices,vg_share_dual
contains
    pure elemental function model_at(x1,x2,x3) result(model)
        real(dp), intent(in) :: x1,x2,x3
        type(vg_parameters) :: model
        model=vg_parameters(x1,x2,x3)
    end function model_at

    pure function vector(model) result(v)
        type(vg_parameters), intent(in) :: model
        real(dp) :: v(3)
        v=[model%sigma,model%nu,model%theta]
    end function vector

    pure elemental function vg_share_dual(model) result(dual)
        ! Law of minus the log forward return under the stock numeraire.
        ! The dual retains nu and has the same forward-ATM option price.
        type(vg_parameters), intent(in) :: model
        type(vg_parameters) :: dual
        real(dp) :: nan,d
        nan=ieee_value(0._dp,ieee_quiet_nan)
        dual=vg_parameters(nan,nan,nan)
        if (.not. all(ieee_is_finite([model%sigma,model%nu,model%theta]))) return
        if (model%sigma<0 .or. model%sigma>4 .or. model%nu<0 .or. model%nu>10 .or. abs(model%theta)>8) return
        d=1-model%nu*(model%theta+.5_dp*model%sigma**2)
        if (d<tiny(1._dp)*128) return
        dual=vg_parameters(model%sigma/sqrt(d),model%nu,-(model%theta+model%sigma**2)/d)
    end function vg_share_dual

    pure function fit_vg_prices(slices,start,lower,upper,max_iterations) result(out)
        type(vg_price_slice), intent(in) :: slices(:)
        type(vg_parameters), intent(in) :: start,lower,upper
        integer, optional, intent(in) :: max_iterations
        type(vg_fit_result) :: out
        real(dp) :: lo(3),hi(3),width(3),x(3),y(3),v(3),gradient(3),projected(3),step(3),normal(3,3),a(3,3)
        real(dp) :: scale,nan,lambda,cost,trial_cost,unused,w2,dollars
        real(dp), allocatable :: residuals(:),trial_residuals(:),jac(:,:)
        integer :: i,j,trial,n,rows,limit,st
        logical :: ok,converged,accepted,atm
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=vg_fit_result(vg_parameters(nan,nan,nan),vg_parameters(nan,nan,nan),nan,nan,qf_invalid,0,0,0, &
                          0_int64,.false.,.false.,.false.)
        lo=vector(lower)
        hi=vector(upper)
        v=vector(start)
        if (.not. all(ieee_is_finite([lo,hi,v]))) return
        if (any(lo(:2)<1.e-6_dp) .or. hi(1)>4 .or. hi(2)>10 .or. lo(3)<-8 .or. hi(3)>8) return
        if (any(lo>=hi) .or. any(v<lo) .or. any(v>hi)) return
        width=hi-lo
        if (any(width<1.e-8_dp)) return
        if (1-v(2)*(v(3)+.5_dp*v(1)**2)<.02_dp) return
        x=(v-lo)/width
        limit=60
        if (present(max_iterations)) limit=max_iterations
        if (limit<1 .or. limit>500 .or. size(slices)>512) return
        n=0
        scale=0
        atm=.true.
        do i=1,size(slices)
            if (.not. valid_slice(slices(i))) return
            associate(s=>slices(i))
                rows=size(s%strike)
                if (rows>100000-n) return
                n=n+rows
                if (allocated(s%weight)) then
                    scale=max(scale,maxval(s%weight))
                else
                    scale=max(scale,1._dp)
                end if
                atm=atm .and. all(abs(log(s%strike/(s%spot*s%yield_df/s%rate_df)))<=1.e-10_dp)
            end associate
        end do
        if (n<3) return
        w2=0
        do i=1,size(slices)
            if (allocated(slices(i)%weight)) then
                w2=w2+sum((slices(i)%weight/scale)**2)
            else
                w2=w2+size(slices(i)%strike)/scale**2
            end if
        end do
        out%atm_only=atm
        out%status=qf_no_convergence
        allocate(residuals(n),trial_residuals(n),jac(n,3),stat=st)
        if (st/=0) return
        call residual(slices,v,residuals,scale,dollars,ok,out%pricing_calls,out%evaluations)
        if (.not. ok) return
        lambda=1.e-3_dp
        cost=.5_dp*dot_product(residuals,residuals)
        converged=.false.
        do i=0,limit
            ! Always compute the rank at the final iterate, including when
            ! the initial parameters exactly reproduce the training quotes.
            call differentiate(slices,lo,width,x,v,residuals,scale,jac,ok,out%pricing_calls,out%evaluations)
            if (.not. ok) exit
            gradient=matmul(transpose(jac),residuals)
            normal=matmul(transpose(jac),jac)
            projected=gradient
            do j=1,3
                if (x(j)<=1.e-10_dp .and. gradient(j)>0) projected(j)=0
                if (x(j)>=1-1.e-10_dp .and. gradient(j)<0) projected(j)=0
            end do
            if (sqrt(2*cost/w2)<2.e-11_dp .or. maxval(abs(projected))< &
                max(1.e-16_dp,1.e-7_dp*sqrt(2*cost*maxval(abs(normal))))) then
                converged=.true.
                exit
            end if
            if (i==limit) exit
            accepted=.false.
            do trial=1,18
                a=normal
                step=-gradient
                do j=1,3
                    a(j,j)=a(j,j)+lambda*max(normal(j,j),1.e-10_dp)
                    if (projected(j)/=0 .or. gradient(j)==0) cycle
                    a(j,:)=0
                    a(:,j)=0
                    a(j,j)=1
                    step(j)=0
                end do
                call solve(a,step,ok)
                if (ok) then
                    y=max(0._dp,min(1._dp,x+step))
                    if (any(y/=x)) then
                        call residual(slices,lo+width*y,trial_residuals,scale,unused,ok,out%pricing_calls,out%evaluations)
                        if (ok) then
                            trial_cost=.5_dp*dot_product(trial_residuals,trial_residuals)
                            if (trial_cost<cost) then
                                accepted=.true.
                                exit
                            end if
                        end if
                    end if
                end if
                lambda=min(1.e16_dp,8*lambda)
            end do
            if (.not. accepted) exit
            out%iterations=i+1
            x=y
            v=lo+width*x
            residuals=trial_residuals
            cost=trial_cost
            dollars=unused
            lambda=max(1.e-12_dp,.25_dp*lambda)
        end do
        out%model=model_at(v(1),v(2),v(3))
        out%normalized_rmse=sqrt(2*cost/w2)
        out%price_rmse=sqrt(dollars/n)
        out%at_bound=any(x<=1.e-8_dp .or. x>=1-1.e-8_dp)
        if (.not. converged) return
        out%rank=jacobian_rank(jac)
        out%status=qf_ok
        if (out%rank<3 .or. atm) out%status=qf_ill_conditioned
        if (atm) then
            out%dual=vg_share_dual(out%model)
            if (all(ieee_is_finite(vector(out%dual)))) then
                out%has_dual=maxval(abs(vector(out%dual)-v))>1.e-10_dp
            end if
        end if
    end function fit_vg_prices

    pure logical function valid_slice(s) result(ok)
        type(vg_price_slice), intent(in) :: s
        real(dp) :: f,spot_pv
        real(dp), allocatable :: tolerance(:),strike_pv(:)
        integer :: n
        ok=.false.
        if (.not. all(ieee_is_finite([s%spot,s%maturity,s%rate_df,s%yield_df]))) return
        if (s%spot<1.e-30_dp .or. s%spot>1.e30_dp .or. s%maturity<=0 .or. s%maturity>30) return
        if (min(s%rate_df,s%yield_df)<=0) return
        if (max(abs(log(s%rate_df)),abs(log(s%yield_df)))>s%maturity+32*epsilon(1._dp)) return
        if (.not. allocated(s%strike) .or. .not. allocated(s%side) .or. .not. allocated(s%price)) return
        n=size(s%strike)
        if (n<1 .or. n>4096 .or. size(s%side)/=n .or. size(s%price)/=n) return
        if (any(s%side/=qf_call .and. s%side/=qf_put)) return
        if (.not. all(ieee_is_finite(s%strike)) .or. .not. all(ieee_is_finite(s%price))) return
        if (any(s%strike<1.e-30_dp) .or. any(s%strike>1.e30_dp) .or. any(s%price<0)) return
        f=s%spot*s%yield_df/s%rate_df
        if (any(abs(log(f/s%strike))>12)) return
        if (allocated(s%weight)) then
            if (size(s%weight)/=n .or. .not. all(ieee_is_finite(s%weight))) return
            if (any(s%weight<1.e-30_dp) .or. any(s%weight>1.e30_dp)) return
        end if
        spot_pv=s%spot*s%yield_df
        strike_pv=s%strike*s%rate_df
        tolerance=1.e-10_dp*max(spot_pv,strike_pv)
        if (any(s%price<max(0._dp,s%side*(spot_pv-strike_pv))-tolerance)) return
        if (any(s%price>merge(spot_pv,strike_pv,s%side==qf_call)+tolerance)) return
        ok=.true.
    end function valid_slice

    pure subroutine residual(slices,v,r,scale,dollars,ok,calls,evals)
        type(vg_price_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: v(3),scale
        real(dp), intent(out) :: r(:),dollars
        logical, intent(out) :: ok
        integer, intent(inout) :: calls
        integer(int64), intent(inout) :: evals
        type(vg_result), allocatable :: quote(:)
        type(vg_parameters) :: model
        integer :: i,j,n
        ok=.false.
        dollars=0
        if (1-v(2)*(v(3)+.5_dp*v(1)**2)<.02_dp) return
        model=model_at(v(1),v(2),v(3))
        calls=calls+1
        j=0
        do i=1,size(slices)
            associate(s=>slices(i))
                quote=variance_gamma_discount_strip(s%side,s%spot,s%strike,s%maturity,s%rate_df,s%yield_df,model)
                evals=evals+int(quote(1)%evaluations,int64)
                if (any(quote%status/=qf_ok)) return
                n=size(quote)
                r(j+1:j+n)=quote%price-s%price
                dollars=dollars+sum(r(j+1:j+n)**2)
                if (allocated(s%weight)) then
                    r(j+1:j+n)=r(j+1:j+n)/s%spot*(s%weight/scale)
                else
                    r(j+1:j+n)=r(j+1:j+n)/s%spot/scale
                end if
                j=j+n
            end associate
        end do
        ok=.true.
    end subroutine residual

    pure subroutine differentiate(slices,lo,width,x,base,r,scale,jac,ok,calls,evals)
        type(vg_price_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: lo(3),width(3),x(3),base(3),r(:),scale
        real(dp), intent(out) :: jac(:,:)
        logical, intent(out) :: ok
        integer, intent(inout) :: calls
        integer(int64), intent(inout) :: evals
        real(dp) :: v(3),left,right,f0(size(r)),f1(size(r)),unused,dx
        logical :: have_left,have_right
        integer :: j
        do j=1,3
            dx=2.e-5_dp
            v=base
            left=max(0._dp,x(j)-dx)
            right=min(1._dp,x(j)+dx)
            have_left=.false.
            have_right=.false.
            if (x(j)-left>dx*.25_dp) then
                v(j)=lo(j)+width(j)*left
                call residual(slices,v,f0,scale,unused,have_left,calls,evals)
            end if
            if (right-x(j)>dx*.25_dp) then
                v(j)=lo(j)+width(j)*right
                call residual(slices,v,f1,scale,unused,have_right,calls,evals)
            end if
            if (have_left .and. have_right) then
                jac(:,j)=(f1-f0)/(right-left)
            else if (have_left) then
                jac(:,j)=(r-f0)/(x(j)-left)
            else if (have_right) then
                jac(:,j)=(f1-r)/(right-x(j))
            else
                ok=.false.
                return
            end if
        end do
        ok=.true.
    end subroutine differentiate
end module qf_vg_calibration

! Shared terminal draws for European options on fixed-holdings lognormal baskets.
module qf_basket_european
    use iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_ill_conditioned, qf_call, qf_put, black_price
    use qf_mc_random, only: mc_seed_limit, counter_pair
    use qf_sobol_bridge, only: sobol_plan, make_sobol, sobol_reseed, sobol_gaussians
    implicit none
    private
    integer, parameter, public :: basket_sobol=1, basket_philox=2, basket_max_assets=50
    type, public :: basket_option_result
        real(dp) :: price, standard_error
        integer :: status, positive_paths
    end type
    type, public :: basket_mc_stats
        real(dp) :: forward, sampled_forward, forward_standard_error
        integer :: factor_rank, status
        logical :: analytic
    end type
    public :: european_basket_strip
contains
    ! Factor the correlation matrix with diagonal pivoting. Check the
    ! complete remainder, including dependent rows; never repair bad input.
    pure subroutine factor_corr(c,l,rank,ok)
        real(dp), intent(in) :: c(:,:)
        real(dp), intent(out) :: l(:,:)
        integer, intent(out) :: rank
        logical, intent(out) :: ok
        real(dp) :: r(size(c,1),size(c,1)), diag(size(c,1)), tol
        integer :: n,p,j,i

        n=size(c,1)
        tol=64*epsilon(1.0_dp)*n
        ok=.false.
        rank=0
        l=0
        if (maxval(abs(c-transpose(c)))>tol) return
        r=0.5_dp*(c+transpose(c))
        do i=1,n
            if (abs(r(i,i)-1)>tol) return
            r(i,i)=1
        end do
        do j=1,n
            diag=[(r(i,i),i=1,n)]
            p=maxloc(diag,dim=1)
            if (diag(p)<=tol) exit
            l(:,j)=r(:,p)/sqrt(diag(p))
            do i=1,n
                r(:,i)=r(:,i)-l(:,j)*l(i,j)
            end do
            rank=j
        end do
        ok=maxval(abs(r))<=8*tol
    end subroutine factor_corr

    pure subroutine european_basket_strip(forwards,vols,holdings,correlation,maturity,discount,side,strike, &
            paths,reps,seed,mode,out,stats,replicate_prices)
        real(dp), intent(in) :: forwards(:),vols(:),holdings(:),correlation(:,:),maturity,discount,strike(:)
        integer, intent(in) :: side(:),paths,reps,mode
        integer(int64), intent(in) :: seed
        type(basket_option_result), intent(out) :: out(:)
        type(basket_mc_stats), intent(out) :: stats
        real(dp), intent(out), optional :: replicate_prices(:,:)
        type(sobol_plan) :: plan
        real(dp) :: fwd(size(forwards)),sd(size(forwards)),mu(size(forwards))
        real(dp), allocatable :: load(:,:)
        real(dp) :: z(size(forwards)),marginal(size(forwards)),basket,random_forward,fixed,w,second,nan
        real(dp) :: means(size(out)),m2(size(out)),tot(size(out)),samples(size(out)),diff(size(out))
        real(dp) :: fmean,fm2,ftot,delta
        logical :: ok,exact,valid(size(out))
        integer :: n,r,i,j,p,b,status,first,hits(size(out))
        integer(int64) :: key,id

        n=size(forwards)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out=basket_option_result(nan,nan,qf_invalid,0)
        stats=basket_mc_stats(nan,nan,nan,0,qf_invalid,.false.)
        if (present(replicate_prices)) then
            replicate_prices=nan
            if (size(replicate_prices,1)/=size(out) .or. size(replicate_prices,2)/=reps) return
        end if
        if (n<1 .or. n>basket_max_assets .or. size(vols)/=n .or. size(holdings)/=n) return
        if (any(shape(correlation)/=n)) return
        if (size(out)/=size(side) .or. size(out)/=size(strike) .or. size(out)<1 .or. size(out)>4096) return
        if (mode/=basket_sobol .and. mode/=basket_philox) return
        if (paths<2 .or. paths>1048576 .or. reps<2 .or. reps>128) return
        if (int(paths,int64)*reps*(n+size(out))>2000000000_int64) return
        if (seed<1 .or. seed>mc_seed_limit-reps) return
        if (mode==basket_sobol .and. iand(paths,paths-1)/=0) return
        if (.not. all(ieee_is_finite([forwards,vols,holdings,maturity,discount]))) return
        if (.not. all(ieee_is_finite(correlation))) return
        if (any(abs(correlation)>1+1.e-13_dp)) return
        if (any(forwards<1.e-12_dp) .or. any(forwards>1.e12_dp)) return
        if (any(holdings<0) .or. maxval(holdings)>1.e6_dp .or. .not. any(holdings>0)) return
        if (maturity<0 .or. maturity>100 .or. minval(vols)<0 .or. maxval(vols)>10) return
        if (discount<1.e-12_dp .or. discount>1.e12_dp) return
        do j=1,size(out)
            valid(j)=.false.
            if (.not. ieee_is_finite(strike(j))) cycle
            valid(j)=(side(j)==qf_call .or. side(j)==qf_put) .and. strike(j)>=1.e-12_dp .and. strike(j)<=1.e20_dp
        end do
        if (.not. any(valid)) return

        allocate(load(n,n),stat=status)
        if (status/=0) return
        call factor_corr(correlation,load,r,ok)
        if (.not. ok) return
        sd=vols*sqrt(maturity)
        if (any(sd>8)) return
        fwd=forwards*holdings
        do i=1,n
            load(i,:r)=sd(i)*load(i,:r)
        end do
        mu=-sd**2/2
        stats%forward=sum(fwd)
        stats%factor_rank=r
        fixed=sum(fwd,mask=sd==0)
        random_forward=sum(fwd,mask=sd>0)
        first=0
        exact=.true.
        do i=1,n
            if (fwd(i)==0 .or. sd(i)==0) cycle
            if (first==0) first=i
            if (any(abs(load(i,:r)-load(first,:r))>8*epsilon(1.0_dp)*sd(i))) exact=.false.
        end do
        if (exact) then
            stats%analytic=.true.
            stats%sampled_forward=stats%forward
            stats%forward_standard_error=0
            stats%status=qf_ok
            do j=1,size(out)
                if (.not. valid(j)) cycle
                w=strike(j)-fixed
                if (first==0 .or. w<=0) then
                    samples(j)=discount*max(0.0_dp,side(j)*(stats%forward-strike(j)))
                else
                    samples(j)=black_price(side(j),random_forward,w,discount,sd(first))
                    if (.not. ieee_is_finite(samples(j))) cycle
                end if
                out(j)=basket_option_result(samples(j),0.0_dp,qf_ok,0)
                if (present(replicate_prices)) replicate_prices(j,:)=samples(j)
            end do
            return
        end if

        if (mode==basket_sobol) then
            call make_sobol(plan,r,seed,status)
            if (status/=qf_ok) return
        end if
        means=0
        m2=0
        hits=0
        fmean=0
        fm2=0
        do b=1,reps
            key=seed+b-1
            if (b>1 .and. mode==basket_sobol) then
                call sobol_reseed(plan,key,status)
                if (status/=qf_ok) return
            end if
            tot=0
            ftot=0
            do p=1,paths
                if (mode==basket_sobol) then
                    call sobol_gaussians(plan,int(p-1,int64),z(:r),status)
                    if (status/=qf_ok) return
                else
                    do i=1,r,2
                        id=int(p-1,int64)*((r+1)/2)+(i-1)/2
                        call counter_pair(id,317_int64,key,z(i),second)
                        if (i<r) z(i+1)=second
                    end do
                end if
                marginal=mu+matmul(load(:,:r),z(:r))
                basket=sum(fwd*exp(marginal))
                ftot=ftot+basket
                do j=1,size(out)
                    if (.not. valid(j)) cycle
                    w=side(j)*(basket-strike(j))
                    if (w<=0) cycle
                    tot(j)=tot(j)+w
                    hits(j)=hits(j)+1
                end do
            end do
            samples=(discount/paths)*tot
            diff=samples-means
            means=means+diff/b
            m2=m2+diff*(samples-means)
            w=ftot/paths
            delta=w-fmean
            fmean=fmean+delta/b
            fm2=fm2+delta*(w-fmean)
            if (present(replicate_prices)) then
                do j=1,size(out)
                    if (valid(j)) replicate_prices(j,b)=samples(j)
                end do
            end if
        end do
        w=real(reps*(reps-1),dp)
        do j=1,size(out)
            if (.not. valid(j)) cycle
            if (hits(j)>0) then
                out(j)=basket_option_result(means(j),sqrt(max(0.0_dp,m2(j))/w),qf_ok,hits(j))
            else
                out(j)=basket_option_result(0.0_dp,nan,qf_ill_conditioned,0)
            end if
        end do
        stats%sampled_forward=fmean
        stats%forward_standard_error=sqrt(max(0.0_dp,fm2)/w)
        stats%status=qf_ok
    end subroutine european_basket_strip
end module qf_basket_european

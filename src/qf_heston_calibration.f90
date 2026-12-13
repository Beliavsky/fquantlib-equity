! qf-equity extension: bounded, weighted least squares in normalized price space.
module qf_heston_calibration
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_ill_conditioned
    use qf_heston, only: heston_parameters,heston_result,heston_price_strip,bates_jumps,bates_price_strip
    use qf_heston, only: heston_cos_price_strip
    use qf_heston_expansion, only: heston_expansion_result,heston_expansion_price_strip,heston_lpp3
    use qf_fit_linalg, only: solve,jacobian_rank
    implicit none
    private
    integer, parameter :: np = 5
    type, public :: heston_price_slice
        real(dp) :: spot,maturity,rate,dividend_yield
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:),price(:)
        real(dp), allocatable :: weight(:) ! Optional multipliers on residuals, not on squared residuals.
    end type heston_price_slice
    type, public :: heston_fit_result
        type(heston_parameters) :: model
        real(dp) :: rmse
        integer :: status,iterations,rank,pricing_calls
        integer(int64) :: evaluations
        logical :: at_bound
    end type heston_fit_result
    type, public :: bates_fit_result
        type(heston_fit_result) :: fit
        type(bates_jumps) :: jumps
    end type bates_fit_result
    integer, parameter, public :: heston_cal_cos=0,heston_cal_mixed=1,heston_cal_short=2
    integer, parameter :: engine_fourier=0,engine_cos=1,engine_mixed=2,engine_lpp3=3
    type, public :: heston_cal_work
        integer :: cos_strips=0,lpp3_strips=0,fallback_strips=0
        integer(int64) :: exact_evaluations=0
    end type
    type, public :: heston_staged_fit
        type(heston_fit_result) :: fit
        type(heston_cal_work) :: warm_work,final_work
        integer :: warm_iterations=0,warm_rows=0
        logical :: used_warm=.false.,retried_cold=.false.
    end type
    public :: fit_heston_prices, fit_bates_prices,fit_heston_prices_staged
contains
    pure function fit_heston_prices(slices,start,lower,upper,max_iterations,fast_quadrature) result(out)
        type(heston_price_slice), intent(in) :: slices(:)
        type(heston_parameters), intent(in) :: start,lower,upper
        integer, intent(in), optional :: max_iterations
        logical, intent(in), optional :: fast_quadrature
        type(heston_fit_result) :: out
        real(dp) :: fitted(5)
        call fit_prices(slices,vector(start),vector(lower),vector(upper),fitted,out,max_iterations,fast_quadrature)
    end function fit_heston_prices

    pure function fit_heston_prices_staged(slices,start,lower,upper,mode,max_iterations,warm_iterations) result(out)
        type(heston_price_slice), intent(in) :: slices(:)
        type(heston_parameters), intent(in) :: start,lower,upper
        integer, intent(in) :: mode
        integer, intent(in), optional :: max_iterations,warm_iterations
        type(heston_staged_fit) :: out
        type(heston_price_slice), allocatable :: warm(:)
        type(heston_fit_result) :: provisional,cold
        real(dp), allocatable :: r(:)
        real(dp) :: x(5),seed(5),lo(5),hi(5),candidate(5),w,cold_cost,first_t,last_t
        logical, allocatable :: use_row(:)
        integer :: i,j,n,nw,limit,engine,calls
        integer(int64) :: evals
        logical :: ok
        seed=vector(start)
        lo=vector(lower)
        hi=vector(upper)
        out%fit=heston_fit_result(start,ieee_value(0._dp,ieee_quiet_nan),qf_invalid,0,0,0,0_int64,.false.)
        if (mode<heston_cal_cos.or.mode>heston_cal_short) return
        limit=8
        if (present(warm_iterations)) limit=warm_iterations
        if (limit<1.or.limit>1000) return
        if (present(max_iterations)) then
            if (max_iterations<1.or.max_iterations>1000) return
        end if
        n=0
        nw=0
        first_t=huge(1._dp)
        last_t=0
        w=0
        do i=1,size(slices)
            if (.not.valid_slice(slices(i))) return
            j=size(slices(i)%side)
            if (j>100000-n) return
            n=n+j
            if (allocated(slices(i)%weight)) then
                w=max(w,maxval(slices(i)%weight))
            else
                w=max(w,1._dp)
            end if
            if (.not. short_slice(slices(i))) cycle
            if (.not.any(near_forward(slices(i)))) cycle
            nw=nw+1
            first_t=min(first_t,slices(i)%maturity)
            last_t=max(last_t,slices(i)%maturity)
        end do
        if (n<np.or.w<=0) return
        if (mode/=heston_cal_cos.and.nw>=2.and.first_t<last_t) then
            if (mode==heston_cal_short) then
                allocate(warm(nw))
                j=0
                do i=1,size(slices)
                    if (.not.short_slice(slices(i))) cycle
                    use_row=near_forward(slices(i))
                    if (.not.any(use_row)) cycle
                    j=j+1
                    warm(j)%spot=slices(i)%spot
                    warm(j)%maturity=slices(i)%maturity
                    warm(j)%rate=slices(i)%rate
                    warm(j)%dividend_yield=slices(i)%dividend_yield
                    warm(j)%side=pack(slices(i)%side,use_row)
                    warm(j)%strike=pack(slices(i)%strike,use_row)
                    warm(j)%price=pack(slices(i)%price,use_row)
                    if (allocated(slices(i)%weight)) warm(j)%weight=pack(slices(i)%weight,use_row)
                    out%warm_rows=out%warm_rows+count(use_row)
                end do
                engine=engine_lpp3
                if (out%warm_rows>=np) &
                    call fit_prices(warm,seed,lo,hi,candidate,provisional,limit,engine=engine,work=out%warm_work)
            else
                engine=engine_mixed
                out%warm_rows=n
                call fit_prices(slices,seed,lo,hi,candidate,provisional,limit,engine=engine,work=out%warm_work)
            end if
            if (out%warm_rows>=np) then
                out%warm_iterations=provisional%iterations
                if (provisional%iterations>0.and.all(ieee_is_finite(candidate))) then
                    ! Promotion requires improvement on the full exact training objective.
                    allocate(r(n))
                    calls=0
                    evals=0
                    call residual(slices,seed,w,r,ok,calls,evals,.false.,engine_cos,out%warm_work)
                    if (ok) then
                        cold_cost=dot_product(r,r)
                        call residual(slices,candidate,w,r,ok,calls,evals,.false.,engine_cos,out%warm_work)
                        if (ok) then
                            if (dot_product(r,r)<cold_cost) then
                                out%used_warm=.true.
                                seed=candidate
                            end if
                        end if
                    end if
                end if
            end if
        end if
        call fit_prices(slices,seed,lo,hi,x,out%fit,max_iterations,engine=engine_cos,work=out%final_work)
        if (out%used_warm.and.out%fit%status/=qf_ok) then
            out%retried_cold=.true.
            call fit_prices(slices,vector(start),lo,hi,x,cold,max_iterations,engine=engine_cos,work=out%final_work)
            if (cold%status==qf_ok) then
                out%fit=cold
            else if (ieee_is_finite(cold%rmse)) then
                if (.not.ieee_is_finite(out%fit%rmse)) then
                    out%fit=cold
                else if (cold%rmse<out%fit%rmse) then
                    out%fit=cold
                end if
            end if
        end if
    end function fit_heston_prices_staged

    pure elemental logical function short_slice(s) result(ok)
        type(heston_price_slice), intent(in) :: s
        ok=s%maturity<=.25_dp
    end function

    pure function near_forward(s) result(mask)
        type(heston_price_slice), intent(in) :: s
        logical :: mask(size(s%strike))
        mask=abs(log(s%strike/s%spot)-(s%rate-s%dividend_yield)*s%maturity)<=log(1.05_dp)
    end function

    pure function fit_bates_prices(slices,start,lower,upper,jump_start,jump_lower,jump_upper, &
                                   max_iterations,fast_quadrature) result(out)
        type(heston_price_slice), intent(in) :: slices(:)
        type(heston_parameters), intent(in) :: start,lower,upper
        type(bates_jumps), intent(in) :: jump_start,jump_lower,jump_upper
        integer, intent(in), optional :: max_iterations
        logical, intent(in), optional :: fast_quadrature
        type(bates_fit_result) :: out
        real(dp) :: fitted(8)
        call fit_prices(slices,[vector(start),jump_vector(jump_start)],[vector(lower),jump_vector(jump_lower)], &
            [vector(upper),jump_vector(jump_upper)],fitted,out%fit,max_iterations,fast_quadrature)
        out%jumps = bates_jumps(fitted(6),fitted(7),fitted(8))
    end function fit_bates_prices

    pure function jump_vector(p) result(x)
        type(bates_jumps), intent(in) :: p
        real(dp) :: x(3)
        x = [p%intensity,p%log_mean,p%log_stddev]
    end function jump_vector

    pure subroutine fit_prices(slices,start,lo,hi,fitted,out,max_iterations,fast_quadrature,engine,work)
        type(heston_price_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: start(:),lo(:),hi(:)
        real(dp), intent(out) :: fitted(:)
        integer, intent(in), optional :: max_iterations
        logical, intent(in), optional :: fast_quadrature
        integer, intent(in), optional :: engine
        type(heston_cal_work), intent(inout), optional :: work
        type(heston_fit_result), intent(out) :: out
        real(dp) :: x(size(start)),z(size(start)),width(size(start)),gradient(size(start))
        real(dp) :: projected(size(start)),delta(size(start))
        real(dp) :: a(size(start),size(start)),normal(size(start),size(start)),cost,trial_cost,lambda,weight_scale,nan
        real(dp), allocatable :: r(:),rnew(:),jac(:,:)
        integer :: n,nrow,limit,i,j,trial,np_use,pricing_engine
        logical :: ok,accepted,converged,fast

        pricing_engine=engine_fourier
        if (present(engine)) pricing_engine=engine
        fast = .false.
        if (present(fast_quadrature)) fast = fast_quadrature
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out = heston_fit_result(params([nan,nan,nan,nan,nan]),nan,qf_invalid,0,0,0,0_int64,.false.)
        fitted = nan
        np_use = size(start)
        z = start
        if (.not. all(ieee_is_finite([lo,hi,z]))) return
        if (any(lo >= hi) .or. any(z < lo) .or. any(z > hi)) return
        if (any(lo(1:4) < 0) .or. any(hi(1:4) > 100) .or. lo(5) <= -1 .or. hi(5) >= 1) return
        if (any(hi-lo < 1.0e-8_dp)) return
        if (np_use == 8) then
            if (lo(6) < 0 .or. hi(6) > 100 .or. lo(7) < -2 .or. hi(7) > 2 .or. lo(8) < 0 .or. hi(8) > 2) return
        end if
        width = hi-lo
        x = (z-lo)/width
        limit = 80
        if (present(max_iterations)) limit = max_iterations
        if (limit < 1 .or. limit > 1000) return
        n = 0
        weight_scale = 0
        do i = 1,size(slices)
            if (.not. valid_slice(slices(i))) return
            nrow = size(slices(i)%side)
            if (nrow > 100000-n) return
            n = n+nrow
            if (allocated(slices(i)%weight)) then
                weight_scale = max(weight_scale,maxval(slices(i)%weight))
            else
                weight_scale = max(weight_scale,1.0_dp)
            end if
        end do
        if (n < np_use .or. weight_scale <= 0) return
        allocate(r(n),rnew(n),jac(n,np_use))
        out%status = qf_no_convergence
        call residual(slices,lo+width*x,weight_scale,r,ok,out%pricing_calls,out%evaluations,fast,pricing_engine,work)
        if (.not. ok) return
        cost = 0.5_dp*dot_product(r,r)
        lambda = 1.0e-3_dp
        converged = .false.
        do i = 1,limit
            call differentiate(slices,lo,width,x,r,weight_scale,jac,ok,out%pricing_calls,out%evaluations,fast,pricing_engine,work)
            if (.not. ok) exit
            gradient = matmul(transpose(jac),r)
            normal = matmul(transpose(jac),jac)
            projected = gradient
            do j = 1,np_use
                if (x(j) <= 1.0e-10_dp .and. gradient(j) > 0) projected(j) = 0
                if (x(j) >= 1-1.0e-10_dp .and. gradient(j) < 0) projected(j) = 0
            end do
            if (sqrt(2*cost/n) < 2.0e-11_dp .or. &
                maxval(abs(projected)) < max(1.0e-15_dp,1.0e-7_dp*sqrt(2*cost*maxval(abs(normal))))) then
                converged = .true.
                exit
            end if
            accepted = .false.
            do trial = 1,16
                a = normal
                delta = -gradient
                do j = 1,np_use
                    a(j,j) = a(j,j)+lambda*max(normal(j,j),1.0e-10_dp)
                    if (projected(j) /= 0 .or. gradient(j) == 0) cycle
                    ! At an active outward bound, solve in the remaining coordinates.
                    a(j,:) = 0
                    a(:,j) = 0
                    a(j,j) = 1
                    delta(j) = 0
                end do
                call solve(a,delta,ok)
                if (ok) then
                    z = min(1.0_dp,max(0.0_dp,x+delta))
                    if (any(z /= x)) then
                        call residual(slices,lo+width*z,weight_scale,rnew,ok,out%pricing_calls,out%evaluations,fast,pricing_engine,work)
                        if (ok) then
                            trial_cost = 0.5_dp*dot_product(rnew,rnew)
                            if (trial_cost < cost) then
                                accepted = .true.
                                exit
                            end if
                        end if
                    end if
                end if
                lambda = min(1.0e16_dp,lambda*8)
            end do
            if (.not. accepted) exit
            out%iterations = out%iterations+1
            x = z
            r = rnew
            cost = trial_cost
            lambda = max(1.0e-12_dp,lambda*0.25_dp)
        end do
        fitted = lo+width*x
        out%model = params(fitted(:np))
        out%rmse = sqrt(2*cost/n)
        out%at_bound = any(x <= 1.0e-8_dp .or. x >= 1-1.0e-8_dp)
        if (.not. converged) then
            call differentiate(slices,lo,width,x,r,weight_scale,jac,ok,out%pricing_calls,out%evaluations,fast,pricing_engine,work)
            if (.not. ok) return
        end if
        out%rank = jacobian_rank(jac)
        if (converged) then
            out%status = qf_ok
            if (out%rank < np_use) out%status = qf_ill_conditioned
        end if
    end subroutine fit_prices

    pure function params(x) result(p)
        real(dp), intent(in) :: x(np)
        type(heston_parameters) :: p
        p = heston_parameters(x(1),x(2),x(3),x(4),x(5))
    end function params

    pure function vector(p) result(x)
        type(heston_parameters), intent(in) :: p
        real(dp) :: x(np)
        x = [p%v0,p%kappa,p%theta,p%sigma,p%rho]
    end function vector

    pure logical function valid_slice(s) result(valid)
        type(heston_price_slice), intent(in) :: s
        integer :: n,i
        real(dp) :: spot_pv,strike_pv,intrinsic,cap,tol
        valid = .false.
        if (.not. all(ieee_is_finite([s%spot,s%maturity,s%rate,s%dividend_yield]))) return
        if (s%spot < 1.0e-40_dp .or. s%spot > 1.0e40_dp .or. s%maturity <= 0 .or. s%maturity > 100) return
        if (max(abs(s%rate),abs(s%dividend_yield)) > 100) return
        if (s%maturity*max(abs(s%rate),abs(s%dividend_yield)) > 40) return
        if (.not. allocated(s%strike) .or. .not. allocated(s%price) .or. .not. allocated(s%side)) return
        n = size(s%strike)
        if (n == 0 .or. size(s%price) /= n .or. size(s%side) /= n) return
        if (.not. all(ieee_is_finite(s%strike)) .or. .not. all(ieee_is_finite(s%price))) return
        if (any(s%strike < 1.0e-40_dp) .or. any(s%strike > 1.0e40_dp) .or. any(s%price < 0)) return
        if (allocated(s%weight)) then
            if (size(s%weight) /= n) return
            if (.not. all(ieee_is_finite(s%weight))) return
            if (any(s%weight <= 0)) return
        end if
        spot_pv = s%spot*exp(-s%dividend_yield*s%maturity)
        do i = 1,n
            if (s%side(i) /= qf_call .and. s%side(i) /= qf_put) return
            strike_pv = s%strike(i)*exp(-s%rate*s%maturity)
            intrinsic = max(0.0_dp,real(s%side(i),dp)*(spot_pv-strike_pv))
            cap = merge(spot_pv,strike_pv,s%side(i) == qf_call)
            tol = 1.0e-11_dp*max(spot_pv,strike_pv)
            if (s%price(i) < intrinsic-tol .or. s%price(i) > cap+tol) return
            ! Keep normalized residuals and their products comfortably in binary64 range.
            if (max(spot_pv,strike_pv)/s%spot > 1.0e16_dp) return
        end do
        valid = .true.
    end function valid_slice

    pure subroutine residual(slices,theta,maxweight,r,ok,calls,evals,fast,engine,work)
        type(heston_price_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: theta(:)
        real(dp), intent(in) :: maxweight
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        integer, intent(inout) :: calls
        integer(int64), intent(inout) :: evals
        logical, intent(in) :: fast
        integer, intent(in) :: engine
        type(heston_cal_work), intent(inout), optional :: work
        type(heston_result), allocatable :: values(:)
        type(heston_result), allocatable :: exact(:)
        type(heston_expansion_result), allocatable :: approximate(:)
        logical, allocatable :: lpp(:)
        type(heston_parameters) :: p
        type(bates_jumps) :: jump
        integer :: i,n,offset,nf,j,k
        integer(int64) :: ne
        p = params(theta(:np))
        if (size(theta) == 8) jump = bates_jumps(theta(6),theta(7),theta(8))
        ok = .false.
        offset = 0
        calls = calls+1
        do i = 1,size(slices)
            associate (s=>slices(i))
                n = size(s%strike)
                allocate(values(n))
                if (size(theta) == 8) then
                    call bates_price_strip(s%side,s%spot,s%strike,s%maturity,s%rate,s%dividend_yield, &
                        p,jump,values,ne,nf,1.0e-11_dp,fast_quadrature=fast)
                else if (engine==engine_cos) then
                    call exact_strip(s,s%side,s%strike,p,values,ne,work)
                else if (engine/=engine_fourier) then
                    values%price=0
                    lpp=spread(.false.,1,n)
                    if (engine==engine_lpp3) lpp=.true.
                    if (engine==engine_mixed.and.short_slice(s)) lpp=near_forward(s)
                    if (any(lpp)) then
                        allocate(approximate(count(lpp)))
                        if (present(work)) work%lpp3_strips=work%lpp3_strips+1
                        call heston_expansion_price_strip(pack(s%side,lpp),s%spot,pack(s%strike,lpp),s%maturity, &
                            s%rate,s%dividend_yield,p,heston_lpp3,approximate)
                        if (any(approximate%status/=qf_ok).or.any(approximate%floored)) then
                            lpp=.false.
                            if (present(work)) work%fallback_strips=work%fallback_strips+1
                        else
                            k=0
                            do j=1,n
                                if (.not.lpp(j)) cycle
                                k=k+1
                                values(j)%price=approximate(k)%price
                            end do
                            values%status=qf_ok
                        end if
                        deallocate(approximate)
                    end if
                    ne=0
                    if (.not.any(lpp)) then
                        call exact_strip(s,s%side,s%strike,p,values,ne,work)
                    else if (any(.not.lpp)) then
                        allocate(exact(count(.not.lpp)))
                        call exact_strip(s,pack(s%side,.not.lpp),pack(s%strike,.not.lpp),p,exact,ne,work)
                        k=0
                        do j=1,n
                            if (lpp(j)) cycle
                            k=k+1
                            values(j)=exact(k)
                        end do
                        deallocate(exact)
                    end if
                else
                    call heston_price_strip(s%side,s%spot,s%strike,s%maturity,s%rate,s%dividend_yield, &
                        p,values,ne,nf,1.0e-11_dp,fast_quadrature=fast)
                end if
                evals = evals+ne
                if (present(work)) work%exact_evaluations=work%exact_evaluations+ne
                if (any(values%status /= qf_ok)) return
                r(offset+1:offset+n) = (values%price-s%price)/s%spot
                if (allocated(s%weight)) then
                    r(offset+1:offset+n) = r(offset+1:offset+n)*(s%weight/maxweight)
                else
                    r(offset+1:offset+n) = r(offset+1:offset+n)/maxweight
                end if
                offset = offset+n
                deallocate(values)
            end associate
        end do
        ok = .true.
    end subroutine residual

    pure subroutine exact_strip(s,side,strike,p,values,ne,work)
        type(heston_price_slice), intent(in) :: s
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: strike(:)
        type(heston_parameters), intent(in) :: p
        type(heston_result), intent(out) :: values(:)
        integer(int64), intent(out) :: ne
        type(heston_cal_work), intent(inout), optional :: work
        integer(int64) :: retry_evals
        integer :: nf
        if (present(work)) work%cos_strips=work%cos_strips+1
        call heston_cos_price_strip(side,s%spot,strike,s%maturity,s%rate,s%dividend_yield,p,values,ne,nf,1.e-9_dp)
        if (any(values%status/=qf_ok)) then
            call heston_price_strip(side,s%spot,strike,s%maturity,s%rate,s%dividend_yield,p,values,retry_evals,nf,1.e-11_dp)
            ne=ne+retry_evals
        end if
    end subroutine exact_strip

    pure subroutine differentiate(slices,lo,width,x,r,w,jac,ok,calls,evals,fast,engine,work)
        type(heston_price_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: lo(:),width(:),x(:),r(:),w
        real(dp), intent(out) :: jac(:,:)
        logical, intent(out) :: ok
        integer, intent(inout) :: calls
        integer(int64), intent(inout) :: evals
        logical, intent(in) :: fast
        integer, intent(in) :: engine
        type(heston_cal_work), intent(inout), optional :: work
        real(dp) :: z(size(x)),y(size(r)),left,right
        integer :: j
        do j = 1,size(x)
            z = x
            ! Forward difference except near the upper bound. The fixed normalized
            ! step lets different dimensions have different physical scales.
            right = min(1.0_dp,x(j)+2.0e-6_dp)
            left = max(0.0_dp,x(j)-2.0e-6_dp)
            z(j) = right
            if (right-x(j) < x(j)-left) z(j) = left
            call residual(slices,lo+width*z,w,y,ok,calls,evals,fast,engine,work)
            if (.not. ok) return
            jac(:,j) = (y-r)/(z(j)-x(j))
        end do
    end subroutine differentiate

end module qf_heston_calibration

program test_vg_calibration
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_ill_conditioned,qf_no_convergence
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_discount_strip,variance_gamma_price
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_vg_bermudan, only: vg_bermudan_result,vg_bermudan_price
    use qf_vg_calibration, only: vg_price_slice,vg_fit_result,fit_vg_prices,vg_share_dual
    implicit none
    type(vg_parameters), parameter :: truth=vg_parameters(.18_dp,.22_dp,-.12_dp)
    type(vg_parameters) :: lo,hi,starts(3),dual,lo_bound
    type(vg_result) :: val,both
    type(vg_result), allocatable :: strip(:)
    type(vg_fit_result) :: fit,fitted
    type(vg_price_slice) :: data(4),atm(3),repeat(1)
    type(exercise_schedule) :: mid
    type(vg_bermudan_result) :: b0,b1
    integer :: mode,ntrain,nhold,nstart,u,i,j,n,st
    real(dp) :: max_price,max_model,t,atm_a,atm_b,otm_a,otm_b,wide_gap
    character(96) :: header
    character(36), parameter :: panel(2)=[character(36)::'fixtures/vg_calibration_strip.txt', &
                                          'fixtures/vg_calibration_curved.txt']

    max_model=0
    max_price=0
    do mode=1,2
        open(newunit=u,file=trim(panel(mode)),status='old',action='read')
        read(u,*) ntrain,nhold,nstart
        if (ntrain/=3 .or. nhold/=1 .or. nstart/=3) error stop 'Unexpected fixture header'
        call get_params(u,lo)
        call get_params(u,hi)
        do i=1,3
            call get_params(u,starts(i))
        end do
        do i=1,4
            associate(s=>data(i))
                if (allocated(s%side)) deallocate(s%side,s%strike,s%price,s%weight)
                read(u,*) n,s%spot,s%maturity,s%rate_df,s%yield_df
                allocate(s%side(n),s%strike(n),s%price(n),s%weight(n))
                do j=1,n
                    read(u,*) s%side(j),s%strike(j),s%price(j),s%weight(j)
                end do
            end associate
        end do
        close(u)
        do i=1,3
            fit=fit_vg_prices(data(:3),starts(i),lo,hi)
            if (fit%status/=qf_ok .or. fit%rank/=3 .or. fit%at_bound .or. fit%atm_only) then
                print *,mode,i,fit
                error stop 'VG multi-start fit failed'
            end if
            max_model=max(max_model,abs(fit%model%sigma-truth%sigma),abs(fit%model%nu-truth%nu), &
                abs(fit%model%theta-truth%theta))
            if (fit%price_rmse>2.e-7_dp .or. fit%evaluations<=0 .or. fit%pricing_calls<=0) error stop 'Training objective'
            associate(s=>data(4))
                strip=variance_gamma_discount_strip(s%side,s%spot,s%strike,s%maturity,s%rate_df,s%yield_df,fit%model)
                if (any(strip%status/=qf_ok)) error stop 'Holdout pricing failed'
                max_price=max(max_price,maxval(abs(strip%price-s%price)))
            end associate
        end do
    end do
    print '(a,es13.4)', 'Multi-start maximum parameter error: ',max_model
    print '(a,es13.4)', 'Unseen two-year expiry maximum price error: ',max_price
    if (max_model>5.e-7_dp .or. max_price>2.e-6_dp) error stop 'Independent parameter recovery'
    fitted=fit
    do j=1,3
        data(j)%weight=data(j)%weight*13
    end do
    fit=fit_vg_prices(data(:3),starts(3),lo,hi)
    if (fit%status/=qf_ok .or. abs(fit%model%nu-fitted%model%nu)>1.e-7_dp) error stop 'Weight units'
    if (abs(fit%normalized_rmse-fitted%normalized_rmse)>1.e-9_dp) error stop 'Weight normalization'
    call make_exercise_schedule([.5_dp],mid,st)
    b0=vg_bermudan_price(qf_call,100._dp,100._dp,1._dp,.05_dp,.09_dp,truth,mid)
    b1=vg_bermudan_price(qf_call,100._dp,100._dp,1._dp,.05_dp,.09_dp,fitted%model,mid)
    if (b0%status/=qf_ok .or. b1%status/=qf_ok .or. abs(b0%price-b1%price)>2.e-6_dp) &
        error stop 'Fit did not transfer to exercise pricer'

    dual=vg_share_dual(truth)
    open(newunit=u,file='fixtures/vg_calibration_dual.csv',status='old',action='read')
    read(u,'(a)') header
    wide_gap=0
    do i=1,3
        read(u,*) t,atm_a,atm_b,otm_a,otm_b
        atm(i)%spot=100
        atm(i)%maturity=t
        atm(i)%side=[qf_call]
        atm(i)%strike=[100._dp]
        atm(i)%price=[atm_a]
        val=variance_gamma_price(qf_call,100._dp,100._dp,t,0._dp,0._dp,truth)
        both=variance_gamma_price(qf_call,100._dp,100._dp,t,0._dp,0._dp,dual)
        if (val%status/=qf_ok .or. both%status/=qf_ok .or. abs(val%price-atm_a)>1.e-7_dp .or. &
            abs(both%price-atm_b)>1.e-7_dp .or. abs(val%price-both%price)>1.e-8_dp) error stop 'ATM duality'
        val=variance_gamma_price(qf_call,100._dp,110._dp,t,0._dp,0._dp,truth)
        both=variance_gamma_price(qf_call,100._dp,110._dp,t,0._dp,0._dp,dual)
        if (val%status/=qf_ok .or. both%status/=qf_ok .or. abs(val%price-otm_a)>1.e-7_dp .or. &
            abs(both%price-otm_b)>1.e-7_dp) error stop 'OTM duality witness'
        if (i==1) wide_gap=both%price-val%price
    end do
    close(u)
    if (wide_gap<.49_dp) error stop 'ATM-only calibration did not expose material OTM ambiguity'
    print '(a,f10.6)', 'ATM duals: difference in six-month 110 call: ',wide_gap
    fit=fit_vg_prices(atm,truth,lo,hi)
    if (fit%status/=qf_ill_conditioned .or. .not. fit%atm_only .or. .not. fit%has_dual) error stop 'ATM identification'
    if (abs(fit%dual%theta-dual%theta)>1.e-8_dp) error stop 'Dual parameters'
    fit=fit_vg_prices(atm,dual,lo,hi)
    if (fit%status/=qf_ill_conditioned .or. abs(fit%dual%theta-truth%theta)>1.e-8_dp) error stop 'Reverse ATM dual'
    repeat(1)=atm(1)
    repeat(1)%strike=[110._dp,110._dp,110._dp]
    repeat(1)%side=[qf_call,qf_call,qf_call]
    val=variance_gamma_price(qf_call,100._dp,110._dp,atm(1)%maturity,0._dp,0._dp,truth)
    repeat(1)%price=[val%price,val%price,val%price]
    fit=fit_vg_prices(repeat,truth,lo,hi)
    if (fit%status/=qf_ill_conditioned .or. fit%rank/=1 .or. fit%atm_only) error stop 'Local rank diagnosis'

    fit=fit_vg_prices(data(:3),starts(1),lo,hi,max_iterations=1)
    if (fit%status/=qf_no_convergence .or. fit%iterations/=1) error stop 'Iteration limit'
    lo_bound=lo
    lo_bound%sigma=.20_dp
    fit=fit_vg_prices(data(:3),starts(2),lo_bound,hi)
    if (fit%status/=qf_ok .or. .not. fit%at_bound .or. abs(fit%model%sigma-.20_dp)>1.e-9_dp) error stop 'Active bound'
    fit=fit_vg_prices(data(:3),vg_parameters(2._dp,2._dp,2._dp),lo,vg_parameters(3._dp,3._dp,3._dp))
    if (fit%status/=qf_invalid) error stop 'Invalid starting martingale moment'
    data(1)%weight(1)=0
    fit=fit_vg_prices(data(:3),starts(1),lo,hi)
    if (fit%status/=qf_invalid) error stop 'Nonpositive weight'
    deallocate(data(1)%weight)
    data(1)%price(1)=1.e4_dp
    fit=fit_vg_prices(data(:3),starts(1),lo,hi)
    if (fit%status/=qf_invalid) error stop 'Impossible option price'
contains
    subroutine get_params(unit,p)
        integer, intent(in) :: unit
        type(vg_parameters), intent(out) :: p
        read(unit,*) p%sigma,p%nu,p%theta
    end subroutine get_params
end program test_vg_calibration

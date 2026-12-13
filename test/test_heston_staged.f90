program test_heston_staged
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters
    use qf_heston_calibration, only: heston_price_slice,heston_staged_fit,fit_heston_prices_staged, &
        heston_cal_cos,heston_cal_mixed,heston_cal_short
    implicit none
    type(heston_price_slice), allocatable :: slices(:),long_only(:)
    type(heston_parameters) :: start,lo,hi,unused
    type(heston_staged_fit) :: cos_fit,short_fit,mixed_fit,tmp
    integer :: unit,rc,ntrain,nhold,nstart,n,i,j

    open(newunit=unit,file='fixtures/heston_staged_clean.txt',status='old',action='read',iostat=rc)
    if (rc/=0) error stop 'cannot open staged calibration fixture'
    read(unit,*) ntrain,nhold,nstart
    read(unit,*) lo
    read(unit,*) hi
    read(unit,*) start
    do i=2,nstart
        read(unit,*) unused
    end do
    allocate(slices(ntrain))
    do i=1,ntrain
        associate(s=>slices(i))
            read(unit,*) n,s%spot,s%maturity,s%rate,s%dividend_yield
            allocate(s%side(n),s%strike(n),s%price(n),s%weight(n))
            do j=1,n
                read(unit,*) s%side(j),s%strike(j),s%price(j),s%weight(j)
            end do
        end associate
    end do
    close(unit)
    cos_fit=fit_heston_prices_staged(slices,start,lo,hi,heston_cal_cos)
    short_fit=fit_heston_prices_staged(slices,start,lo,hi,heston_cal_short)
    mixed_fit=fit_heston_prices_staged(slices,start,lo,hi,heston_cal_mixed)
    if (any([cos_fit%fit%status,short_fit%fit%status,mixed_fit%fit%status]/=qf_ok)) error stop 'fit status'
    if (max(cos_fit%fit%rmse,short_fit%fit%rmse,mixed_fit%fit%rmse)>1.e-9_dp) error stop 'exact train objective'
    if (any([cos_fit%fit%rank,short_fit%fit%rank,mixed_fit%fit%rank]/=5)) error stop 'rank'
    if (short_fit%warm_rows/=15.or.mixed_fit%warm_rows/=55) error stop 'short and mixed row counts'
    if (.not.short_fit%used_warm.or..not.mixed_fit%used_warm) error stop 'required useful warm seeds'
    if (mixed_fit%warm_work%cos_strips<=short_fit%warm_work%cos_strips) error stop 'whole-strip skip'
    if (short_fit%final_work%lpp3_strips/=0.or.mixed_fit%final_work%lpp3_strips/=0) error stop 'final fit uses LPP3'
    if (short_fit%warm_work%lpp3_strips<1.or.mixed_fit%warm_work%lpp3_strips<1) error stop 'no LPP3 attempted'
    long_only=slices(ntrain-1:)
    tmp=fit_heston_prices_staged(long_only,start,lo,hi,heston_cal_short,max_iterations=2)
    if (tmp%used_warm.or.tmp%warm_work%lpp3_strips/=0.or.tmp%warm_rows/=0) error stop 'no eligible expiries'
    tmp=fit_heston_prices_staged(slices,start,lo,hi,heston_cal_short,max_iterations=0)
    if (tmp%fit%status/=qf_invalid.or.tmp%warm_rows/=0) error stop 'invalid iteration count'
    print '(a)','Heston staged calibration tests passed'
end program

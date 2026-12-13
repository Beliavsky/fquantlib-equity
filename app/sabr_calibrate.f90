program sabr_calibrate_cli
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_ill_conditioned,qf_invalid,status_name,black_price,qf_call,qf_put
    use qf_sabr, only: sabr_vanilla_price,sabr_result
    use qf_sabr_smile, only: fit_sabr_smile,sabr_fit_result,sabr_lognormal_vol,sabr_smile_max_quotes
    implicit none
    character(4096) :: path
    type(sabr_fit_result) :: fit
    type(sabr_result) :: fd
    real(dp), allocatable :: k(:),iv(:)
    real(dp) :: f,t,r,beta,kq,v,p,nan
    integer :: u,st,n,nq,weighting,fd_on,i,side
    if (command_argument_count()/=1) error stop 'Usage: sabr_calibrate PANEL_FILE'
    call get_command_argument(1,path,status=st)
    if (st/=0) error stop 'Invalid panel filename'
    open(newunit=u,file=trim(path),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open panel'
    read(u,*,iostat=st) n,nq,f,t,r,beta,weighting,fd_on
    if (st/=0) error stop 'Expected N_TRAIN N_QUERY FORWARD YEARS RATE BETA VEGA_WEIGHT FD_CHECK'
    if (n<3.or.n>sabr_smile_max_quotes.or.nq<1.or.nq>4096) error stop 'Invalid panel counts'
    if (min(weighting,fd_on)<0.or.max(weighting,fd_on)>1) error stop 'Expected 0 or 1 flags'
    if (.not.ieee_is_finite(r)) error stop 'Invalid rate'
    if (abs(r)>1) error stop 'Rate outside [-1,1]'
    nan=ieee_value(0._dp,ieee_quiet_nan)
    allocate(k(n),iv(n))
    do i=1,n
        read(u,*,iostat=st) k(i),iv(i)
        if (st/=0) error stop 'Expected TRAIN_STRIKE MARKET_BLACK_IV'
    end do
    fit=fit_sabr_smile(f,t,beta,k,iv,weighting==1)
    print '(a)', '# status,alpha,beta,nu,rho,rms,weighted_rms,max_error,rank,at_bound'
    print '(2a,7(a,es23.15e3),2(a,i0))', '# ',status_name(fit%status),',',fit%model%alpha,',',fit%model%beta, &
        ',',fit%model%nu,',',fit%model%rho,',',fit%rms,',',fit%weighted_rms,',',fit%max_error,',',fit%rank, &
        ',',merge(1,0,fit%at_bound)
    if (fit%status/=qf_ok.and.fit%status/=qf_ill_conditioned) stop 2
    print '(a)','side,strike,implied_vol,hagan_price,fd_price,fd_status'
    do i=1,nq
        read(u,*,iostat=st) side,kq
        if (st/=0) error stop 'Expected SIDE QUERY_STRIKE'
        if (side/=qf_call.and.side/=qf_put) error stop 'Invalid option side'
        v=sabr_lognormal_vol(f,kq,t,fit%model)
        p=nan
        if (ieee_is_finite(v)) p=black_price(side,f,kq,exp(-r*t),v*sqrt(t))
        fd=sabr_result(nan,nan,qf_invalid)
        if (fd_on==1) fd=sabr_vanilla_price(side,f,kq,t,r,fit%model,360,88,220,domain_sd=6._dp)
        if (fd_on==1) then
            print '(i0,4(a,es23.15e3),2a)',side,',',kq,',',v,',',p,',',fd%price,',',status_name(fd%status)
        else
            print '(i0,4(a,es23.15e3),a)',side,',',kq,',',v,',',p,',',fd%price,',not_requested'
        end if
    end do
    close(u)
end program

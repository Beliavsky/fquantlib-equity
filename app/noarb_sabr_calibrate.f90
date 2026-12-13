program noarb_sabr_calibrate
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_ok,qf_put,qf_call,black_price
    use qf_sabr_smile, only: sabr_fit_result,sabr_smile_max_quotes,fit_sabr_smile,sabr_lognormal_vol
    use qf_noarb_sabr
    use qf_noarb_sabr_calibration, only: fit_noarb_sabr_smile
    implicit none
    character(4096) :: path,table_path
    type(noarb_sabr_table) :: table
    type(noarb_sabr_smile) :: smile
    type(noarb_sabr_quote) :: q
    type(sabr_fit_result) :: doust,hagan
    real(dp), allocatable :: train(:),iv(:)
    real(dp) :: f,t,df,beta,k,v,p
    integer :: u,n,nq,i,st,weight,side
    if (command_argument_count()<1.or.command_argument_count()>2) &
        error stop 'Usage: noarb_sabr_calibrate PANEL_FILE [TABLE_FILE]'
    call get_command_argument(1,path,status=st)
    if (st/=0) error stop 'Invalid panel filename'
    table_path='data/noarb_sabr_absorption.txt'
    if (command_argument_count()==2) call get_command_argument(2,table_path,status=st)
    if (st/=0) error stop 'Invalid table filename'
    call load_noarb_sabr_table(trim(table_path),table,st)
    if (st/=qf_ok) error stop 'Cannot read no-arbitrage SABR table'
    open(newunit=u,file=trim(path),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open panel'
    read(u,*,iostat=st) n,nq,f,t,df,beta,weight
    if (st/=0) error stop 'Expected N_TRAIN N_QUERY FORWARD YEARS DISCOUNT BETA VEGA_WEIGHT'
    if (n<3.or.n>sabr_smile_max_quotes.or.nq<1.or.nq>4096) error stop 'Invalid panel counts'
    if (weight<0.or.weight>1) error stop 'Weight flag must be 0 or 1'
    if (.not.ieee_is_finite(df)) error stop 'Invalid discount'
    if (df<1.e-12_dp.or.df>100) error stop 'Invalid discount'
    allocate(train(n),iv(n))
    do i=1,n
        read(u,*,iostat=st) train(i),iv(i)
        if (st/=0) error stop 'Expected TRAIN_STRIKE MARKET_BLACK_IV'
    end do
    doust=fit_noarb_sabr_smile(table,f,t,beta,train,iv,weight==1)
    hagan=fit_sabr_smile(f,t,beta,train,iv,weight==1)
    call report('doust',doust,doust%weighted_rms)
    call report('hagan',hagan,hagan%weighted_rms*sqrt(real(n,dp)/real(n-1,dp)))
    if (doust%status==qf_ok) smile=make_noarb_sabr_smile(table,f,t,doust%model)
    print '(a)', 'side,strike,doust_price,doust_iv,doust_price_status,doust_iv_status,hagan_price,hagan_iv'
    do i=1,nq
        read(u,*,iostat=st) side,k
        if (st/=0) error stop 'Expected SIDE QUERY_STRIKE'
        if (side/=qf_call.and.side/=qf_put) error stop 'Invalid option side'
        q=noarb_sabr_price(smile,side,k,df)
        v=ieee_value(0._dp,ieee_quiet_nan)
        if (hagan%status==qf_ok) v=sabr_lognormal_vol(f,k,t,hagan%model)
        p=ieee_value(0._dp,ieee_quiet_nan)
        if (ieee_is_finite(v)) p=black_price(side,f,k,df,v*sqrt(t))
        print '(i0,3(a,es24.16e3),2(a,i0),2(a,es24.16e3))', &
            side,',',k,',',q%price,',',q%implied_vol,',',q%status,',',q%iv_status,',',p,',',v
    end do
    close(u)
    if (doust%status/=qf_ok.or.hagan%status/=qf_ok) stop 2
contains
    subroutine report(name,fit,weighted_rms)
        character(*), intent(in) :: name
        type(sabr_fit_result), intent(in) :: fit
        real(dp), intent(in) :: weighted_rms
        print '(a,3(a,i0),6(a,es24.16e3))','# '//name,',',fit%status,',',fit%rank,',',merge(1,0,fit%at_bound), &
            ',',fit%model%alpha,',',fit%model%nu,',',fit%model%rho,',',fit%rms,',',weighted_rms,',',fit%max_error
    end subroutine
end program

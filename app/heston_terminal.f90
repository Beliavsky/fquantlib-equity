program heston_terminal
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,status_name
    use qf_heston, only: heston_parameters,heston_terminal_result,heston_quantile_result, &
        heston_terminal_law,heston_terminal_quantile
    implicit none
    type(heston_parameters) :: model
    type(heston_terminal_result) :: law
    type(heston_quantile_result) :: quantile
    character(4096) :: path
    integer :: u,st,n,i,mode,status
    real(dp) :: f,t,query,log_spot,spot,cdf,pdf_log,pdf_spot,error,nan
    logical :: atom,ok
    if (command_argument_count()/=1) error stop 'Usage: heston_terminal PANEL_FILE'
    call get_command_argument(1,path,status=st)
    if (st/=0) error stop 'Invalid panel filename'
    open(newunit=u,file=trim(path),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open Heston terminal panel'
    read(u,*,iostat=st) n
    if (st/=0) error stop 'Expected number of cases'
    if (n<1.or.n>8192) error stop 'Invalid case count'
    print '(a)', 'case,mode,input,log_spot,spot,cdf,log_density,spot_density,probability_error,atom,status'
    ok=.true.
    nan=ieee_value(0._dp,ieee_quiet_nan)
    do i=1,n
        read(u,*,iostat=st) mode,query,f,t,model%v0,model%kappa,model%theta,model%sigma,model%rho
        if (st/=0) error stop 'Expected MODE QUERY FORWARD YEARS V0 KAPPA THETA VOL_OF_VOL RHO'
        log_spot=nan
        spot=nan
        cdf=nan
        pdf_log=nan
        pdf_spot=nan
        error=nan
        if (mode==0) then
            if (.not.ieee_is_finite(query)) error stop 'Nonfinite spot threshold'
            if (query<=0) error stop 'Expected positive cutoff'
            spot=query
            log_spot=log(spot)
            law=heston_terminal_law(log_spot,f,t,model)
            cdf=law%cdf
            pdf_log=law%log_density
            pdf_spot=law%spot_density
            atom=law%atom
            status=law%status
            error=law%cdf_error
        else if (mode==1) then
            quantile=heston_terminal_quantile(query,f,t,model)
            spot=quantile%spot
            log_spot=quantile%log_spot
            atom=quantile%atom
            status=quantile%status
            error=quantile%probability_error
        else
            error stop 'Expected mode 0 (distribution) or 1 (quantile)'
        end if
        print '(i0,a,i0,7(a,es23.15e3),a,i0,2a)',i,',',mode,',',query,',',log_spot,',',spot,',', &
            cdf,',',pdf_log,',',pdf_spot,',',error,',',merge(1,0,atom),',',status_name(status)
        ok=ok.and.status==qf_ok
    end do
    close(u)
    if (.not.ok) stop 2
end program

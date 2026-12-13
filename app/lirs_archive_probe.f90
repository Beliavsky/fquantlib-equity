program lirs_archive_probe
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,qf_expired,qf_ill_conditioned,iv_result,lirs_iv_result, &
        bsm_implied_vol,bsm_implied_vol_lirs
    implicit none
    real(dp), allocatable :: v(:,:)
    integer, allocatable :: side(:)
    type(iv_result), allocatable :: brent(:)
    type(lirs_iv_result), allocatable :: lirs(:)
    character(1024) :: path,arg,line
    character :: cp
    integer :: n,repeats,u,ios,i,j,mode,nb,na,status_count(0:7),mismatches,ncomp,n_comp_ill,paired_values
    integer(int64) :: tick,start,stamp,hz
    real(dp) :: elapsed(2),max_diff,max_ill,max_error(2),sink
    if(command_argument_count()/=3) error stop 'usage: lirs_archive_probe INPUT.csv ROWS REPEATS'
    call get_command_argument(1,path)
    call get_command_argument(2,arg)
    read(arg,*,iostat=ios)n
    if(ios/=0)error stop 'invalid row count'
    if(n<1.or.n>10000000)error stop 'row count out of range'
    call get_command_argument(3,arg)
    read(arg,*,iostat=ios)repeats
    if(ios/=0)error stop 'invalid repeat count'
    if(repeats<1.or.repeats>100)error stop 'repeat count out of range'
    allocate(v(6,n),side(n),brent(n),lirs(n))
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,'(a)') line
    if(trim(line)/='side,spot,strike,years,rate,dividend_yield,price')error stop 'unexpected header'
    do i=1,n
        read(u,*,iostat=ios) cp,v(:,i)
        if(ios/=0)error stop 'missing or invalid quote'
        if(cp/='C'.and.cp/='P')error stop 'invalid side'
        side(i)=merge(qf_call,qf_put,cp=='C')
    end do
    read(u,'(a)',iostat=ios) line
    if(ios>=0)error stop 'unexpected extra rows'
    close(u)
    elapsed=0
    sink=0
    call system_clock(count_rate=hz)
    do j=1,repeats
        do mode=mod(j,2),1+mod(j,2)
            call system_clock(start)
            if(mod(mode,2)==0)then
                brent=bsm_implied_vol(side,v(1,:),v(2,:),v(3,:),v(4,:),v(5,:),v(6,:))
            else
                lirs=bsm_implied_vol_lirs(side,v(1,:),v(2,:),v(3,:),v(4,:),v(5,:),v(6,:))
            end if
            call system_clock(stamp)
            tick=stamp-start
            elapsed(1+mod(mode,2))=elapsed(1+mod(mode,2))+real(tick,dp)/hz
            if(mod(mode,2)==0)then
                sink=sink+sum(brent%vol,mask=brent%status==qf_ok)
            else
                sink=sink+sum(lirs%iv%vol,mask=lirs%iv%status==qf_ok)
            end if
        end do
    end do
    if(sink<0)error stop 'invalid cumulative volatility'
    status_count=0
    nb=0
    na=0
    mismatches=0
    ncomp=0
    n_comp_ill=0
    paired_values=0
    max_diff=0
    max_ill=0
    max_error=0
    do i=1,n
        status_count(brent(i)%status)=status_count(brent(i)%status)+1
        if(brent(i)%status/=lirs(i)%iv%status)mismatches=mismatches+1
        if(lirs(i)%used_brent)then
            nb=nb+1
        else if(ieee_is_finite(lirs(i)%iv%vol))then
            if(lirs(i)%iv%vol>0)na=na+1
        end if
        if(brent(i)%status/=lirs(i)%iv%status)cycle
        if(brent(i)%status/=qf_ok.and.brent(i)%status/=qf_ill_conditioned)cycle
        if(.not.ieee_is_finite(brent(i)%vol).or..not.ieee_is_finite(lirs(i)%iv%vol))cycle
        paired_values=paired_values+1
        if(brent(i)%status==qf_ok)then
            ncomp=ncomp+1
            max_diff=max(max_diff,abs(brent(i)%vol-lirs(i)%iv%vol))
            max_error=max(max_error,abs([brent(i)%price_error,lirs(i)%iv%price_error]))
        else
            n_comp_ill=n_comp_ill+1
            max_ill=max(max_ill,abs(brent(i)%vol-lirs(i)%iv%vol))
        end if
    end do
    print '(a)', 'quotes,fast,brent_fallback,skipped,mismatches,usable,ill_finite,paired_values,'// &
        'invalid,outside_bounds,at_lower,at_upper,ill_conditioned,no_convergence,expired,'// &
        'max_iv_gap,max_ill_iv_gap,max_brent_reprice,max_lirs_reprice,brent_sec,lirs_sec'
    print '(15(i0,a),5(es24.16,a),es24.16)', &
        n,',',na,',',nb,',',n-na-nb,',',mismatches,',',ncomp,',',n_comp_ill,',',paired_values,',', &
        status_count(1),',',status_count(2),',',status_count(3),',',status_count(4),',', &
        status_count(5),',',status_count(6),',',status_count(qf_expired),',', &
        max_diff,',',max_ill,',',max_error(1),',',max_error(2),',',elapsed(1)/repeats,',',elapsed(2)/repeats
end program lirs_archive_probe

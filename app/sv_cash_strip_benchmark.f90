program sv_cash_strip_benchmark
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,bates_jumps
    use qf_heston_fd, only: heston_fd_result,heston_fd_price,heston_fd_price_strip,sv_greeks_ok
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_bates_fd, only: bates_fd_price,bates_fd_price_strip
    implicit none
    integer, parameter :: n=50
    real(dp), parameter :: spot=100._dp,t=.25_dp,r=.04_dp,q=.015_dp
    type(heston_parameters), parameter :: model=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(bates_jumps), parameter :: jumps=bates_jumps(.55_dp,-.12_dp,.23_dp)
    real(dp) :: strikes(n),before,after,tscalar,tstrip,ep,ed,eg
    type(heston_fd_result) :: scalar(n,2),strip(n,2)
    integer :: i,j,mode,side,n_clean,n_flag,nx,nv,nt,ig,jg
    character(12) :: arg
    type(cash_dividends) :: cash
    integer :: status
    nx=128
    nv=44
    nt=120
    if (command_argument_count()>0) then
        if (command_argument_count()/=1) error stop 'Usage: sv_cash_strip_benchmark [--fine]'
        call get_command_argument(1,arg)
        if (arg/='--fine') error stop 'Usage: sv_cash_strip_benchmark [--fine]'
        nx=256
        nv=72
        nt=240
    end if
    call make_cash_dividends([1._dp/365,.15_dp],[6._dp,2._dp],cash,status)
    if (status/=qf_ok) error stop 'Invalid benchmark dividends'
    do i=1,n
        strikes(i)=80+46._dp*(i-1)/(n-1)
    end do
    print '(a)', 'model,contracts,individual_seconds,shared_seconds,speedup,max_price_diff,'// &
                 'max_delta_diff,max_gamma_diff,smooth,flagged_or_unavailable,gamma_worst_strike,gamma_worst_side'
    do mode=1,2
        call cpu_time(before)
        do j=1,2
            side=2*j-3
            if (mode==1) then
                scalar(:,j)=heston_fd_price(side,spot,strikes,t,r,q,model,.true.,nx,nv,nt,dividends=cash)
            else
                scalar(:,j)=bates_fd_price(side,spot,strikes,t,r,q,model,jumps,.true.,nx,nv,nt,jump_order=16,dividends=cash)
            end if
        end do
        call cpu_time(after)
        tscalar=after-before
        call cpu_time(before)
        do j=1,2
            side=2*j-3
            if (mode==1) then
                call heston_fd_price_strip(side,spot,strikes,t,r,q,model,strip(:,j),.true.,nx,nv,nt,dividends=cash)
            else
                call bates_fd_price_strip(side,spot,strikes,t,r,q,model,jumps,strip(:,j),.true.,nx,nv,nt,&
                                          jump_order=16,dividends=cash)
            end if
        end do
        call cpu_time(after)
        tstrip=after-before
        if (any(scalar%status/=qf_ok) .or. any(strip%status/=qf_ok)) error stop 'Benchmark contract failed'
        ep=maxval(abs(scalar%price-strip%price))
        ed=0
        eg=0
        n_clean=0
        ig=1
        jg=1
        do j=1,2
            do i=1,n
                if (scalar(i,j)%greeks_status/=sv_greeks_ok .or. strip(i,j)%greeks_status/=sv_greeks_ok) cycle
                if (.not. all(ieee_is_finite([scalar(i,j)%delta,scalar(i,j)%gamma,strip(i,j)%delta,strip(i,j)%gamma]))) &
                    error stop 'Nonfinite smooth Greeks'
                ed=max(ed,abs(scalar(i,j)%delta-strip(i,j)%delta))
                if (abs(scalar(i,j)%gamma-strip(i,j)%gamma)>eg) then
                    eg=abs(scalar(i,j)%gamma-strip(i,j)%gamma)
                    ig=i
                    jg=j
                end if
                n_clean=n_clean+1
            end do
        end do
        n_flag=2*n-n_clean
        print '(a,a,i0,6(a,g0),2(a,i0),a,f12.6,a,i0)',trim(merge('Heston','Bates ',mode==1)),',',2*n, &
            ',',tscalar,',',tstrip,',',tscalar/max(tiny(tstrip),tstrip),',',ep,',',ed,',',eg,&
            ',',n_clean,',',n_flag,',',strikes(ig),',',2*jg-3
    end do
end program sv_cash_strip_benchmark

program lirs_benchmark
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,iv_result,lirs_iv_result,black_price,bsm_implied_vol,bsm_implied_vol_lirs
    implicit none
    integer, parameter :: n=1201, repeats=20, trials=3
    real(dp), parameter :: tenor(8)=[1._dp/365,7._dp/365,30._dp/365,.25_dp,.5_dp,1._dp,2._dp,5._dp]
    real(dp) :: t(n),k(n),price(n),gen(n),df,spot,vol,ratio,baseline(trials),accelerated(trials),stat(2),sum_vol(2)
    real(dp) :: max_diff, max_gen, start, finish
    integer :: side(n),i,trial,j,good,solved,fallback,iterations,n_used,n_mismatch
    logical :: wide
    type(iv_result) :: b(n)
    type(lirs_iv_result) :: l(n)
    spot=100
    do j=1,2
        wide=j==2
        do i=1,n
            t(i)=tenor(1+mod(i-1,8))
            df=exp(-.025_dp*t(i))
            vol=.12_dp+.05_dp*mod((i-1)/8,7)
            ratio=-.22_dp+.44_dp*real(mod(i*41,n),dp)/(n-1)
            if (wide) ratio=3*ratio
            k(i)=spot*exp(ratio+.015_dp*t(i))
            side(i)=merge(qf_call,qf_put,ratio>=0)
            if (mod(i,7)==0) side(i)=-side(i)
            gen(i)=vol
            price(i)=black_price(side(i),spot*exp(.015_dp*t(i)),k(i),df,vol*sqrt(t(i)))
        end do
        b=bsm_implied_vol(side,spot,k,t,.025_dp,.01_dp,price)
        l=bsm_implied_vol_lirs(side,spot,k,t,.025_dp,.01_dp,price)
        good=0
        solved=0
        fallback=0
        iterations=0
        n_used=0
        n_mismatch=0
        max_diff=0
        max_gen=0
        do i=1,n
            if (b(i)%status/=l(i)%iv%status) n_mismatch=n_mismatch+1
            if (l(i)%used_brent) fallback=fallback+1
            if (ieee_is_finite(b(i)%vol)) then
                if (b(i)%vol>0) then
                    solved=solved+1
                    if (.not.l(i)%used_brent) then
                        n_used=n_used+1
                        iterations=iterations+l(i)%iterations
                    end if
                end if
            end if
            if (b(i)%status/=qf_ok.or.l(i)%iv%status/=qf_ok) cycle
            good=good+1
            max_diff=max(max_diff,abs(b(i)%vol-l(i)%iv%vol))
            max_gen=max(max_gen,abs(l(i)%iv%vol-gen(i)))
        end do
        sum_vol=0
        do trial=1,trials
            call cpu_time(start)
            do i=1,repeats
                b=bsm_implied_vol(side,spot,k,t,.025_dp,.01_dp,price)
                sum_vol(1)=sum_vol(1)+sum(b%vol,mask=b%status==qf_ok)
            end do
            call cpu_time(finish)
            baseline(trial)=finish-start
            call cpu_time(start)
            do i=1,repeats
                l=bsm_implied_vol_lirs(side,spot,k,t,.025_dp,.01_dp,price)
                sum_vol(2)=sum_vol(2)+sum(l%iv%vol,mask=l%iv%status==qf_ok)
            end do
            call cpu_time(finish)
            accelerated(trial)=finish-start
        end do
        stat=[sum(baseline),sum(accelerated)]/(repeats*trials)
        if (sum_vol(1)<1 .or. sum_vol(2)<1) error stop 'benchmark not exercised'
        print '(a,l1,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)', 'wide=',wide,',rows=',n,',interior=',solved, &
            ',ok=',good,',used_brent=',fallback,',iterations=',iterations,',status_diffs=',n_mismatch
        print '(a,es13.5,a,es13.5,a,f8.4)', 'max_vol_vs_brent=',max_diff,',max_vol_vs_input=',max_gen, &
            ',mean_fast_iterations=',real(iterations,dp)/max(1,n_used)
        print '(a,f10.3,a,f10.3,a,f8.3)','brent_ms_per_chain=',stat(1)*1000,',lirs_ms_per_chain=',stat(2)*1000, &
            ',brent_over_lirs=',stat(1)/stat(2)
    end do
end program lirs_benchmark

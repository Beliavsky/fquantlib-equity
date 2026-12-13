program test_escrowed_dividend
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,bsm_result,bsm_price_greeks,black_price
    use qf_fd, only: fd_result,finite_difference_price,cash_dividends,make_cash_dividends, &
        exercise_schedule,make_exercise_schedule
    use qf_fd_iv, only: fd_iv_result,fd_implied_vol,fd_implied_vol_batch
    use qf_discount, only: forward_path,discount_curve,make_discount_curve
    use qf_curve_fd, only: curve_fd_price,curve_fd_iv
    use qf_dates, only: iso_day
    implicit none
    type(cash_dividends) :: cash,zero,large
    type(fd_result) :: v,w,a,b
    type(fd_iv_result) :: iv,ivb(2)
    type(bsm_result) :: exact
    type(exercise_schedule) :: decision
    type(forward_path) :: path,yields
    type(discount_curve) :: dated,div_curve
    real(dp) :: risky,df,yf,p,quotes(2),err
    real(dp), parameter :: t=1._dp,r=.05_dp,q=.02_dp,sigma=.24_dp,s=100._dp,k=97._dp
    integer :: status,side,base
    call make_cash_dividends([.3_dp,.7_dp],[6._dp,9._dp],cash,status)
    call must(status==qf_ok,'cash schedule')
    call make_cash_dividends([.3_dp],[0._dp],zero,status)
    call make_cash_dividends([.3_dp],[150._dp],large,status)
    v=finite_difference_price(qf_call,s,k,t,r,q,sigma,320,400,dividends=zero,escrowed=.true.)
    w=finite_difference_price(qf_call,s,k,t,r,q,sigma,320,400)
    call must(v%price==w%price.and.v%delta==w%delta.and.v%gamma==w%gamma,'zero cash identity')
    v=finite_difference_price(qf_put,s,k,t,r,q,sigma,320,400,dividends=large,escrowed=.true.)
    call must(v%status==qf_invalid,'nonpositive risky asset rejected')
    risky=s-6*exp(-(r-q)*.3_dp)-9*exp(-(r-q)*.7_dp)
    do side=qf_put,qf_call,2
        v=finite_difference_price(side,s,k,t,r,q,sigma,1200,1600,american=.false.,dividends=cash, &
            concentrated=.true.,escrowed=.true.)
        exact=bsm_price_greeks(side,risky,k,t,r,q,sigma)
        call must(v%status==qf_ok,'European status')
        call near(v%price,exact%price,.003_dp,'European analytic price')
        call near(v%delta,exact%delta,.001_dp,'European delta on full spot')
        call near(v%gamma,exact%gamma,.0003_dp,'European gamma on full spot')
        a=finite_difference_price(side,s,k,t,r,q,0._dp,200,300,dividends=cash,escrowed=.true.)
        b=finite_difference_price(side,s,k,t,r,q,0._dp,200,300,dividends=cash)
        call near(a%price,b%price,1.e-12_dp,'deterministic American paths coincide')
    end do
    call make_exercise_schedule([.30_dp],decision,status)
    v=finite_difference_price(qf_call,s,85._dp,t,r,q,sigma,1000,1000,dividends=cash, &
        exercise=decision,concentrated=.true.,escrowed=.true.)
    a=finite_difference_price(qf_call,s,85._dp,t,r,q,sigma,1000,1000,dividends=cash, &
        concentrated=.true.,escrowed=.true.)
    b=finite_difference_price(qf_call,s,85._dp,t,r,q,sigma,1000,1000,dividends=cash, &
        american=.false.,concentrated=.true.,escrowed=.true.)
    call must(v%status==qf_ok.and.a%status==qf_ok,'early exercise statuses')
    call must(b%price<v%price.and.v%price<a%price,'exercise ordering')
    w=finite_difference_price(qf_call,s,85._dp,t,r,q,sigma,1000,1000,dividends=cash, &
        exercise=decision,concentrated=.true.,escrowed=.true.,exercise_before_cash=.false.)
    call must(w%status==qf_ok.and.w%price<v%price,'optional post-cash exercise')
    v=finite_difference_price(qf_put,s,k,t,r,q,sigma,320,480,dividends=cash,concentrated=.true.,escrowed=.true.)
    iv=fd_implied_vol(qf_put,s,k,t,r,q,v%price,320,480,dividends=cash,max_vol=.6_dp,concentrated=.true.,escrowed=.true.)
    call must(iv%status==qf_ok,'American IV status')
    call near(iv%vol,sigma,1.e-6_dp,'American IV recovered')
    w=finite_difference_price(qf_put,s,k,t,r,q,sigma+.01_dp,320,480,dividends=cash,concentrated=.true.,escrowed=.true.)
    quotes=[v%price,w%price]
    call fd_implied_vol_batch(qf_put,s,k,t,r,q,quotes,320,480,ivb,dividends=cash, &
        max_vol=.6_dp,concentrated=.true.,escrowed=.true.)
    call must(all(ivb%status==qf_ok),'escrowed IV batch statuses')
    call near(ivb(2)%vol,sigma+.01_dp,1.e-6_dp,'escrowed IV batch')

    path=forward_path([.5_dp,1._dp],[.02_dp,.08_dp])
    yields=forward_path([.4_dp,1._dp],[.04_dp,.015_dp])
    df=exp(-.05_dp)
    yf=exp(-.025_dp)
    risky=s-6*exp(-(.02_dp-.04_dp)*.3_dp)-9*exp(-(.02_dp*.5_dp+.08_dp*.2_dp-.04_dp*.4_dp-.015_dp*.3_dp))
    p=black_price(qf_call,risky*yf/df,k,df,sigma)
    v=finite_difference_price(qf_call,s,k,t,r,q,sigma,1100,1200,american=.false.,dividends=cash, &
        rate_path=path,yield_path=yields,concentrated=.true.,escrowed=.true.)
    call near(v%price,p,.003_dp,'dated carry at both dividend dates')
    base=iso_day('2025-01-01')
    call make_discount_curve(base,[base+73,base+365],exp(-[.004_dp,.052_dp]),dated,status)
    call must(status==qf_ok,'dated curve constructor')
    call make_discount_curve(base,[base+146,base+365],exp(-[.016_dp,.025_dp]),div_curve,status)
    call must(status==qf_ok,'dividend curve constructor')
    a=curve_fd_price(qf_put,s,k,base+365,div_curve,sigma,dated,320,480,dividends=cash,concentrated=.true.,escrowed=.true.)
    iv=curve_fd_iv(qf_put,s,k,base+365,div_curve,a%price,dated,320,480,dividends=cash, &
        max_vol=.6_dp,concentrated=.true.,escrowed=.true.)
    call must(a%status==qf_ok.and.iv%status==qf_ok,'dated prices/IV statuses')
    call near(iv%vol,sigma,1.e-6_dp,'dated IV')
    err=abs(v%price-p)
    print '(a,es13.4)', 'Escrowed dividend checks passed; dated analytic price error ',err
contains
    subroutine must(ok,label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (.not. ok) error stop label
    end subroutine
    subroutine near(x,y,tol,label)
        real(dp), intent(in) :: x,y,tol
        character(*), intent(in) :: label
        if (.not.(abs(x-y)<=tol)) then
            print *, x,y,tol
            error stop label
        end if
    end subroutine
end program

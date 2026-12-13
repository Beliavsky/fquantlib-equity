program test_hybrid_hw_path
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_bsm_hull_white, only: bsm_hw_price,bsm_hw_result,bsm_hw_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model,hybrid_hw_state,hybrid_hw_step,hybrid_hw_path, &
        hybrid_hw_mc_result,hybrid_hw_european_strip
    use qf_heston_hw_mc, only: heston_hw_mc_result,heston_hw_mc_strip
    implicit none
    type(hybrid_hw_model) :: m
    type(hybrid_hw_state) :: out,path(5),again(5)
    type(hybrid_hw_mc_result) :: raw(6),raw_coarse(6)
    type(heston_hw_mc_result) :: ref_mc(6,3)
    type(bsm_hw_result) :: black
    real(dp), parameter :: dates(5)=[0._dp,.25_dp,1._dp,1.6_dp,2._dp]
    real(dp), parameter :: k(6)=[80._dp,100._dp,120._dp,80._dp,100._dp,120._dp]
    real(dp), parameter :: rho(3)=[-.6_dp,0._dp,.6_dp]
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp) :: t,h,S,v,r,z(3),ref(4),delta(4),maximum(4),std_error,analytic_f
    real(dp) :: worst,step_gap,stepsize,mid_mean(2),mid_m2(2),sample(2),d(2)
    integer :: n,u,ios,i,j

    open(newunit=u,file='fixtures/hybrid_hw_step.csv',status='old',action='read')
    read(u,*)
    n=0
    maximum=0
    do
        read(u,*,iostat=ios) m%forward_time,t,h,S,v,r,m%risk_free,m%dividend_yield, &
            m%rates%mean_reversion,m%rates%rate_vol,m%equity%kappa,m%equity%theta,m%equity%sigma, &
            m%equity%rho,m%stock_rate_correlation,z,ref
        if (is_iostat_end(ios)) exit
        if (ios/=0) error stop 'fixture read'
        out=hybrid_hw_step(S,v,r,t,h,m,z(1),z(2),z(3))
        if (out%status/=qf_ok) error stop 'fixture step status'
        delta=abs(ref-[out%spot,out%variance,out%short_rate,out%inverse_numeraire])
        maximum=max(maximum,delta)
        n=n+1
    end do
    close(u)
    print '(a,i0,a,4es13.5)', 'Source windows: ',n,' max spot/variance/rate/weight error: ',maximum
    if (n/=72 .or. any(maximum>[2.e-8_dp,1.e-13_dp,2.e-10_dp,2.e-10_dp])) error stop 'source step comparison'

    m=hybrid_hw_model(heston_parameters(.04_dp,1.2_dp,.04_dp,0._dp,-.3_dp), &
        heston_hw_rate_parameters(0._dp,0._dp),.03_dp,.01_dp,.6_dp,2._dp)
    out=hybrid_hw_step(100._dp,.04_dp,.03_dp,0._dp,2._dp,m,.25_dp,.1_dp,-.6_dp)
    if (out%status/=qf_ok .or. abs(out%spot-100*exp(.2_dp*sqrt(2._dp)*.25_dp))>1.e-12_dp) &
        error stop 'zero rate vol and mean reversion'
    if (abs(out%inverse_numeraire-exp(-.06_dp))>1.e-14_dp .or. abs(out%short_rate-.03_dp)>1.e-14_dp) &
        error stop 'deterministic rate state'
    m%rates%rate_vol=.018_dp
    call hybrid_hw_european_strip(side,100._dp,k,m,65536,8,17,raw)
    if (any(raw%status/=qf_ok)) error stop 'zero mean reversion path'
    do i=1,6
        black=bsm_hw_price(side(i),100._dp,k(i),2._dp,.03_dp,.01_dp,bsm_hw_parameters(.2_dp,0._dp,.018_dp,.6_dp))
        if (black%status/=qf_ok .or. abs(raw(i)%price-black%price)>4*raw(i)%standard_error) error stop 'constant vol limit'
    end do

    ! Intermediate exercise-date cash-flow weights: price a unit bond
    ! and one share delivered at year 1 using a year-2 forward numeraire.
    mid_mean=0
    mid_m2=0
    do i=1,16384
        call hybrid_hw_path(100._dp,dates,m,87,i,path)
        if (any(path%status/=qf_ok)) error stop 'intermediate numeraire paths'
        sample=path(3)%inverse_numeraire*[1._dp,path(3)%spot]
        d=sample-mid_mean
        mid_mean=mid_mean+d/i
        mid_m2=mid_m2+d*(sample-mid_mean)
    end do
    if (any(abs(mid_mean-[exp(-.03_dp),100*exp(-.01_dp)])>4*sqrt(mid_m2/(16384._dp*16383)))) &
        error stop 'intermediate numeraire bond or prepaid stock martingale'

    m%equity=heston_parameters(.05_dp,.3_dp,.05_dp,.60_dp,-.3_dp)
    m%rates=heston_hw_rate_parameters(.01_dp,.01_dp)
    m%risk_free=.02_dp
    m%dividend_yield=0
    m%stock_rate_correlation=-.6_dp
    call hybrid_hw_path(100._dp,dates,m,17,3,path)
    call hybrid_hw_path(100._dp,dates,m,17,3,again)
    if (any(path%status/=qf_ok) .or. any(path%spot/=again%spot) .or. any(path%short_rate/=again%short_rate)) &
        error stop 'path reproducibility'
    if (path(1)%inverse_numeraire/=1 .or. abs(path(5)%inverse_numeraire-exp(-.04_dp))>1.e-14_dp) &
        error stop 'normalized numeraire boundaries'
    m%stock_rate_correlation=-.99_dp
    call hybrid_hw_path(100._dp,dates,m,17,3,again)
    if (any(again%status/=qf_invalid)) error stop 'non PSD correlation'

    m%forward_time=10
    call heston_hw_mc_strip(side,100._dp,k,10._dp,.02_dp,0._dp,m%equity,m%rates,rho,32768,512,11,ref_mc)
    if (any(ref_mc%status/=qf_ok)) error stop 'comparison simulation'
    analytic_f=100*exp(.2_dp)
    worst=0
    step_gap=0
    do j=1,size(rho)
        m%stock_rate_correlation=rho(j)
        call hybrid_hw_european_strip(side,100._dp,k,m,65536,256,42,raw)
        call hybrid_hw_european_strip(side,100._dp,k,m,32768,128,42,raw_coarse)
        if (any(raw%status/=qf_ok) .or. any(raw_coarse%status/=qf_ok)) error stop 'three-state simulation'
        if (abs(raw(1)%forward_spot_mean-analytic_f)>4*raw(1)%forward_spot_se+.05_dp) error stop 'forward martingale'
        do i=1,size(k)
            std_error=sqrt(raw(i)%standard_error**2+ref_mc(i,j)%standard_error**2)
            stepsize=abs(raw(i)%price-raw_coarse(i)%price)
            step_gap=max(step_gap,stepsize)
            worst=max(worst,abs(raw(i)%price-ref_mc(i,j)%price)/std_error)
            if (abs(raw(i)%price-ref_mc(i,j)%price)>4*std_error+.05_dp) error stop 'conditioned strip comparison'
        end do
        print '(a,f6.2,a,3f13.6)', 'rho=',rho(j),' ATM path / conditioned / combined SE: ',raw(2)%price, &
            ref_mc(2,j)%price,sqrt(raw(2)%standard_error**2+ref_mc(2,j)%standard_error**2)
    end do
    print '(a,2f12.6)', 'Worst combined SE units and max coarse/fine price difference: ',worst,step_gap
end program test_hybrid_hw_path

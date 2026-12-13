program test_heston_mc
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,black_price
    use qf_heston, only: heston_parameters,heston_result,heston_price
    use qf_heston_mc, only: heston_step_result,heston_mc_result,heston_qe_step,heston_european_mc, &
        qe_quadratic,qe_exponential,qe_zero_atom
    implicit none
    type(heston_parameters) :: model,det
    type(heston_step_result) :: step(3),edge
    type(heston_mc_result) :: value,repeat,coarse
    type(heston_result) :: analytical
    real(dp) :: iv,expected,t,c,sd,max_gap,ztol
    integer :: i,side
    model=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
    step=heston_qe_step(100._dp,[.032_dp,.001_dp,.001_dp],[.05_dp,.25_dp,.25_dp],.03_dp,.012_dp,model, &
        .25_dp,[-.7_dp,-.5_dp,1.5_dp])
    if (any(step%status/=qf_ok)) error stop 'QE fixture failure'
    if (any(step%branch/=[qe_quadratic,qe_zero_atom,qe_exponential])) error stop 'QE branch selection'
    if (maxval(abs(step%spot-[102.898151731695_dp,102.821591408438_dp,95.810596690396_dp]))>2.e-11_dp) &
        error stop 'QE spot fixture'
    if (maxval(abs(step%variance-[.0164673824661_dp,0._dp,.0517057477466_dp]))>8.e-14_dp) &
        error stop 'QE variance fixture'
    edge=heston_qe_step(100._dp,.2_dp,0._dp,.02_dp,.01_dp,model,0._dp,0._dp)
    if (edge%status/=qf_ok .or. edge%spot/=100 .or. edge%variance/=.2_dp) error stop 'identity step'
    edge=heston_qe_step(100._dp,10._dp,10._dp,0._dp,0._dp, &
        heston_parameters(10._dp,8._dp,10._dp,4._dp,.9_dp),0._dp,0._dp)
    if (edge%status/=qf_no_convergence) error stop 'QE martingale moment guard'

    det=heston_parameters(.02_dp,1.2_dp,.08_dp,0._dp,.68_dp)
    t=.8_dp
    c=exp(-det%kappa*t)
    iv=det%theta*t+(det%v0-det%theta)*(1-c)/det%kappa
    sd=sqrt(iv)
    edge=heston_qe_step(100._dp,det%v0,t,.05_dp,.01_dp,det,.24_dp,-.55_dp)
    expected=100*exp(.04_dp*t-.5_dp*iv+sd*.24_dp)
    if (edge%status/=qf_ok .or. abs(edge%spot-expected)>2.e-12_dp) error stop 'variance limit step'
    value=heston_european_mc(qf_call,100._dp,101._dp,t,.05_dp,.01_dp,det)
    expected=black_price(qf_call,100*exp(.04_dp*t),101._dp,exp(-.05_dp*t),sd)
    if (value%status/=qf_ok .or. abs(value%price-expected)>2.e-12_dp .or. value%paths/=0) &
        error stop 'deterministic price shortcut'
    det=heston_parameters(0._dp,0._dp,.08_dp,1._dp,.68_dp)
    edge=heston_qe_step(100._dp,0._dp,t,.05_dp,.01_dp,det,.24_dp,-.55_dp)
    if (edge%status/=qf_ok .or. abs(edge%spot-100*exp(.04_dp*t))>2.e-12_dp .or. edge%variance/=0) &
        error stop 'absorbed zero variance for kappa zero'
    ztol=ieee_value(0._dp,ieee_quiet_nan)
    value=heston_european_mc(qf_put,100._dp,101._dp,t,ztol,0._dp,model)
    if (value%status/=qf_invalid) error stop 'invalid MC market'
    value=heston_european_mc(qf_put,100._dp,101._dp,t,.02_dp,0._dp,model,steps=0)
    if (value%status/=qf_invalid) error stop 'invalid step count'

    ! Exact CIR moments and the mixed spot-variance moment from Ito.
    value=heston_european_mc(qf_call,100._dp,100._dp,.5_dp,.03_dp,.012_dp,model,131072,64,7)
    if (value%status/=qf_ok) error stop 'moment run failed'
    if (min(value%quadratic_steps,value%exponential_steps,value%zero_atoms)<=0) error stop 'unvisited QE branch'
    if (abs(value%normalized_spot_mean-1)>4*value%normalized_spot_se) error stop 'stock martingale'
    if (abs(value%variance_mean-.038544391050712_dp)>4*value%variance_se) error stop 'variance mean'
    if (abs(value%variance_variance-.002960550191224_dp)>1.e-4_dp) error stop 'variance variance'
    if (abs(value%mixed_mean-.033824044203098_dp)>4*value%mixed_se+8.e-5_dp) error stop 'stock variance moment'
    print '(a,4f13.8)', 'Heston MC spot, variance mean, var(variance), mixed: ', &
        value%normalized_spot_mean,value%variance_mean,value%variance_variance,value%mixed_mean
    max_gap=0
    do i=1,3
        select case (i)
        case (1)
            model=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
        case (2)
            model=heston_parameters(.04_dp,3._dp,.04_dp,.20_dp,-.40_dp)
        case (3)
            model=heston_parameters(.02_dp,.8_dp,.05_dp,.50_dp,.55_dp)
        end select
        side=merge(qf_put,qf_call,mod(i,2)==0)
        t=i*.35_dp
        analytical=heston_price(side,100._dp,100._dp,t,.035_dp,.014_dp,model)
        coarse=heston_european_mc(side,100._dp,100._dp,t,.035_dp,.014_dp,model,65536,8,20+i)
        value=heston_european_mc(side,100._dp,100._dp,t,.035_dp,.014_dp,model,65536,48,10+i)
        if (any([analytical%status,coarse%status,value%status]/=qf_ok)) error stop 'analytic comparison failed'
        if (abs(value%price-analytical%price)>4*value%standard_error+.025_dp) error stop 'Heston price witness'
        max_gap=max(max_gap,abs(value%price-analytical%price))
        print '(a,i0,5f12.7)', 'Heston MC grid case ',i,analytical%price,coarse%price,coarse%standard_error, &
            value%price,value%standard_error
    end do
    repeat=heston_european_mc(side,100._dp,100._dp,t,.035_dp,.014_dp,model,65536,48,10+i-1)
    if (repeat%status/=qf_ok .or. repeat%price/=value%price) error stop 'MC repeatability'
    print '(a,f11.7)', 'Heston MC max fine-grid analytic price gap: ',max_gap
end program test_heston_mc

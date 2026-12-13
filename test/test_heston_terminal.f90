program test_heston_terminal
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_heston, only: heston_parameters,heston_result,heston_terminal_result,heston_quantile_result, &
        heston_price,heston_terminal_law,heston_terminal_quantile
    use qf_tail_bounds, only: tail_quote,tail_bounds_result,risk_neutral_tail_bounds
    implicit none
    type(heston_parameters), parameter :: model=heston_parameters(.03_dp,1.4_dp,.055_dp,.72_dp,-.65_dp)
    real(dp), parameter :: t=.75_dp,f=103._dp,s=100._dp,df=.96_dp,yf=.9888_dp
    real(dp), parameter :: k(*)=[65._dp,85._dp,95._dp,103._dp,110._dp,120._dp,135._dp]
    real(dp), parameter :: c(*)=[.03139430779_dp,.11912390392_dp,.23075446531_dp,.40768238602_dp, &
        .65547192704_dp,.91468675826_dp,.98909040361_dp]
    real(dp), parameter :: d(*)=[.14674163445_dp,.65348855993_dp,1.50448493824_dp,3.05332509944_dp, &
         4.14579074816_dp,1.53868312682_dp,.18170138687_dp]
    real(dp), parameter :: ps(*)=[.001_dp,.01_dp,.05_dp,.5_dp,.95_dp,.99_dp,.999_dp]
    real(dp), parameter :: qs(*)=[30.12430914_dp,50.60342921_dp,71.69655391_dp,105.83771883_dp, &
        123.61357892_dp,135.70887360_dp,156.75406351_dp]
    real(dp), parameter :: h=.025_dp
    type(heston_terminal_result) :: p(size(k)), law
    type(heston_quantile_result) :: q(size(ps)), quant
    type(heston_result) :: at,low,high
    type(heston_parameters) :: other
    type(tail_quote) :: quotes(3)
    type(tail_bounds_result) :: bounds
    real(dp) :: r,y,m,x,v,delta,curve
    integer :: i,j
    p=heston_terminal_law(log(k),f,t,model)
    q=heston_terminal_quantile(ps,f,t,model)
    call must(all(p%status==qf_ok).and.all(q%status==qf_ok),'Elemental spot and quantile entries')
    call must(maxval(abs(p%cdf-c))<2.e-9_dp,'Riccati CDF')
    call must(maxval(abs(p%log_density-d))<1.e-8_dp,'Riccati log density')
    call must(maxval(abs(p%spot_density*k-p%log_density))<2.e-13_dp,'Log/spot density Jacobian')
    call must(maxval(abs(q%spot-qs))<.0001_dp,'Riccati spot quantiles')
    call must(maxval(abs(exp(q%log_spot)-q%spot))<2.e-12_dp,'Both quantile units')
    call must(all(q%probability_error<=1.e-9_dp),'Quantile probability tolerance')
    do j=1,size(q)
        law=heston_terminal_law(q(j)%log_spot,f,t,model)
        call must(law%status==qf_ok,'Inverse round trip status')
        call must(abs(law%cdf-ps(j))<2.e-9_dp,'Inverse round trip CDF')
    end do
    r=-log(df)/t
    y=-log(yf)/t
    do i=2,6,2
        at=heston_price(qf_call,s,k(i),t,r,y,model,tolerance=1.e-12_dp)
        low=heston_price(qf_call,s,k(i)-h,t,r,y,model,tolerance=1.e-12_dp)
        high=heston_price(qf_call,s,k(i)+h,t,r,y,model,tolerance=1.e-12_dp)
        call must(all([at%status,low%status,high%status]==qf_ok),'Option price check status')
        delta=1+(high%price-low%price)/(2*h*df)
        curve=((high%price-at%price)-(at%price-low%price))/(h*h*df)
        call must(abs(delta-p(i)%cdf)<4.e-7_dp,'CDF from strike derivative')
        call must(abs(curve-p(i)%spot_density)<3.e-7_dp,'Density from strike second derivative')
    end do
    do i=1,3
        x=93+i
        at=heston_price(qf_put,s,x,t,r,y,model,tolerance=1.e-12_dp)
        call must(at%status==qf_ok,'Quote fixture pricing')
        quotes(i)=tail_quote(qf_put,x,at%price-.005_dp,at%price+.005_dp)
    end do
    bounds=risk_neutral_tail_bounds(f,df,95._dp,quotes)
    call must(bounds%status==qf_ok,'Quote bounds status')
    call must(bounds%lower<=p(3)%cdf.and.p(3)%cdf<=bounds%upper,'Model probability inside quote-only bounds')
    call must(bounds%lower>.21_dp.and.bounds%upper<.25_dp,'Quote-only envelope diagnostic')
    print '(a,f10.6,a,f10.6,a,f10.6)', 'Heston CDF at 95: ',p(3)%cdf,'; quote bounds ',bounds%lower,' to ',bounds%upper

    other=model
    other%sigma=0
    v=other%theta*t+(other%v0-other%theta)*(1-exp(-other%kappa*t))/other%kappa
    m=log(f)-v/2
    law=heston_terminal_law(m,f,t,other)
    call must(law%status==qf_ok.and.law%evaluations==0.and.abs(law%cdf-.5_dp)<1.e-14_dp,'Deterministic variance CDF')
    call must(abs(law%log_density-1/sqrt(2*acos(-1._dp)*v))<5.e-14_dp,'Deterministic variance PDF')
    quant=heston_terminal_quantile(.5_dp,f,t,other)
    call must(quant%status==qf_ok.and.abs(quant%log_spot-m)<1.e-8_dp,'Deterministic variance median')
    law=heston_terminal_law(log(f),f,0._dp,model)
    call must(law%status==qf_ok.and.law%atom.and.law%cdf==1._dp.and.ieee_is_nan(law%log_density),'CDF atom includes tie')
    law=heston_terminal_law(log(f)-.001_dp,f,0._dp,model)
    call must(law%atom.and.law%cdf==0._dp,'CDF below atom')
    other=model
    other%v0=0
    other%kappa=0
    quant=heston_terminal_quantile(.5_dp,f,t,other)
    call must(quant%status==qf_ok.and.quant%atom.and.quant%spot==f,'Absorbed zero variance')
    law=heston_terminal_law(0._dp,f,t,heston_parameters(.04_dp,1._dp,.04_dp,1._dp,1._dp))
    call must(law%status==qf_invalid,'Reject correlation endpoint')
    quant=heston_terminal_quantile(0._dp,f,t,model)
    call must(quant%status==qf_invalid,'Reject infinite-tail probability')
    quant=heston_terminal_quantile(ieee_value(0._dp,ieee_quiet_nan),f,t,model)
    call must(quant%status==qf_invalid,'Reject nonfinite probability')
contains
    subroutine must(ok,label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (.not.ok) error stop label
    end subroutine
end program

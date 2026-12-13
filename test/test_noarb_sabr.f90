program test_noarb_sabr
    use qf_equity,only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_sabr,only: sabr_parameters
    use qf_sabr_smile,only: sabr_lognormal_vol
    use qf_noarb_sabr
    implicit none
    type(noarb_sabr_table) :: table
    type(noarb_sabr_smile) :: s
    type(noarb_sabr_info) :: info
    type(noarb_sabr_quote) :: call(3),put,z,atm
    type(sabr_parameters) :: p
    real(dp),parameter :: f=100._dp,t=2._dp,df=.97_dp
    real(dp) :: strikes(3),prices(3),iv_check
    integer :: status,i

    call load_noarb_sabr_table('data/noarb_sabr_absorption.txt',table,status)
    if (status/=qf_ok) error stop 'SABR data table missing or changed'
    p=sabr_parameters(2.4_dp,.5_dp,.75_dp,-.65_dp)
    s=make_noarb_sabr_smile(table,f,t,p)
    info=noarb_sabr_diagnostics(s)
    if (info%status/=qf_ok.or.abs(info%numerical_forward-f)>5.e-9_dp) error stop 'forward normalization'
    if (abs(info%absorption-.027991196691008_dp)>1.e-12_dp) error stop 'atom interpolation'
    if (abs(info%internal_forward-f)<1._dp) error stop 'test does not exercise forward correction'
    atm=noarb_sabr_price(s,qf_call,f,df)
    if (atm%status/=qf_ok.or.atm%iv_status/=qf_ok) error stop 'ATM status'
    if (abs(atm%price-14.4796066629_dp)>1.e-5_dp) error stop 'QuantLib reference'
    iv_check=black_price(qf_call,f,f,df,atm%implied_vol*sqrt(t))
    if (abs(iv_check-atm%price)>1.e-9_dp) error stop 'IV repricing'
    call=noarb_sabr_price(s,qf_call,[99.99_dp,100._dp,100.01_dp],df,.false.)
    if (abs((call(1)%price-call(3)%price)/.02_dp-atm%digital)>5.e-8_dp) error stop 'digital slope'
    if (abs((call(1)%price-2*call(2)%price+call(3)%price)/1.e-4_dp-atm%density)>4.e-8_dp) &
        error stop 'density curvature'
    put=noarb_sabr_price(s,qf_put,50._dp,df,.false.)
    z=noarb_sabr_price(s,qf_call,50._dp,df,.false.)
    if (abs(z%price-put%price-df*50)>1.e-12_dp.or.abs(z%digital+put%digital-df)>1.e-14_dp) error stop 'parity'
    z=noarb_sabr_price(s,qf_call,0._dp,df)
    put=noarb_sabr_price(s,qf_put,0._dp,df)
    if (z%price/=df*f.or.put%price/=0.or.abs(put%digital-df*info%absorption)>1.e-12_dp) error stop 'atom payoff'

    p=sabr_parameters(.4_dp*f**.65_dp,.35_dp,.8_dp,-.6_dp)
    s=make_noarb_sabr_smile(table,f,t,p)
    strikes=[10._dp,15._dp,20._dp]
    call=noarb_sabr_price(s,qf_call,strikes,1._dp,.false.)
    if (any(call%status/=qf_ok).or.minval(call%density)<0) error stop 'stress strip'
    if (abs(call(1)%price-2*call(2)%price+call(3)%price-.0456936721_dp)>1.e-6_dp) error stop 'wing butterfly'
    do i=1,3
        prices(i)=black_price(qf_call,f,strikes(i),1._dp,sabr_lognormal_vol(f,strikes(i),t,p)*sqrt(t))
    end do
    if (prices(1)-2*prices(2)+prices(3)>-.05_dp) error stop 'Hagan witness'

    p=sabr_parameters(.33_dp*f**.035_dp,.965_dp,.49_dp,-.4_dp)
    s=make_noarb_sabr_smile(table,f,4._dp,p)
    atm=noarb_sabr_price(s,qf_call,f,1._dp)
    if (atm%status/=qf_ok.or.abs(atm%price-36.14279775_dp)>2.e-5_dp) error stop 'large Bessel order'
    s=make_noarb_sabr_smile(table,f,t,sabr_parameters(2.4_dp,.5_dp,1.2_dp,-.6_dp))
    info=noarb_sabr_diagnostics(s)
    if (info%status/=qf_invalid) error stop 'out-of-domain vol-of-vol was accepted'
    print '(a)', 'No-arbitrage SABR: atom, matched forward, parity, IV, density, butterfly and limits passed.'
end program

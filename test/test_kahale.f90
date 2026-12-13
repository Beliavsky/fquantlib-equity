program test_kahale
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,black_price
    use qf_kahale, only: kahale_smile,kahale_quote,fit_kahale,kahale_price
    implicit none
    type(kahale_smile) :: s
    type(kahale_quote) :: c,p,a,b
    real(dp), parameter :: k(8)=[70._dp,80._dp,90._dp,100._dp,110._dp,120._dp,130._dp,145._dp]
    real(dp) :: call(8),x,old_d
    integer :: first,last,st,i
    call=black_price(qf_call,100._dp,k,1._dp,.2_dp)
    call fit_kahale(100._dp,k,call,s,first,last,st)
    if (st/=qf_ok.or.first/=1.or.last/=size(k)) error stop 'fit core'
    do i=first,last
        c=kahale_price(s,qf_call,k(i),1._dp,1._dp)
        if (c%status/=qf_ok.or.abs(c%price-call(i))>5.e-10_dp) error stop 'anchor equality'
    end do
    old_d=1
    do i=0,400
        x=.5_dp*i
        c=kahale_price(s,qf_call,x,.97_dp,1._dp)
        p=kahale_price(s,qf_put,x,.97_dp,1._dp)
        if (c%status/=qf_ok.or.p%status/=qf_ok) error stop 'dense status'
        if (c%digital>old_d+1.e-10_dp.or.c%digital< -1.e-12_dp) error stop 'convexity'
        if (abs(c%price-p%price-.97_dp*(100-x))>1.e-10_dp) error stop 'parity'
        old_d=c%digital
    end do
    call fit_kahale(100._dp,k,call,s,first,last,st,force_last=5)
    if (st/=qf_ok.or.last/=5) error stop 'forced cutoff'
    a=kahale_price(s,qf_call,110._dp-1.e-7_dp,1._dp,1._dp)
    b=kahale_price(s,qf_call,110._dp+1.e-7_dp,1._dp,1._dp)
    if (abs(a%digital-b%digital)>1.e-7_dp) error stop 'C1 forced wing'
    x=.02_dp/100
    call fit_kahale(-.01_dp,k*x-.03_dp,call*x,s,first,last,st,shift=.03_dp,exponential=.true.)
    if (st/=qf_ok) error stop 'shifted fit'
    p=kahale_price(s,qf_put,-.015_dp,1._dp,1._dp)
    if (p%status/=qf_ok.or.p%iv_status/=qf_ok.or.p%iv<=0) error stop 'shifted OTM IV'
    if (abs(black_price(qf_put,.02_dp,.015_dp,1._dp,p%iv)-p%price)>1.e-11_dp) error stop 'shifted IV roundtrip'
    print '(a)','Kahale: retained knots, digital monotonicity, forced-wing smoothness, shifted parity and IV passed.'
end program test_kahale

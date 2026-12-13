program test_choi_basket
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_choi_basket, only: choi_basket_result,choi_basket_stats,european_choi_basket_strip,choi_singular
    implicit none
    real(dp) :: c(2,2),bad(3,3)
    real(dp), parameter :: f(2)=[100.0_dp,100.0_dp],v(2)=[.30_dp,.30_dp],w(2)=[.5_dp,.5_dp],df=.97_dp
    integer, parameter :: side(6)=[1,1,1,1,1,-1]
    real(dp), parameter :: k(6)=[95.0_dp,96.0_dp,100.0_dp,110.0_dp,130.0_dp,96.0_dp]
    real(dp), parameter :: ref(6)=[4.85_dp,3.942399042882_dp,2.081118130622_dp,.545684448456_dp, &
        .0523445659985_dp,.062399042882_dp]
    type(choi_basket_result) :: a(6)
    type(choi_basket_stats) :: s

    c=reshape([1.0_dp,-1.0_dp,-1.0_dp,1.0_dp],[2,2])
    call european_choi_basket_strip(f,v,w,c,1.0_dp,df,side,k,10.0_dp,10000,.true.,a,s)
    if (.not. s%exact .or. any(a%status/=qf_ok)) error stop 'rank-one anti-correlation'
    if (maxval(abs(a%price-ref))>3.e-12_dp) error stop 'cosh strip'
    call european_choi_basket_strip(f,v,[.45_dp,.55_dp],c,1.0_dp,df,side,k,10.0_dp,10000,.true.,a,s)
    if (s%status/=choi_singular .or. .not. all(ieee_is_nan(a%price))) error stop 'non-supported singular'
    c=1
    call european_choi_basket_strip(f,v,w,c,1.0_dp,df,side,k,10.0_dp,10000,.true.,a,s)
    if (.not. s%exact .or. abs(a(3)%price-black_price(qf_call,100.0_dp,100.0_dp,df,.30_dp))>1.e-12_dp) &
        error stop 'identical volatility comonotonic limit'
    c=reshape([1.0_dp,-.8_dp,-.8_dp,1.0_dp],[2,2])
    call european_choi_basket_strip(f,v,[.9_dp,.1_dp],c,1.0_dp,df,side,k,10.0_dp,10000,.true.,a,s)
    if (.not. s%sign_repair .or. any(a%status/=qf_ok)) error stop 'Choi monotone conditioning correction'
    if (abs(a(2)%price-a(6)%price-4*df)>2.e-11_dp) error stop 'corrected parity'
    call european_choi_basket_strip(f,v,[.9_dp,.1_dp],c,1.0_dp,df,side,k,10.0_dp,2,.false.,a,s)
    if (.not. s%order_reduced .or. s%nodes>2) error stop 'node cap'
    bad=reshape([1.0_dp,.9_dp,.9_dp,.9_dp,1.0_dp,.6_dp,.9_dp,.6_dp,1.0_dp],[3,3])
    call european_choi_basket_strip([f,100.0_dp],[v,.30_dp],[.3_dp,.3_dp,.4_dp],bad,1.0_dp,df,side,k, &
        10.0_dp,10000,.true.,a,s)
    if (s%status/=qf_invalid) error stop 'PSD-invalid correlation shock'
end program test_choi_basket

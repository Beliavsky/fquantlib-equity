program test_zabr_lv
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_zabr, only: zabr_parameters,zabr_local_normal_vol
    use qf_zabr_lv, only: zabr_lv_price,zabr_lv_strip,zabr_lv_result
    use qf_cev, only: cev_result,cev_european
    implicit none
    type(zabr_parameters) :: m
    type(zabr_lv_result) :: a(4),b(4),c
    type(cev_result) :: cev
    integer, parameter :: sides(4)=[qf_call,qf_put,qf_call,0]
    real(dp), parameter :: strikes(4)=[.04_dp,.02_dp,.03_dp,.05_dp]
    real(dp) :: f1,k,local
    m=zabr_parameters(.08_dp,.7_dp,.2_dp,-.3_dp,.75_dp)
    call zabr_lv_strip(sides,.03_dp,strikes,1._dp,.97_dp,m,a,reference_grid=.true.)
    if (any(a(:3)%status/=qf_ok).or.a(4)%status/=qf_invalid) error stop 'reference validity and mixed rows'
    if (maxval(abs(a(:3)%price-[.00029582344508513435_dp,.00015535940881054896_dp, &
                              .0026594156043308979_dp]))>5.e-10_dp) error stop 'QuantLib reference'
    local=zabr_local_normal_vol(.03_dp,.02_dp,m)
    if (abs(local-.005906629157966828_dp)>1.e-10_dp) error stop 'QuantLib local diffusion'
    call zabr_lv_strip(sides,.03_dp,strikes,1._dp,.97_dp,m,a)
    call zabr_lv_strip(sides,100._dp,strikes*(100/.03_dp),1._dp,.97_dp, &
        zabr_parameters(m%alpha*(100/.03_dp)**(1-m%beta),m%beta,m%nu,m%rho,m%gamma),b)
    if (any(a(:3)%status/=qf_ok).or.any(b(:3)%status/=qf_ok)) error stop 'production status'
    if (maxval(abs(a(:3)%price/.03_dp-b(:3)%price/100))>1.e-11_dp) error stop 'unit invariance'
    f1=.03_dp
    k=.035_dp
    call zabr_lv_strip([qf_put,qf_call],f1,[k,k],1._dp,.97_dp,m,a(:2))
    if (any(a(:2)%status/=qf_ok).or.abs(a(2)%price-a(1)%price-.97_dp*(f1-k))>1.e-15_dp) error stop 'parity'
    m%nu=0
    c=zabr_lv_price(qf_put,f1,k,1._dp,.97_dp,m)
    cev=cev_european(qf_put,f1,k,1._dp,m%alpha,m%beta,.97_dp)
    if (c%status/=qf_ok.or.c%price/=cev%price) error stop 'CEV limit'
    print '(a)', 'ZABR local FD: QuantLib reference, local diffusion, unit scaling, parity, invalid rows and CEV limit passed.'
end program test_zabr_lv

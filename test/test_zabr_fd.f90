program test_zabr_fd
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence
    use qf_zabr, only: zabr_parameters
    use qf_zabr_fd, only: zabr_fd_result,zabr_fd_price
    use qf_sabr, only: sabr_parameters,sabr_result,sabr_vanilla_price
    use qf_cev, only: cev_result,cev_european
    implicit none
    type(zabr_parameters) :: m
    type(zabr_fd_result) :: a,b,c
    type(sabr_result) :: sabr
    type(cev_result) :: cev
    m=zabr_parameters(.08_dp,.7_dp,.2_dp,-.3_dp,1._dp)
    a=zabr_fd_price(qf_call,.03_dp,.032_dp,1._dp,1._dp,m,reference_grid=.true.)
    if (a%status/=qf_ok.or.abs(a%price-.0018889032170231104_dp)>4.e-10_dp) error stop 'QuantLib compatibility'
    a=zabr_fd_price(qf_call,.03_dp,.032_dp,1._dp,1._dp,m)
    b=zabr_fd_price(qf_put,.03_dp,.032_dp,1._dp,1._dp,m)
    c=zabr_fd_price(qf_call,100._dp,100._dp*(.032_dp/.03_dp),1._dp,1._dp, &
                   zabr_parameters(m%alpha*(100/.03_dp)**(1-m%beta),m%beta,m%nu,m%rho,m%gamma))
    if (any([a%status,b%status,c%status]/=qf_ok)) error stop 'valid prices'
    if (abs(b%price-a%price-.002_dp)>1.e-15_dp.or.abs(a%price/.03_dp-c%price/100)>1.e-12_dp) error stop 'parity and scale'
    c=zabr_fd_price(qf_call,.03_dp,.03_dp*(1+1.e-13_dp),1._dp,1._dp,m,forward_nodes=61,vol_nodes=31,time_steps=24)
    if (c%status/=qf_ok) error stop 'almost ATM mesh'
    a=zabr_fd_price(qf_call,.03_dp,.032_dp,1._dp,1._dp,m,321,141,240)
    sabr=sabr_vanilla_price(qf_call,.03_dp,.032_dp,1._dp,0._dp,sabr_parameters(m%alpha,m%beta,m%nu,m%rho), &
                          forward_steps=520,vol_steps=160,time_steps=240)
    if (sabr%status/=qf_ok.or.abs(a%price-sabr%price)>5.e-7_dp) error stop 'SABR limit'
    m%nu=0
    a=zabr_fd_price(qf_put,.03_dp,.032_dp,1._dp,.95_dp,m)
    cev=cev_european(qf_put,.03_dp,.032_dp,1._dp,m%alpha,m%beta,.95_dp)
    if (a%status/=qf_ok.or.cev%status/=qf_ok.or.a%price/=cev%price) error stop 'CEV limit'
    m%nu=.3_dp
    c=zabr_fd_price(qf_call,100._dp,50._dp,1._dp,1._dp,m,reference_grid=.true.)
    if (c%status/=qf_no_convergence) error stop 'reference domain must contain forward'
    m%gamma=0
    c=zabr_fd_price(qf_call,100._dp,100._dp,1._dp,1._dp,m)
    if (c%status/=qf_invalid) error stop 'unsupported degenerate alpha boundary'
    print '(a)', 'ZABR FD: QuantLib compatibility, parity, scale, near-ATM grid, SABR and CEV limits passed.'
end program test_zabr_fd

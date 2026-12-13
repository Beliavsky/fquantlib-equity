program test_cir_hw_compare
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cir_equity, only: cir_parameters
    use qf_cir_hw_compare, only: cir_hw_match,cir_hw_result,match_cir_hw,compare_cir_hw_price
    implicit none
    type(cir_parameters) :: p
    type(cir_hw_match) :: m
    type(cir_hw_result) :: s(2),wing
    real(dp) :: f

    p=cir_parameters(.025_dp,.25_dp,.04_dp,.20_dp,0._dp)
    m=match_cir_hw(7._dp,p)
    if (m%status/=qf_ok) error stop 'CIR model validation'
    if (abs(m%discount-.8099663211011868_dp)>2.e-14_dp) error stop 'matching initial discount'
    if (abs(m%cir_forward_rate_integral_variance-.029295325443_dp)>3.e-10_dp) error stop 'forward rate variance'
    if (abs(m%hw_variance_match_vol-.028033682589_dp)>3.e-10_dp) error stop 'matching rate variance'
    if (abs(m%hw_diffusion_match_vol-.031622776602_dp)>2.e-12_dp) error stop 'matching instantaneous rate diffusion'
    f=100*exp(-.015_dp*7)/m%discount
    s=compare_cir_hw_price([qf_put,qf_call],100._dp,f,.015_dp,.22_dp,m,352,96,380)
    if (any(s%cir%status/=qf_ok).or.any(s%hw_variance_matched%status/=qf_ok)) error stop 'pricing status'
    if (abs(s(1)%cir%price-s(2)%cir%price)>.005_dp) error stop 'CIR ATM forward parity'
    if (abs(s(2)%hw_variance_matched%price-21.4619477657_dp)>3.e-7_dp) error stop 'HW call reference'
    if (abs(s(2)%cir%price-21.60807699_dp)>.012_dp) error stop 'CIR call reference'
    if (abs(s(2)%hw_variance_matched%rate_variance-m%cir_forward_rate_integral_variance)>5.e-14_dp) &
        error stop 'HW variance accounting'
    wing=compare_cir_hw_price(qf_call,100._dp,1.6_dp*f,.015_dp,.22_dp,m,352,96,380)
    if (wing%cir%status/=qf_ok.or.abs(wing%cir%price-8.77076216_dp)>.012_dp) error stop 'CIR wing'
    if (wing%cir%price-wing%hw_variance_matched%price<.30_dp) error stop 'CIR wing spread'
    if (s(2)%cir%price-s(2)%hw_diffusion_matched%price>=0) error stop 'instantaneous match ATM spread sign'

    p%rate_vol=0
    m=match_cir_hw(2._dp,p)
    f=100*exp(-.015_dp*2)/m%discount
    s=compare_cir_hw_price([qf_call,qf_put],100._dp,[f,1.2_dp*f],.015_dp,.22_dp,m)
    if (any(s%cir%status/=qf_ok)) error stop 'deterministic status'
    if (maxval(abs(s%cir%price-s%hw_variance_matched%price))>1.e-12_dp) error stop 'deterministic equality'

    p=cir_parameters(.025_dp,0._dp,.04_dp,1.e-8_dp,0._dp)
    m=match_cir_hw(1._dp/365,p)
    if (abs(m%hw_variance_match_vol/(p%rate_vol*sqrt(p%initial_rate))-1)>1.e-10_dp) &
        error stop 'small-vol kappa=0 short-maturity limit'
    p=cir_parameters(0._dp,.35_dp,0._dp,.2_dp,0._dp)
    m=match_cir_hw(2._dp,p)
    if (m%status/=qf_ok.or.m%discount/=1.or.m%hw_variance_match_vol/=0) error stop 'absorbing rate'
    m=match_cir_hw(0._dp,p)
    if (m%status/=qf_invalid) error stop 'zero expiry must not calibrate'
end program

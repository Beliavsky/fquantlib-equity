program cir_hw_compare
    use, intrinsic :: iso_fortran_env, only: input_unit
    use qf_equity, only: dp,qf_ok
    use qf_cir_equity, only: cir_parameters
    use qf_cir_hw_compare, only: cir_hw_match,cir_hw_result,match_cir_hw,compare_cir_hw_price
    implicit none
    type(cir_parameters) :: p
    type(cir_hw_match) :: match
    type(cir_hw_result) :: value
    real(dp) :: spot,t,q,vol,strike,ratio,forward,scale
    integer :: nx,nr,nt,n,i,side,ios
    read(input_unit,*,iostat=ios) spot,t,q,vol,p,nx,nr,nt,scale,n
    if (ios/=0) error stop 'expected S T q vol r0 kappa theta eta rho NX NR NT domain_scale count'
    if (n<1.or.n>1024) error stop 'invalid contract count'
    match=match_cir_hw(t,p)
    if (match%status/=qf_ok) error stop 'invalid rate model or expiry'
    forward=spot*exp(-q*t)/match%discount
    print '(a,es25.16)', '# discount=',match%discount
    print '(a,es25.16)', '# forward=',forward
    print '(a,es25.16)', '# rate_variance=',match%cir_forward_rate_integral_variance
    print '(a,es25.16)', '# hw_variance_match_vol=',match%hw_variance_match_vol
    print '(a,es25.16)', '# hw_diffusion_match_vol=',match%hw_diffusion_match_vol
    print '(a)', 'side,strike_ratio,strike,cir,hw_variance,hw_diffusion,cir_minus_hw_variance,cir_minus_hw_diffusion,'// &
                 'cir_status,hw_variance_status,hw_diffusion_status'
    do i=1,n
        read(input_unit,*,iostat=ios) side,ratio
        if (ios/=0) error stop 'expected side and strike/forward'
        strike=forward*ratio
        value=compare_cir_hw_price(side,spot,strike,q,vol,match,nx,nr,nt,scale)
        print '(i0,a,7(es25.16,a),i0,a,i0,a,i0)',side,',',ratio,',',strike,',',value%cir%price,',', &
            value%hw_variance_matched%price,',',value%hw_diffusion_matched%price,',', &
            value%cir%price-value%hw_variance_matched%price,',',value%cir%price-value%hw_diffusion_matched%price,',', &
            value%cir%status,',',value%hw_variance_matched%status,',',value%hw_diffusion_matched%status
    end do
end program

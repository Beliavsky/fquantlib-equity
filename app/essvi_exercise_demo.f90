program essvi_exercise_demo
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_ssvi, only: essvi_fit_result,ssvi_parameters,ssvi_price,evaluate_ssvi,fit_essvi_prices
    use qf_essvi_exercise, only: essvi_exercise_strip,essvi_exercise_strip_result
    implicit none
    real(dp), parameter :: spot=100._dp,r=.075_dp,q=.09_dp,times(*)=[.375_dp,.75_dp], &
        klo(*)=[-.24_dp,-.24_dp],khi(*)=[.24_dp,.24_dp], &
        strikes(*)=[85._dp,100._dp,115._dp,85._dp,100._dp,115._dp]
    integer, parameter :: side(*)=[qf_put,qf_put,qf_put,qf_call,qf_call,qf_call]
    real(dp) :: k(26),c(26),prepaid(2),smile_k(13),ts(31)
    integer :: i,j,start
    type(essvi_fit_result) :: fit
    type(ssvi_price) :: p(13)
    type(essvi_exercise_strip_result) :: one,dense

    smile_k=[(real(i-7,dp)*.04_dp,i=1,13)]
    do j=1,2
        p=evaluate_ssvi(ssvi_parameters(-.58_dp,.48_dp,.25_dp),.065_dp*times(j),smile_k)
        if (any(p%status/=qf_ok)) error stop 'fixture quote failed'
        start=(j-1)*13
        k(start+1:start+13)=smile_k
        c(start+1:start+13)=p%normalized_call
    end do
    prepaid=spot*exp(-q*times)
    fit=fit_essvi_prices([13,13],k,c,prepaid)
    if (fit%status/=qf_ok .or. .not. fit%converged) error stop 'fixture fit failed'
    ts=[(times(2)*real(i,dp)/32,i=1,31)]
    one=essvi_exercise_strip(fit,times,klo,khi,2,side,spot,strikes,r,q,[times(1)],3._dp,700,1400)
    dense=essvi_exercise_strip(fit,times,klo,khi,2,side,spot,strikes,r,q,ts,3._dp,700,1400)
    if (one%status/=qf_ok .or. dense%status/=qf_ok) error stop 'exercise strip failed'
    print '(a,es12.4,a,i0,a,i0)','Fit RMS: ',fit%rms,'; wing samples: ',dense%wing_nodes,' of ',dense%sampled_nodes
    print '(a)','side,strike,european,bermudan_1,bermudan_31,american,american_premium'
    do j=1,size(side)
        write(*,'(i0,6(a,f12.6))') side(j),',',strikes(j),',',dense%european(j)%price,',',one%bermudan(j)%price, &
            ',',dense%bermudan(j)%price,',',dense%american(j)%price,',',dense%american(j)%price-dense%european(j)%price
    end do
end program essvi_exercise_demo

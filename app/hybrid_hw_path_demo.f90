program hybrid_hw_path_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model,hybrid_hw_path,hybrid_hw_state,hybrid_hw_mc_result,hybrid_hw_european_strip
    implicit none
    type(hybrid_hw_model) :: m
    real(dp), parameter :: dates(*)=[0._dp,.25_dp,.5_dp,1._dp,2._dp]
    real(dp), parameter :: strikes(*)=[90._dp,100._dp,115._dp,90._dp,100._dp,115._dp]
    integer, parameter :: sides(*)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(hybrid_hw_state) :: path(size(dates))
    type(hybrid_hw_mc_result) :: strip(size(strikes))
    integer :: j
    m=hybrid_hw_model(heston_parameters(.05_dp,.3_dp,.05_dp,.6_dp,-.3_dp), &
        heston_hw_rate_parameters(.01_dp,.01_dp),.02_dp,0._dp,-.6_dp,2._dp)
    call hybrid_hw_path(100._dp,dates,m,42,1,path)
    if (any(path%status/=qf_ok)) error stop 'path failed'
    print '(a)', '  time           spot       variance     short rate   inverse numeraire'
    do j=1,size(dates)
        print '(f7.2,4f15.6)', dates(j),path(j)%spot,path(j)%variance,path(j)%short_rate,path(j)%inverse_numeraire
    end do
    call hybrid_hw_european_strip(sides,100._dp,strikes,m,65536,256,42,strip)
    if (any(strip%status/=qf_ok)) error stop 'pricing failed'
    print '(a)', ' strike  right        price           SE'
    do j=1,size(strikes)
        print '(f7.0,2x,a,2f14.6)', strikes(j),merge('call','put ',sides(j)==qf_call),strip(j)%price,strip(j)%standard_error
    end do
end program hybrid_hw_path_demo

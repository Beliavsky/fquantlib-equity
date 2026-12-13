program heston_hw_mc_demo
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_mc, only: heston_hw_mc_result,heston_hw_mc_strip
    implicit none
    type(heston_parameters), parameter :: model=heston_parameters(.05_dp,.3_dp,.05_dp,.6_dp,-.3_dp)
    type(heston_hw_rate_parameters), parameter :: hw=heston_hw_rate_parameters(.01_dp,.01_dp)
    real(dp), parameter :: correlations(*)=[0._dp,-.6_dp,.6_dp]
    real(dp), parameter :: strikes(*)=[80._dp,100._dp,120._dp,80._dp,100._dp,120._dp]
    integer, parameter :: sides(*)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(heston_hw_mc_result) :: results(size(strikes),size(correlations))
    integer :: k,j

    call heston_hw_mc_strip(sides,100._dp,strikes,10._dp,.02_dp,0._dp,model,hw,correlations,65536,512,42,results)
    if (any(results%status/=qf_ok)) error stop 'simulation failed'
    print '(a)', 'Ten-year Heston-Hull-White, spot 100, rates 2%, vol of vol 0.60, no dividend yield'
    print '(a)', ' strike side   stock/rate      price      price SE     change vs 0   paired SE'
    do k=1,size(correlations)
        do j=1,size(strikes)
            print '(f7.0,1x,a,5f13.6)', strikes(j),merge('call','put ',sides(j)==qf_call),correlations(k), &
                results(j,k)%price,results(j,k)%standard_error,results(j,k)%paired_change,results(j,k)%paired_error
        end do
    end do
end program heston_hw_mc_demo

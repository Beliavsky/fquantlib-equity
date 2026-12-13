program dupire_demo
    use qf_equity, only: dp,qf_ok
    use qf_ssvi, only: essvi_fit_result,ssvi_parameters,ssvi_price,evaluate_ssvi,fit_essvi_prices
    use qf_dupire, only: dupire_result,essvi_local_vol,dupire_status_name
    implicit none
    real(dp), parameter :: times(3)=[.25_dp,.75_dp,1.25_dp], thetas(3)=[.035_dp,.095_dp,.135_dp]
    real(dp), parameter :: ks(7)=[-.30_dp,-.20_dp,-.10_dp,0._dp,.10_dp,.20_dp,.30_dp]
    real(dp), parameter :: query_t(6)=[.10_dp,.50_dp,.75_dp,.75_dp,.75_dp,1._dp]
    real(dp), parameter :: query_k(6)=[0._dp,-.20_dp,0._dp,0._dp,0._dp,.31_dp]
    integer, parameter :: query_side(6)=[0,0,0,-1,1,0]
    type(ssvi_parameters) :: p
    type(essvi_fit_result) :: fit
    type(ssvi_price) :: price
    type(dupire_result) :: vol
    real(dp) :: x(21),calls(21)
    integer :: i,j,m

    p=ssvi_parameters(-.40_dp,.68_dp,.28_dp)
    do j=1,size(times)
        do i=1,size(ks)
            m=(j-1)*size(ks)+i
            x(m)=ks(i)
            price=evaluate_ssvi(p,thetas(j),x(m))
            if (price%status/=qf_ok) error stop 'could not generate synthetic prices'
            calls(m)=price%normalized_call
        end do
    end do
    fit=fit_essvi_prices([7,7,7],x,calls,[100._dp,100._dp,100._dp])
    if (fit%status/=qf_ok) error stop 'eSSVI fit failed'
    print '(a)', 'time,log_forward_moneyness,derivative_side,local_vol,status'
    do i=1,size(query_t)
        vol=essvi_local_vol(fit,times,spread(ks(1),1,3),spread(ks(7),1,3),query_t(i),query_k(i),query_side(i))
        if (vol%status==qf_ok) then
            print '(f6.3,a,f7.3,a,i0,a,f11.8,a,a)', query_t(i),',',query_k(i),',',vol%time_side,',', &
                vol%volatility,',',dupire_status_name(vol%status)
        else
            print '(f6.3,a,f7.3,a,i0,a,a)', query_t(i),',',query_k(i),',',query_side(i),',,',dupire_status_name(vol%status)
        end if
    end do
end program dupire_demo

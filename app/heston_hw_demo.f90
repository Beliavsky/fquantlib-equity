program heston_hw_demo
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_result,heston_hw_rate_parameters, &
        heston_price_strip,heston_hw_price_strip
    implicit none
    real(dp), parameter :: spot=100._dp,r=.035_dp,q=.013_dp
    real(dp), parameter :: maturity(3)=[.25_dp,2._dp,7._dp]
    real(dp), parameter :: strikes(6)=[80._dp,100._dp,120._dp,80._dp,100._dp,120._dp]
    integer, parameter :: sides(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(heston_parameters), parameter :: model=heston_parameters(.042_dp,1.35_dp,.057_dp,.39_dp,-.72_dp)
    type(heston_hw_rate_parameters), parameter :: hw=heston_hw_rate_parameters(.15_dp,.04_dp)
    type(heston_result) :: fixed(6),hybrid(6)
    integer(int64) :: count
    integer :: fallbacks,i,j
    print '(a)', 'Equity spot 100, continuously compounded r=3.5%, q=1.3%, rate vol=4%, rate mean reversion=0.15'
    print '(a)', '  years  right  strike     Heston    Heston-HW   difference'
    do i=1,size(maturity)
        call heston_price_strip(sides,spot,strikes,maturity(i),r,q,model,fixed,count,fallbacks)
        call heston_hw_price_strip(sides,spot,strikes,maturity(i),r,q,model,hw,hybrid,count,fallbacks)
        if (any(fixed%status/=qf_ok) .or. any(hybrid%status/=qf_ok)) error stop 'pricing did not converge'
        do j=1,size(strikes)
            print '(f7.2,2x,a4,f8.0,3f13.6)', maturity(i),merge('call','put ',sides(j)==qf_call),strikes(j), &
                fixed(j)%price,hybrid(j)%price,hybrid(j)%price-fixed(j)%price
        end do
    end do
end program heston_hw_demo

program test_bates_calibration
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_ill_conditioned
    use qf_bates, only: heston_parameters,heston_result,bates_jumps,bates_price_strip
    use qf_bates_calibration, only: heston_price_slice,bates_fit_result,fit_bates_prices
    implicit none
    type(heston_parameters), parameter :: p=heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
    type(heston_parameters), parameter :: lo=heston_parameters(.003_dp,.15_dp,.005_dp,.05_dp,-.95_dp)
    type(heston_parameters), parameter :: hi=heston_parameters(.2_dp,5._dp,.2_dp,1.3_dp,.45_dp)
    type(bates_jumps), parameter :: j=bates_jumps(.8_dp,-.14_dp,.23_dp),jn=bates_jumps(0._dp,-.14_dp,.23_dp)
    type(bates_jumps), parameter :: lj=bates_jumps(0._dp,-.6_dp,.01_dp),uj=bates_jumps(3.0_dp,.5_dp,.65_dp)
    integer, parameter :: sides(7) = [qf_put,qf_put,qf_put,qf_call,qf_call,qf_call,qf_call]
    real(dp), parameter :: k(7)=[82._dp,90._dp,96._dp,101._dp,107._dp,115._dp,126._dp]
    real(dp), parameter :: t(3)=[.08_dp,.5_dp,1.5_dp]
    type(heston_price_slice) :: data(3)
    type(heston_result) :: fast(7),slow(7)
    type(bates_fit_result) :: f
    integer(int64) :: evals,slow_evals
    integer :: i,nf
    do i=1,size(t)
        data(i)%spot=100
        data(i)%maturity=t(i)
        data(i)%rate=.03_dp
        data(i)%dividend_yield=.012_dp
        data(i)%strike=k
        data(i)%side=sides
        call bates_price_strip(sides,100._dp,k,t(i),.03_dp,.012_dp,p,j,slow,slow_evals,nf,1.0e-11_dp)
        call bates_price_strip(sides,100._dp,k,t(i),.03_dp,.012_dp,p,j,fast,evals,nf,1.0e-11_dp,fast_quadrature=.true.)
        if (any(slow%status /= qf_ok) .or. any(fast%status /= qf_ok)) error stop 'Bates quadrature status'
        if (maxval(abs(slow%price-fast%price)) > 1e-9_dp) error stop 'Bates fast quadrature'
        data(i)%price=slow%price
    end do
    f=fit_bates_prices(data,p,lo,hi,j,lj,uj,max_iterations=2,fast_quadrature=.true.)
    if (f%fit%status /= qf_ok .or. f%fit%rank /= 8 .or. f%fit%rmse > 1.0e-11_dp) error stop 'Bates fit rank'
    do i=1,size(t)
        call bates_price_strip(sides,100._dp,k,t(i),.03_dp,.012_dp,p,jn,slow,evals,nf,1.0e-11_dp)
        data(i)%price=slow%price
    end do
    f=fit_bates_prices(data,p,lo,hi,jn,lj,uj,max_iterations=2,fast_quadrature=.true.)
    if (f%fit%status /= qf_ill_conditioned .or. f%fit%rank >= 8 .or. f%fit%rmse > 1.0e-11_dp) &
        error stop 'Bates jump sizes must be unidentifiable at zero intensity'
    data(1)%price(1)=-1
    f=fit_bates_prices(data,p,lo,hi,j,lj,uj)
    if (f%fit%status /= qf_invalid .or. .not. ieee_is_nan(f%jumps%intensity)) error stop 'Bates fit invalid quote'
    print '(a)', 'Bates fit: shared quadrature, full rank with jumps, rank loss without jumps, and input validation passed.'
end program test_bates_calibration

program test_heston_calibration
    use, intrinsic :: iso_fortran_env, only: int64,iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired,qf_ill_conditioned
    use qf_heston, only: heston_parameters,heston_result,heston_price,heston_price_strip
    use qf_heston_calibration, only: heston_price_slice,heston_fit_result,fit_heston_prices
    implicit none
    type(heston_parameters), parameter :: p = heston_parameters(0.032_dp,1.4_dp,0.045_dp,0.55_dp,-0.72_dp)
    type(heston_parameters), parameter :: a = heston_parameters(0.025_dp,1.2_dp,0.05_dp,0.0_dp,-0.5_dp)
    type(heston_parameters), parameter :: b = heston_parameters(0.021704117272330264_dp,4.0_dp, &
        0.03990954102878234_dp,0.0_dp,0.6_dp)
    type(heston_parameters), parameter :: lo = heston_parameters(0.002_dp,0.1_dp,0.002_dp,0.0_dp,-0.95_dp)
    type(heston_parameters), parameter :: hi = heston_parameters(0.15_dp,5.0_dp,0.2_dp,1.5_dp,0.95_dp)
    real(dp), parameter :: strikes(7) = [70.0_dp,85.0_dp,100.0_dp,115.0_dp,135.0_dp,115.0_dp,85.0_dp]
    integer, parameter :: side(7) = [qf_put,qf_put,qf_call,qf_call,qf_call,qf_put,qf_call]
    real(dp), parameter :: rates(3)=[0.03_dp,0.03_dp,-0.01_dp], times(3)=[7.0_dp/365,0.5_dp,2.0_dp]
    real(dp), parameter :: oracle(5,2) = reshape([30.66914716_dp,16.77965327_dp,5.21579866_dp, &
        0.33786373_dp,0.00490814_dp,33.45347859_dp,21.52218243_dp,11.51022981_dp,4.54798528_dp, &
        0.76608146_dp],[5,2])
    type(heston_result) :: strip(7),scalar(7),second(7),rich(5),mixed(2),one(1)
    type(heston_parameters) :: fixture
    real(dp) :: ss,kk,tt,rr,qq,ref
    type(heston_price_slice) :: data(2)
    type(heston_fit_result) :: fit
    integer :: i,nf,unit,ios,opt,nfixtures
    integer(int64) :: ne,adaptive_evals
    do i=1,size(times)
        scalar = heston_price(side,100.0_dp,strikes,times(i),rates(i),0.012_dp,p)
        call heston_price_strip(side,100.0_dp,strikes,times(i),rates(i),0.012_dp,p,strip,ne,nf)
        if (any(strip%status /= qf_ok) .or. any(scalar%status /= qf_ok)) error stop 'Strip/scalar convergence'
        if (maxval(abs(strip%price-scalar%price)) > 1.0e-8_dp) error stop 'Strip/scalar mismatch'
        if (ne >= sum(scalar%evaluations) .or. nf /= 0) error stop 'No evaluation savings'
        adaptive_evals = ne
        call heston_price_strip(side,100.0_dp,strikes,times(i),rates(i),0.012_dp,p,second,ne,nf, &
                                1.0e-11_dp,fast_quadrature=.true.)
        if (any(second%status /= qf_ok)) error stop 'Fast strip convergence'
        if (maxval(abs(second%price-strip%price)) > 5.0e-9_dp) error stop 'Fast strip mismatch'
        if (i == 3 .and. ne >= adaptive_evals) error stop 'Fast quadrature did not accelerate a smooth strip'
    end do
    do i=1,2
        call heston_price_strip([1,1,1,1,1],100.0_dp,strikes(:5),times(i+1),0.03_dp,0.012_dp,p,rich,ne,nf)
        if (any(rich%status /= qf_ok)) error stop 'Riccati oracle status'
        if (maxval(abs(rich%price-oracle(:,i))) > 4.0e-7_dp) error stop 'Independent Riccati price mismatch'
    end do
    call heston_price_strip([0,side(2:)],100.0_dp,strikes,0.5_dp,0.03_dp,0.012_dp,p,strip,ne,nf)
    if (strip(1)%status /= qf_invalid .or. .not. ieee_is_nan(strip(1)%price)) error stop 'Invalid side accepted'
    if (any(strip(2:)%status /= qf_ok)) error stop 'Bad row poisoned good rows'
    ! A very distant strike shortens the common frequency range. Fall back
    ! independently so normal strikes still have the scalar-quality price.
    call heston_price_strip([1,1],100.0_dp,[100.0_dp,1.0e60_dp],0.5_dp,0.03_dp,0.012_dp,p,mixed,ne,nf)
    scalar(1) = heston_price(1,100.0_dp,100.0_dp,0.5_dp,0.03_dp,0.012_dp,p)
    if (nf == 0 .or. mixed(1)%status /= qf_ok) error stop 'Strip fallback did not salvage regular strike'
    if (abs(mixed(1)%price-scalar(1)%price) > 1.0e-9_dp) error stop 'Strip fallback price'
    call heston_price_strip(side,100.0_dp,strikes,0.0_dp,0.03_dp,0.012_dp,p,strip,ne,nf)
    if (any(strip%status /= qf_expired) .or. ne /= 0) error stop 'Strip expiry'
    do i=1,2
        data(i)%spot=100
        data(i)%rate=0.03_dp
        data(i)%dividend_yield=0.012_dp
        data(i)%maturity=real(i*i,dp)*0.25_dp
        data(i)%side=side
        data(i)%strike=strikes
        call heston_price_strip(side,100.0_dp,strikes,data(i)%maturity,0.03_dp,0.012_dp,a,strip,ne,nf)
        call heston_price_strip(side,100.0_dp,strikes,data(i)%maturity,0.03_dp,0.012_dp,b,second,ne,nf)
        if (maxval(abs(strip%price-second%price)) > 1.0e-12_dp) error stop 'Deterministic prices at fit expiries'
        data(i)%price=strip%price
    end do
    call heston_price_strip(side,100.0_dp,strikes,2.0_dp,0.03_dp,0.012_dp,a,strip,ne,nf)
    call heston_price_strip(side,100.0_dp,strikes,2.0_dp,0.03_dp,0.012_dp,b,second,ne,nf)
    if (abs(strip(3)%price-second(3)%price) < 0.3_dp) error stop 'Deterministic holdout not separated'
    fit=fit_heston_prices(data,a,lo,hi)
    if (fit%status /= qf_ill_conditioned .or. fit%rank >= 5 .or. fit%rmse > 1.0e-13_dp) &
        error stop 'Exact nonidentification not detected'
    fit=fit_heston_prices(data,b,lo,hi)
    if (fit%status /= qf_ill_conditioned .or. fit%rank >= 5 .or. fit%rmse > 1.0e-13_dp) &
        error stop 'Equivalent fit not detected'
    data(1)%price(1)=-1
    fit=fit_heston_prices(data,a,lo,hi)
    if (fit%status /= qf_invalid) error stop 'Invalid quote accepted'
    open(newunit=unit,file='fixtures/heston_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    nfixtures = 0
    do
        read(unit,*,iostat=ios) opt,ss,kk,tt,rr,qq,fixture%v0,fixture%kappa,fixture%theta,fixture%sigma,fixture%rho,ref
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'Invalid Heston oracle fixture'
        call heston_price_strip([opt],ss,[kk],tt,rr,qq,fixture,one,ne,nf,1.0e-11_dp,fast_quadrature=.true.)
        if (one(1)%status /= qf_ok) error stop 'Fast Heston oracle status'
        if (abs(one(1)%price-ref) > 5.0e-9_dp) error stop 'Fast Heston oracle price'
        nfixtures = nfixtures+1
    end do
    close(unit)
    if (nfixtures /= 56) error stop 'Incomplete Heston fast oracle'
    print '(a)', 'Heston strip: sharing, status isolation, scalar accuracy, and nonidentification checks passed.'
end program test_heston_calibration

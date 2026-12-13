program test_ssvi
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_ssvi, only: ssvi_fit_result,ssvi_parameters,ssvi_price,fit_ssvi_prices,evaluate_ssvi,ssvi_insufficient
    implicit none
    type(ssvi_parameters), parameter :: truth=ssvi_parameters(-.62_dp,.65_dp,.28_dp)
    real(dp), parameter :: theta(*)=[.05_dp,.10_dp,.18_dp], prepaid(*)=[100.47_dp,103.469_dp,102.896_dp]
    real(dp), parameter :: k(*)=[-.42_dp,-.32_dp,-.23_dp,-.15_dp,-.08_dp,0._dp,.075_dp,.149_dp,.237_dp,.326_dp,.415_dp]
    real(dp) :: x(33),c(33),wide(601),strike(601),slope(600)
    type(ssvi_price) :: p(size(k)),a(size(wide)),b(size(wide)),bad
    type(ssvi_fit_result) :: fit
    integer :: j,lo,hi
    do j = 1,3
        lo = 1+(j-1)*size(k)
        hi = j*size(k)
        x(lo:hi) = k
        p = evaluate_ssvi(truth,theta(j),k)
        c(lo:hi) = p%normalized_call
    end do
    fit = fit_ssvi_prices([11,11,11],x,c,prepaid)
    if (fit%status /= qf_ok .or. .not. fit%converged) error stop 'SSVI failed to recover the joint fixture'
    if (fit%rms > 1.e-8_dp .or. maxval(abs(fit%theta-theta)) > 1.e-8_dp) error stop 'SSVI fit residual or ATM'
    if (max(abs(fit%params%rho-truth%rho),abs(fit%params%eta-truth%eta), &
        abs(fit%params%gamma-truth%gamma)) > 1.e-7_dp) error stop 'SSVI global parameters'
    wide = [(real(j-301,dp)*.008_dp,j=1,size(wide))]
    strike = exp(wide)
    a = evaluate_ssvi(fit%params,fit%theta(1),wide)
    do j = 2,3
        b = evaluate_ssvi(fit%params,fit%theta(j),wide)
        if (any(b%variance < a%variance-1.e-12_dp)) error stop 'SSVI calendar order'
        slope = (b(2:)%normalized_call-b(:600)%normalized_call)/(strike(2:)-strike(:600))
        if (any(slope < -1-1.e-12_dp) .or. any(slope > 1.e-12_dp)) error stop 'SSVI strike slope'
        if (any(slope(2:) < slope(:599)-2.e-12_dp)) error stop 'SSVI strike convexity'
        a = b
    end do
    fit = fit_ssvi_prices([11],x(:11),c(:11),prepaid(:1))
    if (fit%status /= ssvi_insufficient) error stop 'SSVI requires multiple expiries'
    bad = evaluate_ssvi(ssvi_parameters(.5_dp,2._dp,.2_dp),.1_dp,0._dp)
    if (bad%status /= qf_invalid) error stop 'SSVI butterfly parameter bound'
    print '(a)','SSVI: pure joint fit recovery, calendar order, strike convexity, and input bounds passed.'
end program test_ssvi

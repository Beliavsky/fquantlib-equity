program test_essvi
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_ssvi, only: essvi_fit_result,ssvi_parameters,ssvi_price,fit_essvi_prices,evaluate_essvi,evaluate_ssvi
    implicit none
    real(dp), parameter :: eta=.68_dp,gamma=.28_dp,t(*)=[.035_dp,.095_dp,.215_dp,.38_dp]
    real(dp), parameter :: u(*)=[-.75_dp,.72_dp,-.22_dp,.8_dp],pv(*)=[100.47_dp,103.469_dp,102.896_dp,104.88_dp]
    real(dp), parameter :: k(*)=[-.48_dp,-.39_dp,-.31_dp,-.24_dp,-.17_dp,-.10_dp,-.034_dp, &
        .032_dp,.10_dp,.176_dp,.246_dp,.326_dp,.43_dp]
    real(dp) :: x(52),c(52),shape(size(t)),rho(size(t)),g,previous,wide(601),strikes(601),slopes(600)
    type(essvi_fit_result) :: fit
    type(ssvi_price) :: a(601),b(601),p(size(k)),outside
    integer :: j,lo,hi
    previous = 0
    g = 0
    do j = 1,size(t)
        shape(j) = (t(j)/(1+t(j)))**(1-gamma)
        g = g+u(j)*(shape(j)-previous)
        rho(j) = g/shape(j)
        previous = shape(j)
        lo = 1+(j-1)*size(k)
        hi = j*size(k)
        p = evaluate_ssvi(ssvi_parameters(rho(j),eta,gamma),t(j),k)
        if (any(p%status /= qf_ok)) error stop 'eSSVI fixture invalid'
        x(lo:hi) = k
        c(lo:hi) = p%normalized_call
    end do
    fit = fit_essvi_prices([13,13,13,13],x,c,pv)
    if (fit%status /= qf_ok .or. .not. fit%converged .or. fit%used_shared_skew) error stop 'eSSVI recovery status'
    if (maxval(abs(fit%rho-rho)) > 1.e-7_dp .or. maxval(abs(fit%theta-t)) > 1.e-8_dp) error stop 'eSSVI parameters'
    if (fit%rms > 1.e-8_dp .or. fit%baseline%rms < .01_dp) error stop 'eSSVI relative price accuracy'

    wide = [(real(j-301,dp)*.008_dp,j=1,size(wide))]
    strikes = exp(wide)
    a = evaluate_essvi(fit,1,wide)
    do j = 2,4
        b = evaluate_essvi(fit,j,wide)
        if (any(b%variance < a%variance-1.e-12_dp)) error stop 'eSSVI calendar order'
        slopes = (b(2:)%normalized_call-b(:600)%normalized_call)/(strikes(2:)-strikes(:600))
        if (any(slopes < -1-1.e-12_dp) .or. any(slopes > 1.e-12_dp)) error stop 'eSSVI strike slope'
        if (any(slopes(2:) < slopes(:599)-2.e-12_dp)) error stop 'eSSVI strike convexity'
        a = b
    end do
    outside = evaluate_essvi(fit,5,0._dp)
    if (outside%status /= qf_invalid) error stop 'eSSVI index boundary'
    print '(a)','eSSVI: expiry-specific skew recovery, calendar and butterfly shape, and elemental API passed.'
end program test_essvi

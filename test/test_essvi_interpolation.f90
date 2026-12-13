program test_essvi_interpolation
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_ssvi, only: essvi_fit_result,essvi_node,ssvi_price,interpolate_essvi_node,evaluate_ssvi,ssvi_parameters
    implicit none
    type(essvi_fit_result) :: fit
    type(essvi_node) :: node,edges(2)
    type(ssvi_price) :: a(121),b(121)
    real(dp) :: ks(121),w,t,g0,g1,g,rho
    integer :: j

    fit%status = qf_ok
    fit%eta = .68_dp
    fit%gamma = .28_dp
    fit%theta = [.035_dp,.095_dp]
    fit%rho = [-.75_dp,-.02594437745_dp]
    edges = interpolate_essvi_node(fit,1,[0._dp,1._dp])
    if (any(edges%status /= qf_ok)) error stop 'eSSVI interpolation endpoints'
    if (any(edges%theta /= fit%theta) .or. any(edges%rho /= fit%rho)) error stop 'eSSVI endpoint recovery'
    ks = [(real(j-61,dp)*.02_dp,j=1,size(ks))]
    a = evaluate_ssvi(ssvi_parameters(fit%rho(1),fit%eta,fit%gamma),fit%theta(1),ks)
    g0 = (fit%theta(1)/(1+fit%theta(1)))**(1-fit%gamma)
    g1 = (fit%theta(2)/(1+fit%theta(2)))**(1-fit%gamma)
    do j = 1,20
        w = j/20._dp
        t = (1-w)*fit%theta(1)+w*fit%theta(2)
        g = (t/(1+t))**(1-fit%gamma)
        rho = (fit%rho(1)*g0+(g-g0)/(g1-g0)*(fit%rho(2)*g1-fit%rho(1)*g0))/g
        node = interpolate_essvi_node(fit,1,w)
        if (node%status /= qf_ok .or. abs(node%theta-t) > 1.e-14_dp .or. abs(node%rho-rho) > 1.e-13_dp) &
            error stop 'eSSVI interpolated parameters'
        b = evaluate_ssvi(ssvi_parameters(node%rho,fit%eta,fit%gamma),node%theta,ks)
        if (any(b%variance < a%variance-1.e-13_dp)) error stop 'eSSVI interpolated calendar order'
        a = b
    end do
    node = interpolate_essvi_node(fit,1,-.01_dp)
    if (node%status /= qf_invalid) error stop 'eSSVI extrapolated in time'
    fit%theta = [.1_dp,.1_dp]
    fit%rho = [-.4_dp,-.4_dp]
    node = interpolate_essvi_node(fit,1,.6_dp)
    if (node%status /= qf_ok .or. node%theta /= .1_dp .or. node%rho /= -.4_dp) error stop 'equal eSSVI maturities'
    fit%rho(2) = .4_dp
    node = interpolate_essvi_node(fit,1,.6_dp)
    if (node%status /= qf_invalid) error stop 'incompatible equal maturities'
    fit%theta(2) = nearest(.1_dp,1._dp)
    fit%rho(2) = -.4_dp
    node = interpolate_essvi_node(fit,1,.6_dp)
    if (node%status /= qf_ok .or. abs(node%rho+.4_dp) > 1.e-14_dp) error stop 'nearly equal eSSVI maturities'
    print '(a)','eSSVI grid: exact and nearly equal endpoints, monotone interpolation, and out-of-range rejection passed.'
end program test_essvi_interpolation

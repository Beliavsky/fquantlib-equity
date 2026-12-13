program test_heston_exact
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters
    use qf_heston_exact
    implicit none
    type(heston_parameters) :: m
    type(heston_exact_result) :: s,along(3)
    type(heston_exact_bridge) :: b
    type(heston_exact_quantile) :: q
    complex(dp) :: phi
    real(dp) :: iv,v,lap(4),err
    real(dp),parameter :: lambdas(4)=[1._dp,10._dp,25._dp,100._dp]
    real(dp),parameter :: oracle(4)=[.985774397009422_dp,.871831573134530_dp,.725451014961869_dp,.365867269450991_dp]
    integer,parameter :: nq=512
    integer :: j
    m=heston_parameters(.04_dp,1.5_dp,.04_dp,.5_dp,-.65_dp)
    s=heston_exact_step(100._dp,.04_dp,1._dp,.02_dp,m,.5_dp,.5_dp,0._dp)
    if (s%status/=qf_ok) error stop 'Broadie-Kaya step status'
    if (abs(s%variance-.01803135110085_dp)>1.e-10_dp) error stop 'CIR endpoint'
    if (abs(s%integrated_variance-.02420164114385_dp)>1.e-9_dp) error stop 'Bridge quantile'
    if (abs(s%spot-106.95791172916_dp)>5.e-7_dp) error stop 'Conditional spot'
    b=prepare_heston_exact_bridge(.04_dp,s%variance,1._dp,m)
    phi=heston_bridge_cf(b,5._dp)
    if (heston_bridge_cf(b,0._dp)/=1.or.abs(phi)>1.or.abs(phi-conjg(heston_bridge_cf(b,-5._dp)))>1.e-14_dp) &
        error stop 'Characteristic function invariants'
    q=heston_bridge_quantile(b,.91_dp)
    if (q%status/=qf_ok.or.abs(q%cdf-.91_dp)>3.e-10_dp.or.q%integrated_variance<=s%integrated_variance) &
        error stop 'Increasing integrated variance quantile'
    along=heston_exact_step(100._dp,.04_dp,1._dp,.02_dp,m,.5_dp,.5_dp,[-1._dp,0._dp,1._dp])
    if (any(along%status/=qf_ok).or.any(along(2:3)%spot<=along(:2)%spot)) error stop 'Elemental step order'

    m=heston_parameters(.04_dp,.5_dp,.04_dp,.7_dp,-.8_dp)
    v=heston_exact_variance(.04_dp,1._dp,m,.003_dp)
    if (.not.ieee_is_finite(v)) error stop 'Low Feller endpoint unavailable'
    if (abs(v/6.709378639727205e-32_dp-1)>1.e-6_dp) error stop 'Low Feller endpoint must not round to zero'
    s=heston_exact_step(100._dp,.04_dp,1._dp,.02_dp,m,.003_dp,.5_dp,0._dp)
    if (s%status/=qf_ok.or.s%variance<=0) error stop 'Low Feller step'
    s=heston_exact_step(100._dp,.04_dp,1._dp,.02_dp,m,.003_dp,0._dp,0._dp)
    if (s%status/=qf_invalid) error stop 'Do not replace unsupported shocks by a clamped draw'

    m=heston_parameters(.07_dp,1.2_dp,.06_dp,0._dp,.8_dp)
    s=heston_exact_step(100._dp,.07_dp,1._dp,-.01_dp,m,.2_dp,.4_dp,-.3_dp)
    iv=.06_dp+.01_dp*(1-exp(-1.2_dp))/1.2_dp
    if (s%status/=qf_ok.or.s%terms/=0.or.abs(s%integrated_variance-iv)>1.e-14_dp) error stop 'Deterministic integral'
    if (abs(s%spot-100*exp(-.01_dp-iv/2-.3_dp*sqrt(iv)))>1.e-12_dp) error stop 'Deterministic spot'
    m%sigma=.4_dp
    m%theta=0
    s=heston_exact_step(100._dp,.04_dp,1._dp,.02_dp,m,.4_dp,.5_dp,0._dp)
    if (s%status/=qf_no_convergence) error stop 'Unsupported degenerate CIR'
    ! Oracle is the ratio of two real CIR transition densities under
    ! exponential killing. Midpoint integration error is tested separately.
    m=heston_parameters(.04_dp,1.2_dp,.05_dp,.70_dp,-.7_dp)
    b=prepare_heston_exact_bridge(.04_dp,.015_dp,.5_dp,m)
    lap=0
    do j=1,nq
        q=heston_bridge_quantile(b,(j-.5_dp)/nq)
        if (q%status/=qf_ok) error stop 'Fixed-endpoint Laplace regression'
        lap=lap+exp(-lambdas*q%integrated_variance)/nq
    end do
    err=maxval(abs(lap-oracle))
    print '(a,es12.4)','CIR bridge Laplace transform, max midpoint error: ',err
    if (err>1.e-4_dp) error stop 'Conditional Laplace transform quadrature'
    print '(a)','Exact Heston: CIR small tail, bridge order, spot reconstruction and deterministic limit passed.'
end program

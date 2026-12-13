program test_heston_slv_fdm
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface,make_heston_leverage,valid_heston_leverage
    use qf_heston_slv_fdm, only: slv_fdm_result,project_heston_leverage_fdm
    implicit none
    integer, parameter :: nx=121,nv=111,nt=81
    real(dp), parameter :: vol=.20_dp,r=.01_dp,q=.03_dp
    real(dp) :: times(nt),decay(nt),gap(nt),expected_v(nt),c(nt),expected_second(nt),laplace(nt),call_fd,d1,d2,call_ref
    integer :: i
    type(heston_parameters) :: p
    type(heston_leverage_surface) :: target
    type(slv_fdm_result) :: a,b

    times=[(real(i,dp)/160,i=0,nt-1)]
    target=make_heston_leverage([0._dp],[100._dp],reshape([vol],[1,1]))
    p=heston_parameters(.09_dp,1.25_dp,.04_dp,0._dp,-.6_dp)
    a=project_heston_leverage_fdm(100._dp,r,q,p,target,times,nx,nv,1.4_dp,1.e-8_dp,1.5_dp,2)
    if (a%status/=qf_ok.or.a%completed_points/=nt) error stop 'deterministic projection'
    decay=exp(-p%kappa*times)
    expected_v=p%theta+(p%v0-p%theta)*decay
    do i=1,nt
        if (maxval(abs(a%factors(i,:)-vol/sqrt(expected_v(i))))>2.e-13_dp) error stop 'deterministic leverage'
    end do
    if (maxval(abs(a%variance_mean-expected_v))>1.e-14_dp) error stop 'deterministic variance'
    if (maxval(abs(a%stock_mean/100-exp((r-q)*times)))>1.e-8_dp) error stop 'signed carry'
    call_fd=exp(-r*times(nt))*sum(a%spot_mass(nt,:)*max(0._dp,a%spots-103))
    d1=(log(100._dp/103)+(r-q+.5_dp*vol**2)*times(nt))/(vol*sqrt(times(nt)))
    d2=d1-vol*sqrt(times(nt))
    call_ref=.5_dp*(100*exp(-q*times(nt))*erfc(-d1/sqrt(2._dp))-103*exp(-r*times(nt))*erfc(-d2/sqrt(2._dp)))
    if (abs(call_fd-call_ref)>.025_dp) error stop 'deterministic market repricing'

    p%sigma=.5_dp
    p%rho=-.35_dp
    a=project_heston_leverage_fdm(100._dp,r,q,p,target,times,nx,nv,1.4_dp,1.e-8_dp,1.5_dp,2)
    if (.not.valid_heston_leverage(a%leverage).or.a%status/=qf_ok) error stop 'correlated projection'
    gap=(1-decay)/p%kappa
    c=.5_dp*p%sigma**2*gap
    expected_second=expected_v**2+c*(p%theta*(1-decay)+2*p%v0*decay)
    laplace=(1+10*c)**(-2*p%kappa*p%theta/p%sigma**2)*exp(-10*p%v0*decay/(1+10*c))
    if (maxval(abs(a%raw_mass-1))>1.e-9_dp.or.maxval(a%negative_mass)>3.e-3_dp) error stop 'joint density mass'
    if (maxval(abs(a%stock_mean/100-exp((r-q)*times)))>1.e-7_dp) error stop 'correlated stock mean'
    if (maxval(abs(a%variance_mean-expected_v))>3.e-4_dp) error stop 'CIR mean'
    if (maxval(abs(a%variance_second-expected_second))>4.e-4_dp) error stop 'CIR second moment'
    if (maxval(abs(a%variance_laplace10-laplace))>4.e-3_dp) error stop 'CIR Laplace transform'
    b=project_heston_leverage_fdm(100._dp,r,q,p,target,times,nx,nv,1.4_dp,1.e-8_dp,1.5_dp,2)
    if (any(b%factors/=a%factors).or.any(b%spot_mass/=a%spot_mass)) error stop 'non-reproducible projection'

    b=project_heston_leverage_fdm(100._dp,r,q,p,target,[0._dp,.50_dp],nx,nv,1.4_dp,1.e-8_dp,1.5_dp,2)
    if (b%status/=qf_invalid.or.valid_heston_leverage(b%leverage)) error stop 'invalid startup time accepted'
    b=project_heston_leverage_fdm(100._dp,r,q,p,target,times,nx,nv,1.4_dp,.08_dp,.091_dp,2)
    if (b%status/=qf_no_convergence.or.valid_heston_leverage(b%leverage)) error stop 'truncated startup accepted'
    print '(a)', 'Deterministic Heston SLV: Black-Scholes, CIR moments, raw mass, and rejection checks passed.'
end program test_heston_slv_fdm

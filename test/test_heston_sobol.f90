program test_heston_sobol
    use iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,black_price,normal_quantile
    use qf_sobol_bridge
    use qf_heston, only: heston_parameters
    use qf_heston_mc, only: heston_mc_result,heston_european_mc
    use qf_heston_rqmc
    implicit none
    type(sobol_plan) :: p
    type(bridge_plan) :: b
    type(heston_parameters) :: m
    type(heston_rqmc_result) :: a(4)
    type(heston_mc_result) :: s
    integer(int64) :: raw(6)
    integer, parameter :: side(4)=[1,-1,1,-1]
    real(dp), parameter :: k(4)=[95._dp,95._dp,105._dp,105._dp]
    real(dp) :: inc(5),e(5),mt(5,5),rep(4,4),v(4),f,d
    integer :: j,st
    call make_sobol(p,6,43_int64,st)
    if (st/=qf_ok) error stop 'Sobol init'
    call sobol_words(p,0_int64,raw,st)
    if (st/=qf_ok .or. any(raw/=[3943431083_int64,1381495450_int64,2431141143_int64, &
        1765160196_int64,1489737472_int64,2418597573_int64])) error stop 'QL fixture one'
    call sobol_words(p,1_int64,raw,st)
    if (st/=qf_ok .or. any(raw/=[1403164937_int64,4120193346_int64,2758260756_int64, &
        492822217_int64,2199795960_int64,412151925_int64])) error stop 'QL fixture two'
    call sobol_reseed(p,0_int64,st)
    if (st/=qf_invalid) error stop 'reject ambiguous zero seed'
    call make_bridge(b,5,st)
    if (st/=qf_ok) error stop 'bridge init'
    do j=1,5
        e=0
        e(j)=1
        call bridge_increments(b,e,inc,st)
        if (st/=qf_ok) error stop 'bridge'
        mt(:,j)=inc
    end do
    mt=matmul(mt,transpose(mt))
    do j=1,5
        mt(j,j)=mt(j,j)-1
    end do
    if (maxval(abs(mt))>4.e-15_dp) error stop 'bridge orthogonality'
    if (.not. ieee_is_nan(normal_quantile(0._dp))) error stop 'invalid quantile'
    m=heston_parameters(.04_dp,1.5_dp,.04_dp,.45_dp,-.65_dp)
    call heston_mc_shared_strip(side,100._dp,k,1._dp,.04_dp,.01_dp,m,256,8,4,43_int64,heston_mc_philox,a,rep)
    if (any(a%status/=qf_ok)) error stop 'Philox strip'
    s=heston_european_mc(side(1),100._dp,k(1),1._dp,.04_dp,.01_dp,m,256,8,43)
    if (s%status/=qf_ok .or. abs(s%price-rep(1,1))>1.e-13_dp) error stop 'same Philox paths'
    call heston_mc_shared_strip(side,100._dp,k,1._dp,.04_dp,.01_dp,m,256,11,4,43_int64,heston_mc_sobol_bridge,a,rep)
    if (any(a%status/=qf_ok)) error stop 'Sobol Heston strip'
    v=sum(rep,dim=2)/4
    if (maxval(abs(a%price-v))>1.e-14_dp) error stop 'replicate means'
    if (maxval(abs(a%standard_error-sqrt(sum((rep-spread(v,2,4))**2,dim=2)/12)))>1.e-14_dp) error stop 'replicate SE'
    if (maxval(rep(1,:))-minval(rep(1,:))<=1.e-8_dp) error stop 'independent scrambles'
    call heston_mc_shared_strip(side,100._dp,k,1._dp,.04_dp,.01_dp,m,257,8,4,43_int64,heston_mc_sobol,a)
    if (any(a%status/=qf_invalid)) error stop 'complete power-of-two blocks'
    m%sigma=0
    call heston_mc_shared_strip(side,100._dp,k,1._dp,.04_dp,.01_dp,m,256,8,4,43_int64,heston_mc_sobol,a)
    f=100*exp(.03_dp)
    d=exp(-.04_dp)
    if (any(a%status/=qf_ok) .or. any(a%standard_error/=0)) error stop 'deterministic limit'
    if (maxval(abs(a%price-black_price(side,f,k,d,.2_dp)))>1.e-13_dp) error stop 'Black limit'
    print *, 'Sobol Heston: QuantLib words, bridge covariance, Philox sharing, replicate SE and limits passed.'
end program

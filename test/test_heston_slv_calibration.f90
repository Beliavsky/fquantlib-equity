program test_heston_slv_calibration
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface,make_heston_leverage
    use qf_heston_slv_calibration, only: slv_particle_state,heston_slv_particle_step,slv_projection_result, &
                                        project_heston_leverage
    implicit none
    type(heston_parameters) :: p
    type(heston_leverage_surface) :: target
    type(slv_projection_result) :: fit,lag,again
    type(slv_particle_state) :: state
    real(dp) :: exact
    integer :: j

    p=heston_parameters(.04_dp,1.7_dp,.045_dp,.35_dp,-.6_dp)
    state=heston_slv_particle_step(100._dp,.04_dp,.025_dp,.04_dp,.025_dp,p,1.2_dp,.7_dp,-.3_dp)
    if (state%status/=qf_ok.or.abs(state%spot-102.90756834681491_dp)>2.e-12_dp.or. &
        abs(state%variance-.03629537971682012_dp)>2.e-14_dp) error stop 'QuantLib quadratic transition'
    state=heston_slv_particle_step(100._dp,.00015_dp,.1_dp,.04_dp,.025_dp,p,1.2_dp,-.2_dp,1.4_dp)
    if (state%status/=qf_ok.or.abs(state%spot-97.34682638402694_dp)>2.e-12_dp.or. &
        abs(state%variance-.017092850881463905_dp)>2.e-14_dp) error stop 'QuantLib variance tail transition'

    p=heston_parameters(.04_dp,2._dp,.09_dp,0._dp,-.6_dp)
    target=make_heston_leverage([0._dp,1._dp],[100._dp],reshape([.18_dp,.30_dp],[2,1]))
    fit=project_heston_leverage(100._dp,1._dp,.04_dp,.04_dp,p,target,[100._dp],4,128,4,31)
    lag=project_heston_leverage(100._dp,1._dp,.04_dp,.04_dp,p,target,[100._dp],4,128,4,31,.true.)
    if (fit%status/=qf_ok.or.lag%status/=qf_ok) error stop 'deterministic projection status'
    do j=2,5
        exact=sqrt(.09_dp-.05_dp*exp(-2*fit%times(j)))
        if (abs(fit%factors(j,1)-(.18_dp+.12_dp*fit%times(j))/exact)>1.e-14_dp) error stop 'aligned time'
        if (abs(lag%factors(j,1)-(.18_dp+.12_dp*fit%times(j-1))/exact)>1.e-14_dp) error stop 'upstream lag mode'
    end do
    p=heston_parameters(.04_dp,1.7_dp,.045_dp,.35_dp,-.6_dp)
    fit=project_heston_leverage(100._dp,.5_dp,.04_dp,.025_dp,p,target,[85._dp,100._dp,115._dp],32,4096,24,52)
    again=project_heston_leverage(100._dp,.5_dp,.04_dp,.025_dp,p,target,[85._dp,100._dp,115._dp],32,4096,24,52)
    if (fit%status/=qf_ok.or.again%status/=qf_ok) error stop 'particle projection status'
    if (any(abs(fit%factors-again%factors)>1.e-14_dp)) error stop 'particle repeatability'
    if (fit%max_forward_relative_error>.012_dp) error stop 'forward drift exceeds tolerance'
    fit=project_heston_leverage(100._dp,.5_dp,.04_dp,.025_dp,p,target,[100._dp,85._dp],32,4096,24,52)
    if (fit%status/=qf_invalid) error stop 'unsorted output spots accepted'
end program test_heston_slv_calibration

program bsm_hw_bermudan_demo
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result
    use qf_bsm_hw_bermudan, only: bsm_hw_bermudan_strip,hw_bermudan_result,bsm_hw_conditional_european
    implicit none
    type(exercise_schedule) :: exercise
    type(bsm_hw_parameters) :: m
    type(bsm_hw_result) :: cond(2)
    type(hw_bermudan_result) :: v(4)
    integer, parameter :: side(4)=[qf_put,qf_put,qf_call,qf_call]
    real(dp), parameter :: strike(4)=[95._dp,110._dp,95._dp,110._dp]
    integer :: status,i
    m=bsm_hw_parameters(.23_dp,.12_dp,.035_dp,.45_dp)
    call make_exercise_schedule([.75_dp,2._dp,3.5_dp],exercise,status)
    if (status/=qf_ok) error stop 'bad exercise dates'
    v=bsm_hw_bermudan_strip(side,100._dp,strike,5._dp,.04_dp,.01_dp,m,exercise,22000,75000,48297_int64)
    if (any(v%status/=qf_ok)) error stop 'Bermudan pricing failed'
    print '(a)','  Right    Strike      European      Bermudan       MC s.e.    Early fraction'
    do i=1,size(v)
        print '(a7,f10.2,4f14.6)',merge('Call','Put ',side(i)==qf_call),strike(i), &
            v(i)%european,v(i)%price,v(i)%standard_error,v(i)%early_fraction
    end do
    cond=bsm_hw_conditional_european(qf_put,85._dp,110._dp,2._dp,5._dp,.04_dp,.01_dp,m,[0._dp,.10_dp])
    if (any(cond%status/=qf_ok)) error stop 'continuation check failed'
    print '(a,2f12.6)','Put continuation at spot 85 and short rates 0%, 10%: ',cond%price
end program

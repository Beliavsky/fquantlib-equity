program vg_bermudan_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_variance_gamma, only: vg_parameters
    use qf_vg_bermudan, only: vg_bermudan_result,vg_bermudan_strip
    implicit none
    type(exercise_schedule) :: midyear,quarterly
    type(vg_bermudan_result) :: mid(6),quar(6)
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp), parameter :: k(6)=[85._dp,100._dp,120._dp,85._dp,100._dp,120._dp]
    type(vg_parameters), parameter :: model=vg_parameters(.22_dp,.21_dp,-.28_dp)
    integer :: i,status
    call make_exercise_schedule([.5_dp],midyear,status)
    if (status/=qf_ok) error stop 'Invalid midyear schedule'
    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],quarterly,status)
    if (status/=qf_ok) error stop 'Invalid quarterly schedule'
    mid=vg_bermudan_strip(side,100._dp,k,1._dp,.06_dp,.035_dp,model,midyear)
    quar=vg_bermudan_strip(side,100._dp,k,1._dp,.06_dp,.035_dp,model,quarterly)
    if (any(mid%status/=qf_ok) .or. any(quar%status/=qf_ok)) error stop 'VG rollback did not converge'
    print '(a)', ' Side     Strike       European       Midyear       Quarterly'
    do i=1,size(k)
        print '(a5,f10.2,3f14.6)',merge('Call','Put ',side(i)==qf_call),k(i),mid(i)%european,mid(i)%price,quar(i)%price
    end do
end program vg_bermudan_demo

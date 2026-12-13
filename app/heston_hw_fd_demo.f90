program heston_hw_fd_demo
    use qf_equity, only: dp,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    use qf_exercise
    implicit none
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(exercise_schedule) :: schedule
    type(heston_hw_fd_result) :: european(3),bermudan(3),american(3)
    real(dp), parameter :: k(3)=[90._dp,100._dp,110._dp]
    integer :: i,status
    m=heston_parameters(.05_dp,1.1_dp,.045_dp,.38_dp,-.55_dp)
    hw=heston_hw_rate_parameters(.09_dp,.018_dp)
    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],schedule,status)
    if (status/=qf_ok) error stop 'exercise schedule'
    call heston_hw_fd_price_strip(qf_put,100._dp,k,1._dp,.035_dp,.018_dp,m,hw,-.4_dp,european)
    call heston_hw_fd_price_strip(qf_put,100._dp,k,1._dp,.035_dp,.018_dp,m,hw,-.4_dp,bermudan,exercise=schedule)
    call heston_hw_fd_price_strip(qf_put,100._dp,k,1._dp,.035_dp,.018_dp,m,hw,-.4_dp,american,american=.true.)
    if (any(european%status/=qf_ok).or.any(bermudan%status/=qf_ok).or.any(american%status/=qf_ok)) &
        error stop 'nonconverged hybrid price'
    print '(a)', 'One-year puts, stock–rate correlation -0.40'
    print '(a)', '   Strike       European       Bermudan       American'
    do i=1,size(k)
        print '(f9.2,3f15.6)', k(i),european(i)%price,bermudan(i)%price,american(i)%price
    end do
end program

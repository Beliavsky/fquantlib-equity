program local_vol_demo
    use iso_fortran_env, only: error_unit
    use qf_equity, only: dp,qf_ok
    use qf_fd, only: fd_result, local_vol_fd_price,fd_status_name
    implicit none
    real(dp), parameter :: maturity=270._dp/365,r=.04_dp,q=.055_dp
    real(dp), parameter :: strikes(*)=[85._dp,100._dp,115._dp]
    type(fd_result) :: out
    character(20) :: arg
    integer :: i,side,early,nx,nt,ios

    nx=600
    nt=900
    if (command_argument_count()/=0) then
        if (command_argument_count()/=2) error stop 'usage: local_vol_demo [space_steps time_steps]'
        call get_command_argument(1,arg,status=ios)
        if (ios/=0 .or. verify(trim(arg),'0123456789')/=0) error stop 'invalid space steps'
        read(arg,*,iostat=ios) nx
        if (ios/=0) error stop 'invalid space steps'
        call get_command_argument(2,arg,status=ios)
        if (ios/=0 .or. verify(trim(arg),'0123456789')/=0) error stop 'invalid time steps'
        read(arg,*,iostat=ios) nt
        if (ios/=0) error stop 'invalid time steps'
    end if
    print '(a)', 'side,american,strike,price,delta,gamma'
    do early=0,1
        do side=-1,1,2
            do i=1,size(strikes)
                out=local_vol_fd_price(side,100._dp,strikes(i),maturity,r,q,smile,.32_dp,nx,nt, &
                    american=early==1,concentrated=.true.)
                if (out%status/=qf_ok) then
                    write(error_unit,'(a)') fd_status_name(out%status)
                    stop 2
                end if
                print '(i0,2(a,i0),3(a,es24.16e3))',side,',',early,',',nint(strikes(i)), &
                    ',',out%price,',',out%delta,',',out%gamma
            end do
        end do
    end do
contains
    pure real(dp) function smile(time,spot) result(vol)
        real(dp), intent(in) :: time,spot
        vol=.23_dp+.035_dp*time-.065_dp*tanh(1.7_dp*log(spot/100))
    end function smile
end program local_vol_demo

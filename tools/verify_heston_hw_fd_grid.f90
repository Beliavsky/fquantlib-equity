program verify_heston_hw_fd_grid
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    use qf_exercise
    implicit none
    integer, parameter :: days(5)=[365,1095,730,730,365]
    real(dp), parameter :: cor(5)=[0._dp,0._dp,-.6_dp,.6_dp,-.4_dp]
    real(dp), parameter :: strikes(3)=[85._dp,100._dp,115._dp]
    real(dp) :: t
    integer :: a,j,side,style,status
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(exercise_schedule) :: berm
    type(heston_hw_fd_result) :: results(3)
    m=heston_parameters(.05_dp,1.1_dp,.045_dp,.38_dp,-.55_dp)
    hw=heston_hw_rate_parameters(.09_dp,.018_dp)
    do a=1,5
        t=days(a)/365._dp
        do style=0,2
            if (a<5.and.style/=0) cycle
            if (a==5.and.style==0) cycle
            do side=qf_put,qf_call,2
                if (style==2.and.side==qf_call) cycle
                select case(style)
                case(0)
                    call heston_hw_fd_price_strip(side,100._dp,strikes,t,.035_dp,.018_dp,m,hw,cor(a),results, &
                                                  177,43,27,128)
                case(1)
                    call make_exercise_schedule([91._dp,182._dp,273._dp]/365,berm,status)
                    if (status/=qf_ok) error stop 'Bermudan schedule'
                    call heston_hw_fd_price_strip(side,100._dp,strikes,t,.035_dp,.018_dp,m,hw,cor(a),results, &
                                                  177,43,27,128,exercise=berm)
                case(2)
                    call heston_hw_fd_price_strip(side,100._dp,strikes,t,.035_dp,.018_dp,m,hw,cor(a),results, &
                                                  177,43,27,192,american=.true.)
                end select
                do j=1,size(strikes)
                    write(*,'(5(i0,1x),3(es24.15,1x))') a,days(a),style,side,results(j)%status, &
                        cor(a),strikes(j),results(j)%price
                end do
            end do
        end do
    end do
end program

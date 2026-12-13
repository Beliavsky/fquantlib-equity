program cev_exercise_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_cev_fd, only: cev_grid_result,cev_fd_strip,cev_spot_fd_strip
    implicit none
    real(dp), parameter :: k(6)=[.03_dp,.07_dp,.12_dp,.03_dp,.07_dp,.12_dp], &
        t=2._dp,s=.07_dp,alpha=.4_dp,beta=.5_dp,r=.15_dp
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(cev_grid_result) :: eu(6),berm(6),am(6)
    integer :: i,model
    do model=1,2
        if (model==1) then
            print '(a)','Driftless CEV'
            eu=cev_fd_strip(side,s,k,t,alpha,beta,r,900,1800)
            berm=cev_fd_strip(side,s,k,t,alpha,beta,r,900,1800,exercise_times=[1._dp])
            am=cev_fd_strip(side,s,k,t,alpha,beta,r,900,1800,american=.true.)
        else
            print '(a)','Equity spot CEV, zero dividend yield'
            eu=cev_spot_fd_strip(side,s,k,t,alpha,beta,r,0._dp,900,1800)
            berm=cev_spot_fd_strip(side,s,k,t,alpha,beta,r,0._dp,900,1800,exercise_times=[1._dp])
            am=cev_spot_fd_strip(side,s,k,t,alpha,beta,r,0._dp,900,1800,american=.true.)
        end if
        if (any(eu%status/=qf_ok) .or. any(berm%status/=qf_ok) .or. any(am%status/=qf_ok)) error stop 'grid failed'
        print '(a)', '  Right   Strike     European      Bermudan      American'
        do i=1,size(k)
            print '(a6,f10.4,3f14.8)',merge('Call','Put ',side(i)==qf_call),k(i),eu(i)%price,berm(i)%price,am(i)%price
        end do
    end do
end program

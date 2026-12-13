program cev_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_cev, only: cev_result,cev_european,cev_spot_european
    implicit none
    real(dp), parameter :: strikes(3)=[80._dp,100._dp,120._dp]
    type(cev_result) :: c(3),p(3),forward(3)
    integer :: i
    c=cev_spot_european(qf_call,100._dp,strikes,1._dp,1.5_dp,.5_dp,.05_dp,0._dp)
    p=cev_spot_european(qf_put,100._dp,strikes,1._dp,1.5_dp,.5_dp,.05_dp,0._dp)
    forward=cev_european(qf_call,100._dp,strikes,1._dp,1.5_dp,.5_dp,exp(-.05_dp))
    if (any(c%status/=qf_ok) .or. any(p%status/=qf_ok) .or. any(forward%status/=qf_ok)) error stop 'CEV failed'
    print '(a)','  Strike   Spot call    Spot put     Driftless call'
    do i=1,size(strikes)
        print '(f8.0,3f13.6)',strikes(i),c(i)%price,p(i)%price,forward(i)%price
    end do
end program

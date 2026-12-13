program heston_ptd_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_result
    use qf_heston_ptd, only: heston_ptd_bucket,heston_ptd_price_strip
    implicit none
    type(heston_ptd_bucket), parameter :: a=heston_ptd_bucket(1.6_dp,.035_dp,.44_dp,-.72_dp), &
        b=heston_ptd_bucket(3.1_dp,.075_dp,.72_dp,-.35_dp)
    real(dp), parameter :: k(6)=[85._dp,100._dp,120._dp,85._dp,100._dp,120._dp], e(2)=[.5_dp,1._dp]
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(heston_result) :: ab(6),ba(6)
    integer :: i
    ab=heston_ptd_price_strip(side,100._dp,k,1._dp,.037_dp,.012_dp,.041_dp,e,[a,b])
    ba=heston_ptd_price_strip(side,100._dp,k,1._dp,.037_dp,.012_dp,.041_dp,e,[b,a])
    if (any(ab%status/=qf_ok) .or. any(ba%status/=qf_ok)) error stop 'piecewise Heston pricing failed'
    print '(a)',' Right    Strike    A then B    B then A'
    do i=1,size(side)
        print '(a6,f10.2,2f12.6)',merge('Call','Put ',side(i)==qf_call),k(i),ab(i)%price,ba(i)%price
    end do
    print '(a,i0)', 'Characteristic-function evaluations for the shared A/B strip: ',ab(1)%evaluations
end program

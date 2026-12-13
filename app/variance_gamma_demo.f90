program variance_gamma_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_strip
    implicit none
    real(dp), parameter :: k(6)=[85._dp,100._dp,120._dp,85._dp,100._dp,120._dp]
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(vg_result) :: minus(6),plus(6)
    integer :: i
    minus=variance_gamma_strip(side,100._dp,k,1._dp,.04_dp,.015_dp,vg_parameters(.22_dp,.21_dp,-.28_dp))
    plus=variance_gamma_strip(side,100._dp,k,1._dp,.04_dp,.015_dp,vg_parameters(.22_dp,.21_dp,.28_dp))
    if (any(minus%status/=qf_ok) .or. any(plus%status/=qf_ok)) error stop 'Variance Gamma pricing failed'
    print '(a)',' Right    Strike    Negative skew   Positive skew'
    do i=1,size(side)
        print '(a6,f10.2,2f16.6)',merge('Call','Put ',side(i)==qf_call),k(i),minus(i)%price,plus(i)%price
    end do
    print '(a,i0)', 'Clock nodes for the entire negative-skew strip: ',minus(1)%evaluations
end program

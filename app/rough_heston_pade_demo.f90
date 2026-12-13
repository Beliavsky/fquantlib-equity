program rough_heston_pade_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters
    use qf_rough_heston
    implicit none
    type(rough_heston_parameters) :: model
    type(rough_heston_result) :: pade(6), reference(6)
    type(rough_heston_diagnostics) :: pd,rd
    integer, parameter :: sides(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp), parameter :: strike(6)=[97._dp,100._dp,103._dp,97._dp,100._dp,103._dp]
    integer :: i
    model=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    call rough_heston_price_strip(sides,100._dp,strike,30/365._dp,.03_dp,.01_dp,model,pade,pd,method=rough_heston_pade)
    call rough_heston_price_strip(sides,100._dp,strike,30/365._dp,.03_dp,.01_dp,model,reference,rd,1024)
    if (any(pade%status/=qf_ok).or.any(reference%status/=qf_ok)) error stop 'nonconverged rough Heston price'
    print '(a,l1)', 'Padé fell back to Adams: ',pd%used_adams_fallback
    print '(a)', '     Strike Side      Fast price      Adams price       Difference'
    do i=1,6
        print '(f11.2,2x,a,3f17.8)', strike(i),merge('Call',' Put',sides(i)==qf_call), &
              pade(i)%price,reference(i)%price,pade(i)%price-reference(i)%price
    end do
end program

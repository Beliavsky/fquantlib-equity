program rough_heston_demo
    use qf_equity, only: dp, qf_call, qf_put, qf_ok
    use qf_heston, only: heston_parameters
    use qf_rough_heston
    implicit none
    type(rough_heston_parameters) :: model
    type(rough_heston_result) :: quote(6)
    type(rough_heston_diagnostics) :: diag
    real(dp), parameter :: k(6)=[75._dp,100._dp,130._dp,75._dp,100._dp,130._dp]
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    integer :: i,j
    model=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    do i=1,3
        associate(t=>merge(.25_dp,real(i-1,dp),i==1))
            call rough_heston_price_strip(side,100._dp,k,t,.03_dp,0._dp,model,quote,diag)
            if (any(quote%status/=qf_ok)) error stop 'rough Heston demo failed'
            write(*,'(a,f6.2,a,i0)') 'Expiry ',t,' years; high-frequency nodes truncated: ',diag%truncated_nodes
            write(*,'(a)') '   Strike           Call            Put'
            do j=1,3
                write(*,'(f9.2,2f15.8)') k(j),quote(j)%price,quote(j+3)%price
            end do
        end associate
    end do
end program

program rough_heston_oracle_grid
    use qf_equity, only: dp,qf_call,qf_put
    use qf_heston, only: heston_parameters
    use qf_rough_heston
    implicit none
    integer, parameter :: dates(4)=[14,91,365,730]
    integer, parameter :: side(10)=[qf_call,qf_call,qf_call,qf_call,qf_call, &
                                    qf_put,qf_put,qf_put,qf_put,qf_put]
    real(dp), parameter :: k(10)=[90._dp,97._dp,100._dp,103._dp,110._dp, &
                                 90._dp,97._dp,100._dp,103._dp,110._dp]
    type(rough_heston_parameters) :: p(3)
    type(rough_heston_result) :: quote(10), refined(10)
    type(rough_heston_diagnostics) :: diag, finer_diag
    real(dp), parameter :: r(3)=[.03_dp,.04_dp,-.01_dp], q(3)=[0._dp,.02_dp,.015_dp]
    integer :: a,b,j
    p(1)=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    p(2)=rough_heston_parameters(heston_parameters(.06_dp,1.1_dp,.05_dp,.28_dp,-.45_dp),.23_dp)
    p(3)=rough_heston_parameters(heston_parameters(.025_dp,.7_dp,.035_dp,.32_dp,.35_dp),.38_dp)
    do a=1,3
        do b=1,4
            call rough_heston_price_strip(side,100._dp,k,dates(b)/365._dp,r(a),q(a),p(a),quote,diag)
            call rough_heston_price_strip(side,100._dp,k,dates(b)/365._dp,r(a),q(a),p(a),refined,finer_diag,1024)
            do j=1,10
                write(*,'(6(i0,1x),3(es25.16,1x))') a,dates(b),side(j),quote(j)%status,refined(j)%status, &
                    diag%truncated_nodes,k(j),quote(j)%price,refined(j)%price
            end do
        end do
    end do
end program

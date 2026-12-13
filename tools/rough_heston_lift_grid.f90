program rough_heston_lift_grid
    use qf_equity, only: dp,qf_call,qf_put
    use qf_heston, only: heston_parameters
    use qf_rough_heston
    implicit none
    integer, parameter :: dates(*)=[7,14,30,91,365,730]
    integer, parameter :: side(14)=[1,1,1,1,1,1,1,-1,-1,-1,-1,-1,-1,-1]
    real(dp), parameter :: k(14)=[80._dp,90._dp,97._dp,100._dp,103._dp,110._dp,120._dp, &
                                  80._dp,90._dp,97._dp,100._dp,103._dp,110._dp,120._dp]
    type(rough_heston_parameters) :: p(5)
    type(rough_heston_result) :: fast(14), ref(14), coarse(14), pade(14), fine_lift(14)
    type(rough_heston_diagnostics) :: diag, other
    real(dp), parameter :: r=.03_dp, q=.01_dp
    real(dp) :: t0,t1,t2,t3,t,ta,tp
    integer :: a,b,j,repetition,n,mode
    integer, parameter :: counts(*)=[8,20,40,80]
    p(1)=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    p(2)=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,.3_dp),.1_dp)
    p(3)=rough_heston_parameters(heston_parameters(.06_dp,1.1_dp,.05_dp,.28_dp,-.45_dp),.23_dp)
    p(4)=rough_heston_parameters(heston_parameters(.05_dp,1.5_dp,.04_dp,.5_dp,-.75_dp),.5_dp)
    p(5)=rough_heston_parameters(heston_parameters(.0225_dp,1.5_dp,.06_dp,.65_dp,-.8_dp),.05_dp)
    do a=1,size(p)
        do b=1,size(dates)
            t=dates(b)/365._dp
            call cpu_time(t0)
            call rough_heston_price_strip(side,100._dp,k,t,r,q,p(a),coarse,other,512)
            call cpu_time(t1)
            ta=t1-t0
            call rough_heston_price_strip(side,100._dp,k,t,r,q,p(a),ref,other,1024)
            call rough_heston_price_strip(side,100._dp,k,t,r,q,p(a),pade,other,512,rough_heston_pade,.false.)
            do mode=1,size(counts)
                n=counts(mode)
                call cpu_time(t2)
                do repetition=1,5
                    call rough_heston_price_strip(side,100._dp,k,t,r,q,p(a),fast,diag,512, &
                                                  rough_heston_lifted,.false.,n)
                end do
                call cpu_time(t3)
                tp=(t3-t2)/5
                call rough_heston_price_strip(side,100._dp,k,t,r,q,p(a),fine_lift,other,1024, &
                                              rough_heston_lifted,.false.,n)
                do j=1,size(k)
                    write(*,'(10(i0,1x),8(es25.16,1x))') a,dates(b),side(j),n,fast(j)%status,ref(j)%status, &
                        coarse(j)%status,pade(j)%status,fine_lift(j)%status,diag%truncated_nodes, &
                        k(j),fast(j)%price,ref(j)%price,coarse(j)%price,pade(j)%price,fine_lift(j)%price,ta,tp
                end do
            end do
        end do
    end do
end program

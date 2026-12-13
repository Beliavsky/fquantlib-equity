program bsm_vasicek_strip
    use, intrinsic :: iso_fortran_env,only: input_unit
    use qf_equity,only: dp
    use qf_bsm_vasicek,only: bsm_vasicek_parameters,bsm_vasicek_result,bsm_vasicek_price_strip
    implicit none
    type(bsm_vasicek_parameters) :: p
    type(bsm_vasicek_result),allocatable :: out(:)
    real(dp),allocatable :: strike(:)
    integer,allocatable :: side(:)
    real(dp) :: spot,t,q
    integer :: n,i,ios
    read(input_unit,*,iostat=ios) spot,t,q,p,n
    if (ios/=0) error stop 'expected spot T q r0 a b rate_vol equity_vol rho lambda count'
    if (n<1.or.n>100000) error stop 'invalid strike count'
    allocate(out(n),strike(n),side(n))
    do i=1,n
        read(input_unit,*,iostat=ios) side(i),strike(i)
        if (ios/=0) error stop 'expected side (+1 call or -1 put) and strike'
    end do
    call bsm_vasicek_price_strip(side,spot,strike,t,q,p,out)
    print '(a)','side,strike,price,discount,forward,total_variance,equity_variance,rate_variance,cross_variance,status'
    do i=1,n
        print '(i0,a,8(es25.16e3,a),i0)',side(i),',',strike(i),',',out(i)%price,',',out(i)%discount,',', &
            out(i)%forward,',',out(i)%total_variance,',',out(i)%equity_variance,',',out(i)%rate_variance,',', &
            out(i)%cross_variance,',',out(i)%status
    end do
end program bsm_vasicek_strip

program merton_strip_prices
    use iso_fortran_env, only: int64,iostat_end
    use qf_equity, only: dp
    use qf_merton
    use qf_heston, only: heston_parameters,bates_jumps,heston_result,bates_price_strip
    implicit none
    type(merton_parameters) :: m
    type(heston_parameters) :: sv
    type(bates_jumps) :: jm
    type(merton_result), allocatable :: out(:)
    type(heston_result), allocatable :: bates(:)
    integer, allocatable :: side(:)
    real(dp), allocatable :: k(:)
    integer :: n,reps,method,i,j,ios,fallbacks
    integer(int64) :: evals
    real(dp) :: s,t,r,q,a,b
    ! Header: rows repetitions method spot time rate yield diffusion_vol lambda log_jump_mean log_jump_sd
    ! Then rows of side (+1 call,-1 put) and strike. Method 0 Merton; 1 Bates benchmark.
    do
        read(*,*,iostat=ios) n,reps,method,s,t,r,q,m%volatility,m%intensity,m%log_mean,m%log_stddev
        if (ios==iostat_end) exit
        if (ios/=0 .or. n<1 .or. n>4096 .or. reps<1 .or. reps>100000) error stop 'invalid header'
        allocate(out(n),bates(n),side(n),k(n))
        do i=1,n
            read(*,*,iostat=ios) side(i),k(i)
            if (ios/=0) error stop 'invalid contract row'
        end do
        call cpu_time(a)
        select case(method)
        case(0)
            do j=1,reps
                call merton_strip(side,s,k,t,r,q,m,out)
            end do
        case(1)
            sv=heston_parameters(m%volatility**2,1._dp,m%volatility**2,0._dp,0._dp)
            jm=bates_jumps(m%intensity,m%log_mean,m%log_stddev)
            do j=1,reps
                call bates_price_strip(side,s,k,t,r,q,sv,jm,bates,evals,fallbacks,tolerance=1.e-10_dp)
            end do
        case default
            error stop 'unknown method'
        end select
        call cpu_time(b)
        write(*,'(a,1x,es26.16e3)') 'strip_seconds',(b-a)/reps
        if (method==0) then
            do i=1,n
                write(*,'(2(i0,1x),*(es26.16e3,1x))') out(i)%status,out(i)%terms,out(i)%price,out(i)%delta, &
                    out(i)%gamma,out(i)%vega,out(i)%theta,out(i)%rho,out(i)%dividend_rho,out(i)%price_tail_bound
            end do
        else
            do i=1,n
                write(*,'(2(i0,1x),es26.16e3)') bates(i)%status,bates(i)%evaluations,bates(i)%price
            end do
        end if
        deallocate(out,bates,side,k)
    end do
end program

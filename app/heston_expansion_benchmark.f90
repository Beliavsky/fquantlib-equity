program heston_expansion_benchmark
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_result,heston_price_strip,heston_cos_price_strip
    use qf_heston_expansion, only: heston_parameters,heston_expansion_result,heston_expansion_price_strip, &
        heston_expansion_price
    implicit none
    integer, parameter :: n=101
    type(heston_parameters), parameter :: model=heston_parameters(.04_dp,1.5_dp,.04_dp,.4_dp,-.7_dp)
    character(12), parameter :: names(8)=[character(12)::'lpp2','lpp3','forde','cos','fourier','lpp2_scalar', &
        'lpp3_scalar','forde_scalar']
    integer, parameter :: reps(8)=[10000,10000,10000,1000,200,1000,1000,1000]
    real(dp) :: strike(n),s,beg,finish,check
    integer :: side(n),method,i,j,fallbacks
    integer(int64) :: evals
    type(heston_expansion_result) :: exp_prices(n)
    type(heston_result) :: ref(n)
    do i=1,n
        strike(i)=77.5_dp+.5_dp*(i-1)
        side(i)=merge(qf_put,qf_call,strike(i)<=102._dp)
    end do
    print '(a)', 'method,repeats,strikes,cpu_microseconds_per_strip,average_price_checksum'
    do method=1,size(names)
        check=0
        call cpu_time(beg)
        do j=1,reps(method)
            s=100+real(mod(j-1,20),dp)*.001_dp
            select case(method)
            case(1:3)
                call heston_expansion_price_strip(side,s,strike,1._dp,.03_dp,.01_dp,model,method,exp_prices)
                if (any(exp_prices%status/=qf_ok)) error stop 'expansion'
                check=check+sum(exp_prices%price)
            case(4)
                call heston_cos_price_strip(side,s,strike,1._dp,.03_dp,.01_dp,model,ref,evals,fallbacks)
                if (any(ref%status/=qf_ok)) error stop 'COS'
                check=check+sum(ref%price)
            case(5)
                call heston_price_strip(side,s,strike,1._dp,.03_dp,.01_dp,model,ref,evals,fallbacks)
                if (any(ref%status/=qf_ok)) error stop 'Fourier'
                check=check+sum(ref%price)
            case(6:8)
                exp_prices=heston_expansion_price(side,s,strike,1._dp,.03_dp,.01_dp,model,method-5)
                if (any(exp_prices%status/=qf_ok)) error stop 'scalar expansion'
                check=check+sum(exp_prices%price)
            end select
        end do
        call cpu_time(finish)
        print '(a,",",i0,",",i0,",",f13.5,",",f14.8)', trim(names(method)),reps(method),n, &
            1.e6_dp*(finish-beg)/reps(method), check/(reps(method)*n)
    end do
end program

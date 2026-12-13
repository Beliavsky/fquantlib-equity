program european_basket
    use iso_fortran_env, only: input_unit, output_unit, int64
    use qf_equity, only: dp
    use qf_basket_european, only: basket_option_result, basket_mc_stats, basket_max_assets, european_basket_strip
    implicit none
    type(basket_option_result), allocatable :: row(:)
    type(basket_mc_stats) :: st
    real(dp), allocatable :: f(:), v(:), w(:), c(:,:), k(:), replicates(:,:)
    integer, allocatable :: side(:)
    real(dp) :: t,d
    integer(int64) :: seed
    integer :: cases,n,m,paths,reps,mode,i,j,b,io

    read(input_unit,*,iostat=io) cases
    if (io/=0) error stop 'expected case count'
    if (cases<1 .or. cases>10000) error stop 'invalid case count'
    write(output_unit,'(a)') 'case,leg,side,strike,status,price,se,forward,sampled_forward,forward_se,' // &
        'rank,analytic,positive_paths,replicate_prices'
    do i=1,cases
        read(input_unit,*,iostat=io) n,m,t,d,mode,paths,reps,seed
        if (io/=0) error stop 'expected assets, legs, maturity, discount, mode, paths, reps, seed'
        if (n<1 .or. n>basket_max_assets .or. m<1 .or. m>4096 .or. reps<2 .or. reps>128) error stop 'invalid sizes'
        allocate(f(n),v(n),w(n),c(n,n),k(m),side(m),row(m),replicates(m,reps))
        do j=1,n
            read(input_unit,*,iostat=io) f(j),v(j),w(j)
            if (io/=0) error stop 'expected forward, vol, holdings'
        end do
        do j=1,n
            read(input_unit,*,iostat=io) c(j,:)
            if (io/=0) error stop 'expected correlation row'
        end do
        do j=1,m
            read(input_unit,*,iostat=io) side(j),k(j)
            if (io/=0) error stop 'expected side, strike'
        end do
        call european_basket_strip(f,v,w,c,t,d,side,k,paths,reps,seed,mode,row,st,replicates)
        do j=1,m
            write(output_unit,'(i0,2(",",i0),",",es24.16e3,",",i0,5(",",es24.16e3),",",i0,",",l1,",",i0,",")', &
                advance='no') i,j,side(j),k(j),row(j)%status,row(j)%price,row(j)%standard_error,st%forward, &
                st%sampled_forward,st%forward_standard_error,st%factor_rank,st%analytic,row(j)%positive_paths
            do b=1,reps
                if (b>1) write(output_unit,'(a)',advance='no') ';'
                write(output_unit,'(es24.16e3)',advance='no') replicates(j,b)
            end do
            write(output_unit,'()')
        end do
        deallocate(f,v,w,c,k,side,row,replicates)
    end do
end program european_basket

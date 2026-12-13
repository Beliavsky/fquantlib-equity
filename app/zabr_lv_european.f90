program zabr_lv_european
    use iso_fortran_env, only: input_unit,iostat_end
    use qf_equity, only: dp
    use qf_zabr, only: zabr_parameters,zabr_local_normal_vol
    use qf_zabr_lv, only: zabr_lv_result,zabr_lv_strip
    implicit none
    integer :: ios,n,nx,nt,ref,i,reps
    integer, allocatable :: side(:)
    real(dp) :: f,t,df,domain,cpu0,cpu1
    real(dp), allocatable :: k(:)
    type(zabr_parameters) :: m
    type(zabr_lv_result), allocatable :: value(:)
    do
        read(input_unit,*,iostat=ios) f,t,df,m,nx,nt,ref,domain,n,reps
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'expected F T discount alpha beta nu rho gamma nx nt reference domain rows repeats'
        if (n<1.or.n>10000.or.reps<1.or.reps>10000) error stop 'invalid row count or repeats'
        allocate(side(n),k(n),value(n))
        do i=1,n
            read(input_unit,*) side(i),k(i)
        end do
        call cpu_time(cpu0)
        do i=1,reps
            call zabr_lv_strip(side,f,k,t,df,m,value,nx,nt,ref==1,domain)
        end do
        call cpu_time(cpu1)
        write(*,'(a,1x,es25.16e3)') 'seconds',(cpu1-cpu0)/reps
        write(*,'(a)') 'status,strike,price,normal_local_vol'
        do i=1,n
            write(*,'(i0,3(a,es25.16e3))') value(i)%status,',',k(i),',',value(i)%price,',',zabr_local_normal_vol(f,k(i),m)
        end do
        deallocate(side,k,value)
    end do
end program zabr_lv_european

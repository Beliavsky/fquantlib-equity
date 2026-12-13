program fd_trbdf2_benchmark
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_fd, only: fd_result
    use qf_fd_strip, only: finite_difference_strip
    implicit none
    type(fd_result), allocatable :: g(:)
    type(cash_dividends) :: dividends
    integer, allocatable :: side(:)
    real(dp), allocatable :: k(:),times(:),cash(:)
    integer :: n,nx,nt,reps,scheme,am,nd,j,rc
    real(dp) :: spot,t,r,q,vol,a,b
    ! Header: rows nx nt reps scheme american cash_count spot time r q vol.
    ! Cash rows: time_from_valuation amount. Contract rows: side strike.
    do
        read(*,*,iostat=rc) n,nx,nt,reps,scheme,am,nd,spot,t,r,q,vol
        if (rc==iostat_end) exit
        if (rc/=0 .or. n<1 .or. n>4096 .or. reps<1 .or. reps>10000 .or. nd<0 .or. nd>256) &
            error stop 'invalid header'
        allocate(g(n),side(n),k(n),times(nd),cash(nd))
        do j=1,nd
            read(*,*,iostat=rc) times(j),cash(j)
            if (rc/=0) error stop 'invalid cash row'
        end do
        call make_cash_dividends(times,cash,dividends,rc)
        if (rc/=qf_ok) error stop 'invalid cash schedule'
        do j=1,n
            read(*,*,iostat=rc) side(j),k(j)
            if (rc/=0) error stop 'invalid option row'
        end do
        call cpu_time(a)
        do j=1,reps
            g=finite_difference_strip(side,spot,k,t,r,q,vol,nx,nt,american=am==1,dividends=dividends,time_scheme=scheme)
        end do
        call cpu_time(b)
        write(*,'(a,1x,es26.16e3)') 'strip_seconds',(b-a)/reps
        do j=1,n
            write(*,'(2(i0,1x),3(es26.16e3,1x),l1)') g(j)%status,g(j)%max_policy_iterations, &
                g(j)%price,g(j)%delta,g(j)%gamma,g(j)%extra_implicit
        end do
        deallocate(g,side,k,times,cash)
    end do
end program

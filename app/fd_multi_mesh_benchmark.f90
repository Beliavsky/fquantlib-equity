program fd_multi_mesh_benchmark
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_fd, only: fd_result
    use qf_fd_strip, only: finite_difference_strip
    use qf_fd_mesh, only: multi_concentrated_log_grid
    implicit none
    type(fd_result), allocatable :: g(:)
    type(cash_dividends) :: dividends
    integer, allocatable :: side(:)
    real(dp), allocatable :: k(:),times(:),cash(:),anchors(:)
    integer :: n,nx,nt,reps,scheme,am,nd,na,j,rc
    real(dp) :: spot,t,r,q,vol,a,b
    real(dp), allocatable :: nodes(:)
    logical :: ok
    character(12) :: arg

    call get_command_argument(1,arg)
    if (trim(arg)=="nodes") then
        do
            read(*,*,iostat=rc) nx,spot,na,am
            if (rc==iostat_end) exit
            if (rc/=0 .or. nx<2 .or. nx>4096 .or. na<0 .or. na>16) error stop "invalid node header"
            allocate(nodes(0:nx),anchors(na))
            if (na>0) read(*,*) anchors
            call multi_concentrated_log_grid(spot,anchors,nodes,ok,pin_spot=am==1)
            if (.not. ok) error stop "invalid node request"
            write(*,'(es26.16e3)') nodes
            deallocate(nodes,anchors)
        end do
        stop
    end if
    ! Header: rows nx nt reps scheme american cash_count anchor_count spot time r q vol.
    ! Cash rows: time_from_valuation amount. Contract rows: side strike.
    do
        read(*,*,iostat=rc) n,nx,nt,reps,scheme,am,nd,na,spot,t,r,q,vol
        if (rc==iostat_end) exit
        if (rc/=0 .or. n<1 .or. n>4096 .or. reps<1 .or. reps>10000 .or. nd<0 .or. nd>256 .or. na<0 .or. na>16) &
            error stop 'invalid header'
        allocate(g(n),side(n),k(n),times(nd),cash(nd),anchors(na))
        do j=1,nd
            read(*,*,iostat=rc) times(j),cash(j)
            if (rc/=0) error stop 'invalid cash row'
        end do
        call make_cash_dividends(times,cash,dividends,rc)
        if (rc/=qf_ok) error stop 'invalid cash schedule'
        if (na>0) read(*,*) anchors
        do j=1,n
            read(*,*,iostat=rc) side(j),k(j)
            if (rc/=0) error stop 'invalid option row'
        end do
        call cpu_time(a)
        do j=1,reps
            g=finite_difference_strip(side,spot,k,t,r,q,vol,nx,nt,american=am==1,dividends=dividends, &
                time_scheme=scheme,mesh_strikes=anchors)
        end do
        call cpu_time(b)
        write(*,'(a,1x,es26.16e3)') 'strip_seconds',(b-a)/reps
        do j=1,n
            write(*,'(2(i0,1x),3(es26.16e3,1x),l1)') g(j)%status,g(j)%max_policy_iterations, &
                g(j)%price,g(j)%delta,g(j)%gamma,g(j)%extra_implicit
        end do
        deallocate(g,side,k,times,cash,anchors)
    end do
end program

program sobol_words_driver
    use iso_fortran_env, only: int64,iostat_end
    use qf_equity, only: dp,qf_ok
    use qf_sobol_bridge
    implicit none
    type(sobol_plan) :: p
    type(bridge_plan) :: bridge
    integer :: n,reps,i,st,j,ts
    integer(int64) :: seed
    integer(int64), allocatable :: w(:)
    real(dp), allocatable :: z(:),b(:)
    do
        read(*,*,iostat=st) n,reps,seed,ts
        if (st==iostat_end) exit
        if (st/=0) error stop 'invalid case'
        allocate(w(n),z(n),b(n))
        call make_sobol(p,n,seed,st)
        if (st/=qf_ok) error stop 'invalid Sobol plan'
        if (ts/=0) then
            if (2*ts/=n) error stop 'invalid dimensions'
            call make_bridge(bridge,ts,st)
        end if
        do i=1,reps
            call sobol_words(p,int(i-1,int64),w,st)
            if (st/=qf_ok) error stop 'invalid Sobol vector'
            if (ts==0) then
                write(*,'(*(i0,1x))') w
            else
                call sobol_gaussians(p,int(i-1,int64),z,st)
                do j=1,2
                    call bridge_increments(bridge,z(j::2),b(j::2),st)
                end do
                write(*,'(*(es26.16e3,1x))') b
            end if
        end do
        deallocate(w,z,b)
    end do
end program

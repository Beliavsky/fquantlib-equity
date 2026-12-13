program vg_fft_strip
    use iso_fortran_env, only: input_unit,iostat_end
    use qf_equity, only: dp
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_discount_strip
    use qf_vg_fft, only: vg_fft_info,variance_gamma_fft_discount_strip,variance_gamma_fft_grid
    implicit none
    integer :: n,nrep,method,nfft,ios,j,i
    integer, allocatable :: side(:)
    real(dp), allocatable :: k(:)
    type(vg_result), allocatable :: out(:)
    type(vg_parameters) :: model
    type(vg_fft_info) :: info
    real(dp) :: s,t,df,qdf,control,t0,t1,qtol,scale
    ! One batch per expiry on stdin. Header:
    ! count reps method grid_size spot time rate_df yield_df sigma nu theta control
    ! Methods: 0 guarded (absolute price tolerance), 1 quadrature (absolute price
    ! tolerance translated to relative integration tolerance), 2 raw (log spacing).
    ! Follow with count lines, each containing side (+1/-1) and strike.
    do
        read(input_unit,*,iostat=ios) n,nrep,method,nfft,s,t,df,qdf,model%sigma,model%nu,model%theta,control
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'invalid strip header'
        if (n<1 .or. n>4096 .or. nrep<1 .or. nrep>100000) error stop 'invalid batch size or repetitions'
        allocate(side(n),k(n),out(n))
        do j=1,n
            read(input_unit,*,iostat=ios) side(j),k(j)
            if (ios/=0) error stop 'invalid strike row'
        end do
        info=vg_fft_info()
        qtol=control
        if (method==1) then
            if (df<=0 .or. qdf<=0) error stop 'discount factors must be positive'
            scale=max(df*maxval(k),s*qdf)
            if (scale<=0 .or. control<=0) error stop 'invalid quadrature tolerance'
            qtol=max(1.e-13_dp,min(1.e-5_dp,.25_dp*control/scale))
        end if
        call cpu_time(t0)
        do i=1,nrep
            select case(method)
            case(0)
                call variance_gamma_fft_discount_strip(side,s,k,t,df,qdf,model,out,info,control)
            case(1)
                out=variance_gamma_discount_strip(side,s,k,t,df,qdf,model,qtol)
            case(2)
                call variance_gamma_fft_grid(side,s,k,t,df,qdf,model,control,nfft,out)
            case default
                error stop 'unknown pricing method'
            end select
        end do
        call cpu_time(t1)
        write(*,'(a,2(1x,i0),1x,es24.16)') 'batch',info%route,info%transforms,(t1-t0)/nrep
        do j=1,n
            write(*,'(i0,2(1x,es24.16),1x,i0)') out(j)%status,out(j)%price,out(j)%estimated_error,out(j)%evaluations
        end do
        deallocate(side,k,out)
    end do
end program vg_fft_strip

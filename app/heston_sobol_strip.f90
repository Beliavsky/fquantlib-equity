program heston_sobol_strip
    use iso_fortran_env, only: int64,iostat_end
    use qf_equity, only: dp,qf_ok
    use qf_heston, only: heston_parameters,heston_result,heston_cos_price_strip
    use qf_heston_rqmc, only: heston_rqmc_result,heston_mc_shared_strip
    implicit none
    integer :: n,paths,steps,reps,mode,st,j,i,fallback
    integer(int64) :: seed,evals
    integer, allocatable :: side(:)
    real(dp), allocatable :: k(:),samples(:,:)
    type(heston_result), allocatable :: ref(:)
    type(heston_rqmc_result), allocatable :: est(:)
    type(heston_parameters) :: m
    real(dp) :: s,t,r,q,a,b
    ! Batch header: rows paths_per_replicate steps replicates seed method
    !               spot years rate yield v0 kappa theta vol_of_vol rho
    ! Then each option: side strike. Method 0 Philox; 1 Sobol; 2 Sobol bridge.
    do
        read(*,*,iostat=st) n,paths,steps,reps,seed,mode,s,t,r,q,m%v0,m%kappa,m%theta,m%sigma,m%rho
        if (st==iostat_end) exit
        if (st/=0 .or. n<1 .or. n>4096 .or. reps<2 .or. reps>256) error stop 'invalid batch'
        allocate(side(n),k(n),samples(n,reps),ref(n),est(n))
        do i=1,n
            read(*,*,iostat=st) side(i),k(i)
            if (st/=0) error stop 'invalid contract'
        end do
        call heston_cos_price_strip(side,s,k,t,r,q,m,ref,evals,fallback,1.e-11_dp)
        call cpu_time(a)
        call heston_mc_shared_strip(side,s,k,t,r,q,m,paths,steps,reps,seed,mode,est,samples)
        call cpu_time(b)
        write(*,'(a,1x,es26.16e3)') 'batch_seconds',b-a
        write(*,'(a)') 'status ref_status strike price standard_error reference replicate_prices'
        do i=1,n
            write(*,'(2(i0,1x),*(es26.16e3,1x))') est(i)%status,ref(i)%status,k(i),est(i)%price,est(i)%standard_error, &
                ref(i)%price,(samples(i,j),j=1,reps)
        end do
        deallocate(side,k,samples,ref,est)
    end do
end program

program bates_det_jump_european
    use, intrinsic :: iso_fortran_env, only: input_unit,iostat_end,int64
    use qf_equity, only: dp
    use qf_bates, only: heston_parameters,heston_result,bates_jump_intensity,bates_cumulative_intensity, &
        bates_det_jump_price_strip,bates_double_exp_det_jump_price_strip
    implicit none
    type(heston_parameters) :: h
    type(bates_jump_intensity) :: profile
    type(heston_result), allocatable :: output(:)
    real(dp), allocatable :: strike(:)
    integer, allocatable :: side(:)
    real(dp) :: s,t,r,q,j1,j2,p,mass
    integer :: n,i,ios,strip,nf,kind
    integer(int64) :: ne

    print '(a)', 'strip,row,price,estimated_error,status,strip_cf_evaluations,strip_scalar_fallbacks,cumulative_intensity'
    strip=0
    do
        read(input_unit,*,iostat=ios) kind,n,s,t,r,q,h,profile,j1,j2,p
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Expected: kind n S T r q v0 kappa theta sigma rho lambda0 kappaLambda thetaLambda j1 j2 p'
        if (n<1.or.n>100000.or.(kind/=0.and.kind/=1)) error stop 'Invalid strip size or jump kind'
        allocate(output(n),side(n),strike(n))
        do i=1,n
            read(input_unit,*,iostat=ios) side(i),strike(i)
            if (ios/=0) error stop 'Expected side strike'
        end do
        mass=bates_cumulative_intensity(t,profile)
        if (kind==0) then
            call bates_det_jump_price_strip(side,s,strike,t,r,q,h,profile,j1,j2,output,ne,nf)
        else
            call bates_double_exp_det_jump_price_strip(side,s,strike,t,r,q,h,profile,j1,j2,p,output,ne,nf)
        end if
        strip=strip+1
        do i=1,n
            print '(i0,a,i0,2(a,es24.16e3),3(a,i0),a,es24.16e3)',strip,',',i,',',output(i)%price,',', &
                output(i)%estimated_error,',',output(i)%status,',',ne,',',nf,',',mass
        end do
        deallocate(output,side,strike)
    end do
end program

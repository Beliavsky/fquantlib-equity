program bates_double_exp_european
    use, intrinsic :: iso_fortran_env, only: input_unit,iostat_end,int64
    use qf_equity, only: dp
    use qf_bates, only: heston_parameters,heston_result,bates_double_exp_jumps,bates_double_exp_price_strip
    implicit none
    type(heston_parameters) :: model
    type(bates_double_exp_jumps) :: jumps
    type(heston_result), allocatable :: output(:)
    real(dp), allocatable :: strike(:)
    integer, allocatable :: side(:)
    real(dp) :: spot,maturity,rate,yield
    integer :: n, i, ios, strip, nf
    integer(int64) :: ne

    print '(a)', 'strip,row,price,estimated_error,status,strip_cf_evaluations,strip_scalar_fallbacks'
    strip = 0
    do
        read(input_unit,*,iostat=ios) n,spot,maturity,rate,yield,model%v0,model%kappa,model%theta,model%sigma,model%rho, &
            jumps%intensity,jumps%up_mean,jumps%down_mean,jumps%up_probability
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'Expected: n spot maturity rate yield v0 kappa theta sigma rho lambda up_mean down_mean up_probability.'
        if (n < 1 .or. n > 100000) error stop 'Invalid strip size'
        allocate(output(n),side(n),strike(n))
        do i=1,n
            read(input_unit,*,iostat=ios) side(i),strike(i)
            if (ios /= 0) error stop 'Expected side strike.'
        end do
        call bates_double_exp_price_strip(side,spot,strike,maturity,rate,yield,model,jumps,output,ne,nf)
        strip = strip+1
        do i=1,n
            print '(i0,a,i0,2(a,es24.16e3),3(a,i0))',strip,',',i,',',output(i)%price,',',output(i)%estimated_error, &
                ',',output(i)%status,',',ne,',',nf
        end do
        deallocate(output,side,strike)
    end do
end program bates_double_exp_european

program heston_expansion_strip
    use, intrinsic :: iso_fortran_env, only: int64,input_unit
    use qf_equity, only: dp
    use qf_heston, only: heston_result,heston_price_strip,heston_cos_price_strip
    use qf_heston_expansion, only: heston_parameters,heston_expansion_result,heston_expansion_price_strip
    implicit none
    type(heston_parameters) :: model
    type(heston_expansion_result), allocatable :: approx(:,:)
    type(heston_result), allocatable :: cosine(:),fourier(:)
    real(dp) :: s,t,r,q
    real(dp), allocatable :: strike(:)
    integer, allocatable :: side(:)
    integer :: n,i,j,ios,fallbacks
    integer(int64) :: evaluations
    print '(a)', 'side,strike,lpp2,lpp2_status,lpp2_floored,lpp3,lpp3_status,lpp3_floored,'// &
        'forde,forde_status,forde_floored,cos,cos_status,fourier,fourier_status'
    do
        read(input_unit,*,iostat=ios) n,s,t,r,q,model%v0,model%kappa,model%theta,model%sigma,model%rho
        if (is_iostat_end(ios)) exit
        if (ios/=0.or.n<1.or.n>10000) error stop 'invalid strip header'
        allocate(strike(n),side(n),cosine(n),fourier(n),approx(n,3))
        do i=1,n
            read(input_unit,*) side(i),strike(i)
        end do
        do j=1,3
            call heston_expansion_price_strip(side,s,strike,t,r,q,model,j,approx(:,j))
        end do
        call heston_cos_price_strip(side,s,strike,t,r,q,model,cosine,evaluations,fallbacks)
        call heston_price_strip(side,s,strike,t,r,q,model,fourier,evaluations,fallbacks)
        do i=1,n
            write(*,'(i0,",",es24.16,",",3(es24.16,",",i0,",",i0,","),es24.16,",",i0,",",es24.16,",",i0)') &
                side(i),strike(i),(approx(i,j)%price,approx(i,j)%status,merge(1,0,approx(i,j)%floored),j=1,3), &
                cosine(i)%price,cosine(i)%status,fourier(i)%price,fourier(i)%status
        end do
        deallocate(strike,side,cosine,fourier,approx)
    end do
end program

program zabr_fd_european
    use iso_fortran_env, only: input_unit,iostat_end
    use qf_equity, only: dp
    use qf_zabr, only: zabr_parameters,zabr_price_result,zabr_european_price,zabr_lognormal
    use qf_zabr_fd, only: zabr_fd_result,zabr_fd_price
    implicit none
    integer :: ios,side,nx,ny,nt,ref
    real(dp) :: f,k,t,df,domain,cpu0,cpu1
    type(zabr_parameters) :: m
    type(zabr_fd_result) :: fd
    type(zabr_price_result) :: lead
    print '(a)', 'status,fd,short_status,short,cpu_seconds'
    do
        read(input_unit,*,iostat=ios) side,f,k,t,df,m,nx,ny,nt,ref,domain
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'expected side F K T discount alpha beta nu rho gamma nx ny nt reference domain'
        call cpu_time(cpu0)
        fd=zabr_fd_price(side,f,k,t,df,m,nx,ny,nt,reference_grid=ref==1,domain_sd=domain)
        call cpu_time(cpu1)
        lead=zabr_european_price(side,f,k,t,df,m,zabr_lognormal)
        write(*,'(i0,a,es25.16e3,a,i0,a,es25.16e3,a,es25.16e3)') &
            fd%status,',',fd%price,',',lead%status,',',lead%price,',',cpu1-cpu0
    end do
end program zabr_fd_european

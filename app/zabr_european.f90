program zabr_european
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp
    use qf_zabr, only: zabr_parameters,zabr_price_result,zabr_normal,zabr_lognormal,zabr_european_price
    implicit none
    integer :: side,stat
    real(dp) :: f,k,t,df
    type(zabr_parameters) :: m
    type(zabr_price_result) :: b,n
    ! One row per contract:
    ! side (+1/-1), forward, strike, years, df, alpha, beta, nu, rho, gamma.
    write(*,'(a)') 'smile_status,lognormal_status,normal_status,lognormal_vol,normal_vol,lognormal_price,normal_price'
    do
        read(*,*,iostat=stat) side,f,k,t,df,m%alpha,m%beta,m%nu,m%rho,m%gamma
        if (stat==iostat_end) exit
        if (stat/=0) error stop 'invalid ZABR case row'
        b=zabr_european_price(side,f,k,t,df,m,zabr_lognormal)
        n=zabr_european_price(side,f,k,t,df,m,zabr_normal)
        write(*,'(3(i0,","),3(es26.16e3,","),es26.16e3)') b%smile%status,b%status,n%status,b%smile%lognormal_vol, &
            b%smile%normal_vol,b%price,n%price
    end do
end program

program normal_bachelier_driver
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp
    use qf_bachelier, only: normal_result,normal_iv_result,normal_price,normal_iv
    implicit none
    integer :: side,ios
    real(dp) :: f,k,t,df,vol,quote
    type(normal_result) :: g
    type(normal_iv_result) :: iv
    do
        read(*,*,iostat=ios) side,f,k,t,df,vol,quote
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'bad test inputs'
        g=normal_price(side,f,k,t,df,vol)
        iv=normal_iv(side,f,k,t,df,quote)
        write(*,'(2(i0,1x),6(es26.16e3,1x))') g%status,iv%status,g%price,g%delta,g%gamma,g%vega,iv%vol,iv%reprice_error
    end do
end program

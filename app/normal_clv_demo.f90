module normal_clv_demo_smile
    use qf_equity, only: dp
    implicit none
    real(dp) :: spot,rate,yield_rate,atm,rho,phi
contains
    pure real(dp) function vol(t,k) result(v)
        real(dp), intent(in) :: t,k
        real(dp) :: z
        z=phi*log(k/(spot*exp((rate-yield_rate)*t)))
        v=atm*sqrt(.5_dp*(1+rho*z+sqrt((z+rho)**2+(1-rho)*(1+rho))))
    end function vol
end module normal_clv_demo_smile

program normal_clv_demo
    use iso_fortran_env, only: input_unit
    use qf_equity, only: dp,qf_ok
    use qf_normal_clv, only: normal_clv_model,normal_clv_slice,normal_clv_diagnostic,normal_clv_price_result, &
        make_normal_clv_smile,normal_clv_prepare,normal_clv_map,normal_clv_check,normal_clv_price
    use normal_clv_demo_smile, only: spot,rate,yield_rate,atm,rho,phi,vol
    implicit none
    real(dp), allocatable :: times(:),forwards(:)
    real(dp) :: tail,t,f,df,k,z
    integer :: order,nm,day,np,nk,i,side,st
    type(normal_clv_model) :: model
    type(normal_clv_slice) :: slice
    type(normal_clv_diagnostic) :: diag
    type(normal_clv_price_result) :: result
    read(input_unit,*) order,nm,spot,rate,yield_rate,atm,rho,phi,tail
    if (nm<1.or.nm>128) error stop 'invalid maturity count'
    allocate(times(nm),forwards(nm))
    read(input_unit,*) times
    times=times/365
    forwards=spot*exp((rate-yield_rate)*times)
    if (tail>0) then
        call make_normal_clv_smile(times,forwards,.0001_dp*forwards,10000*forwards,order,vol,model,st,upper_probability=tail)
    else
        call make_normal_clv_smile(times,forwards,.0001_dp*forwards,10000*forwards,order,vol,model,st)
    end if
    if (st/=qf_ok) error stop 'quantile construction failed'
    read(input_unit,*) day,np,nk
    t=day/365._dp
    f=spot*exp((rate-yield_rate)*t)
    df=exp(-rate*t)
    call normal_clv_prepare(model,t,slice,st)
    if (st/=qf_ok) error stop 'date outside fitted range'
    diag=normal_clv_check(slice,f)
    write(*,'(a,4(1x,es25.16e3))') 'CHECK',diag%implied_forward,diag%forward_gap,diag%negative_probability,diag%fold_probability
    do i=1,np
        read(input_unit,*) z
        write(*,'(a,2(1x,es25.16e3))') 'MAP',z,normal_clv_map(slice,z)
    end do
    do i=1,nk
        read(input_unit,*) side,k
        result=normal_clv_price(side,slice,k,df)
        write(*,'(a,1x,i0,3(1x,es25.16e3))') 'PRICE',result%status,k,result%price,result%tail_bound
    end do
end program normal_clv_demo

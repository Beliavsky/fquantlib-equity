module sqrt_clv_demo_smile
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
end module sqrt_clv_demo_smile

program sqrt_clv_demo
    use iso_fortran_env, only: input_unit
    use qf_equity, only: qf_ok
    use qf_sqrt_clv
    use sqrt_clv_demo_smile
    implicit none
    real(dp), allocatable :: times(:),f(:)
    real(dp) :: t,pmin,pmax,z,k,df,fw
    integer :: n,nm,i,day,np,nq,side,st
    type(sqrt_clv_kernel) :: p
    type(sqrt_clv_model) :: model
    type(sqrt_clv_slice) :: s
    type(sqrt_clv_diagnostic) :: d
    type(sqrt_clv_quote) :: q
    read(input_unit,*) n,nm,spot,rate,yield_rate,atm,rho,phi,p,pmin,pmax
    if (nm<1.or.nm>128) error stop 'invalid maturity count'
    allocate(times(nm),f(nm))
    read(input_unit,*) times
    times=times/365
    f=spot*exp((rate-yield_rate)*times)
    if (pmin>0.and.pmax>0) then
        call fit_sqrt_clv(p,times,f,.0001_dp*f,10000*f,n,vol,model,st,pmin=pmin,pmax=pmax)
    else if (pmin>0) then
        call fit_sqrt_clv(p,times,f,.0001_dp*f,10000*f,n,vol,model,st,pmin=pmin)
    else if (pmax>0) then
        call fit_sqrt_clv(p,times,f,.0001_dp*f,10000*f,n,vol,model,st,pmax=pmax)
    else
        call fit_sqrt_clv(p,times,f,.0001_dp*f,10000*f,n,vol,model,st)
    end if
    if (st/=qf_ok) error stop 'cannot fit square-root CLV'
    read(input_unit,*) day,np,nq
    t=day/365._dp
    df=exp(-rate*t)
    fw=spot*exp((rate-yield_rate)*t)
    call prepare_sqrt_clv(model,t,s,st)
    if (st/=qf_ok) error stop 'date outside fitted slice domain'
    d=sqrt_clv_check(s,fw)
    write(*,'(a,5(1x,es25.16e3))') 'CHECK', &
        d%implied_forward,d%forward_gap,d%negative_probability,d%fold_probability,d%omitted_mass
    do i=1,np
        read(input_unit,*) z
        write(*,'(a,2(1x,es25.16e3))') 'MAP',z,sqrt_clv_map(s,z)
    end do
    do i=1,nq
        read(input_unit,*) side,k
        q=sqrt_clv_price(side,s,k,df)
        write(*,'(a,1x,i0,3(1x,es25.16e3))') 'PRICE',q%status,k,q%price,q%tail_bound
    end do
end program sqrt_clv_demo

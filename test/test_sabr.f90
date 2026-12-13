program test_sabr
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_sabr, only: sabr_parameters,sabr_result,sabr_vanilla_price
    use qf_cev, only: cev_result,cev_european
    use qf_cev_fd, only: cev_grid_result,cev_fd_strip
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    real(dp), parameter :: f=100._dp,k=100._dp,t=1._dp,r=.04_dp
    type(sabr_parameters) :: m
    type(sabr_result) :: a,b,c
    type(cev_result) :: one
    type(cev_grid_result) :: scheduled(1)
    type(exercise_schedule) :: dates,empty
    integer :: st
    m=sabr_parameters(2.5_dp,.5_dp,0._dp,-.4_dp)
    one=cev_european(qf_put,f,88._dp,t,m%alpha,m%beta,exp(-r*t))
    a=sabr_vanilla_price(qf_put,f,88._dp,t,r,m)
    call must(a%status==qf_ok.and.abs(a%price-one%price)<1.e-13_dp,'Exact CEV limit and discount')
    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],dates,st)
    call must(st==qf_ok,'Exercise schedule constructor')
    scheduled=cev_fd_strip([qf_put],f,[k],t,m%alpha,m%beta,r,240,200,exercise_times=[.25_dp,.5_dp,.75_dp])
    a=sabr_vanilla_price(qf_put,f,k,t,r,m,exercise=dates)
    call must(a%status==qf_ok.and.abs(a%price-scheduled(1)%price)<4.e-12_dp,'CEV Bermudan dispatch')
    m%nu=.0001_dp
    a=sabr_vanilla_price(qf_put,f,88._dp,t,r,m,280,64,170)
    call must(a%status==qf_ok.and.abs(a%price-one%price)<.007_dp,'PDE convergence toward CEV')
    m%nu=.45_dp
    a=sabr_vanilla_price(qf_call,f,96._dp,t,r,m,200,52,140)
    b=sabr_vanilla_price(qf_put,f,96._dp,t,r,m,200,52,140)
    call must(a%status==qf_ok.and.b%status==qf_ok,'Nonzero vol of vol')
    call must(abs(a%price-b%price-exp(-r*t)*(f-96))<3.e-13_dp,'European parity')
    call make_exercise_schedule([real(dp)::],empty,st)
    c=sabr_vanilla_price(qf_put,f,96._dp,t,r,m,200,52,140,empty)
    call must(c%status==qf_ok.and.c%price==b%price,'Empty schedule yields European')
    a=sabr_vanilla_price(qf_put,f,110._dp,t,.09_dp,m,200,52,140,dates)
    b=sabr_vanilla_price(qf_put,f,110._dp,t,.09_dp,m,200,52,140)
    call must(a%status==qf_ok.and.b%status==qf_ok.and.a%price>b%price+.01_dp,'Bermudan premium')
    b=sabr_vanilla_price(qf_put,2*f,220._dp,t,.09_dp, &
        sabr_parameters(m%alpha*2._dp**(1-m%beta),m%beta,m%nu,m%rho),200,52,140,dates)
    call must(b%status==qf_ok.and.abs(b%price-2*a%price)<1.e-10_dp,'Forward scale invariance')
    m%alpha=0
    a=sabr_vanilla_price(qf_put,f,110._dp,t,r,m,exercise=dates)
    call must(a%status==qf_ok.and.abs(a%price-10*exp(-.25_dp*r))<1.e-13_dp,'Zero alpha exercise earliest at positive rates')
    m%beta=1
    a=sabr_vanilla_price(qf_put,f,k,t,r,m)
    call must(a%status==qf_invalid,'Reject unsupported beta=1 before degenerate bypass')
    print '(a)','SABR CEV limit, parity, exercise, and scaling passed.'
contains
    subroutine must(ok,label)
        logical,intent(in) :: ok
        character(*),intent(in) :: label
        if (.not.ok) error stop label
    end subroutine
end program

program test_bsm_hw_bermudan
    use, intrinsic :: iso_fortran_env, only: int64,iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_price
    use qf_bsm_hw_bermudan, only: hw_bermudan_result,bsm_hw_bermudan,bsm_hw_bermudan_strip,bsm_hw_conditional_european
    implicit none
    integer(int64), parameter :: seed=48297_int64
    real(dp), parameter :: s=100._dp,t=5._dp,r=.04_dp,q=.01_dp,k0=110._dp
    type(exercise_schedule) :: none,one,multi,at_value
    type(bsm_hw_parameters) :: m
    type(bsm_hw_result) :: low,high,base
    type(hw_bermudan_result) :: out,p(2),u(2),rev(2)
    real(dp) :: k,e,prem,ref,err,worst,rate_effect
    integer :: side,unit,ios,n,stat
    character(160) :: header
    call make_exercise_schedule([real(dp)::],none,stat)
    if (stat/=qf_ok) error stop 'empty schedule'
    call make_exercise_schedule([2._dp],one,stat)
    if (stat/=qf_ok) error stop 'one-date schedule'
    call make_exercise_schedule([.75_dp,2._dp,3.5_dp],multi,stat)
    if (stat/=qf_ok) error stop 'multi-date schedule'
    call make_exercise_schedule([0._dp,2._dp],at_value,stat)
    if (stat/=qf_ok) error stop 'valuation-date schedule'
    m=bsm_hw_parameters(.23_dp,.12_dp,.035_dp,.45_dp)
    low=bsm_hw_conditional_european(qf_put,85._dp,k0,2._dp,t,r,q,m,0._dp)
    high=bsm_hw_conditional_european(qf_put,85._dp,k0,2._dp,t,r,q,m,.10_dp)
    if (min(low%status,high%status)/=qf_ok .or. max(low%status,high%status)/=qf_ok) error stop 'conditional status'
    if (abs(low%price-31.774225965799186_dp)>1.e-9_dp .or. abs(high%price-14.973678201368116_dp)>1.e-9_dp) &
        error stop 'conditional European prices'
    if (low%price<=25 .or. high%price>=25) error stop 'state-dependent exercise'
    print '(a,2f12.6)', 'Put at spot 85: continuation at short rates 0% and 10% ',low%price,high%price
    base=bsm_hw_price(qf_put,s,k0,t,r,q,m)
    out=bsm_hw_bermudan(qf_put,s,k0,t,r,q,m,none,0,2,seed)
    if (out%status/=qf_ok .or. out%price/=base%price .or. out%standard_error/=0 .or. out%pricing_paths/=0) &
        error stop 'exact European limit'

    n=0
    worst=0
    open(newunit=unit,file='fixtures/bsm_hw_bermudan_quadrature.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) side,k,m%correlation,e,prem,ref
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'bad Bermudan fixture'
        out=bsm_hw_bermudan(side,s,k,t,r,q,m,one,0,180000,seed)
        if (out%status/=qf_ok .or. out%standard_error<=0) error stop 'one-date pricing status'
        if (abs(out%european-e)>1.e-10_dp) error stop 'analytic European comparator'
        err=abs(out%price-ref)/out%standard_error
        worst=max(worst,err)
        if (err>4) then
            print *,side,k,m%correlation,ref,out%price,out%standard_error,err
            error stop 'one-date oracle difference'
        end if
        n=n+1
    end do
    close(unit)
    if (n/=8) error stop 'missing Bermudan fixture rows'
    print '(a,f8.3)', 'Largest independent one-date error in pricing standard errors: ',worst

    m%correlation=-.6_dp
    p=bsm_hw_bermudan_strip([qf_put,qf_call],s,[k0,95._dp],t,r,q,m,multi,22000,75000,seed)
    u=bsm_hw_bermudan_strip([qf_put,qf_call],s,[k0,95._dp],t,r,q,m,one,0,75000,seed)
    rev=bsm_hw_bermudan_strip([qf_call,qf_put],s,[95._dp,k0],t,r,q,m,multi,22000,75000,seed)
    if (any(p%status/=qf_ok) .or. any(u%status/=qf_ok) .or. any(rev%status/=qf_ok)) error stop 'strip status'
    if (any(p%price/=rev(2:1:-1)%price)) error stop 'strip depends on option order'
    if (any(p%price<=u%price)) error stop 'extra exercise dates failed to improve prices'
    rate_effect=p(1)%price-u(1)%price
    print '(a,2f12.6)', 'Put with one vs three exercise dates: ',u(1)%price,u(1)%price+rate_effect
    m=bsm_hw_parameters(0._dp,0._dp,0._dp,0._dp)
    out=bsm_hw_bermudan(qf_put,50._dp,110._dp,t,r,0._dp,m,at_value,64,500,seed)
    if (out%status/=qf_ok .or. abs(out%price-60)>1.e-12_dp .or. out%early_fraction/=1) error stop 'valuation decision'
    out=bsm_hw_bermudan(qf_put,50._dp,110._dp,t,r,0._dp,m,multi,0,500,seed)
    if (out%status/=qf_invalid) error stop 'missing training accepted'
end program

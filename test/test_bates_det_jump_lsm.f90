program test_bates_det_jump_lsm
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_bates_lsm, only: bates_jump_intensity,bates_interval_intensity,bates_jumps,heston_parameters, &
        bates_bermudan_mc,bates_bermudan_mc_strip,bates_bermudan_mc_position,heston_lsm_result,sv_mc_position, &
        cash_dividends,make_cash_dividends
    use qf_heston_lsm, only: heston_bermudan_mc
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(bates_jump_intensity) :: front,back,flat,off
    type(bates_jumps) :: j
    type(heston_parameters) :: h
    type(exercise_schedule) :: dates
    type(cash_dividends) :: cash
    type(heston_lsm_result) :: a,b,c(2),d(2)
    type(sv_mc_position) :: position
    real(dp) :: m,tiny_mass
    integer :: status

    front=bates_jump_intensity(4._dp,4._dp,.3_dp)
    back=bates_jump_intensity(.2_dp,4._dp,1.5359212946980743_dp)
    flat=bates_jump_intensity(1.1_dp,4._dp,1.1_dp)
    off=bates_jump_intensity(0._dp,8._dp,0._dp)
    m=bates_interval_intensity(0._dp,1._dp,front)
    call close_to(m,1.2080580340279208_dp,1.e-14_dp,'front maturity mass')
    call close_to(bates_interval_intensity(0._dp,1._dp,back),m,1.e-14_dp,'same terminal mass')
    call close_to(bates_interval_intensity(0._dp,.5_dp,front),.9498148630061333_dp,1.e-14_dp,'front midyear mass')
    call close_to(bates_interval_intensity(0._dp,.5_dp,back),.4791796453744652_dp,1.e-14_dp,'back midyear mass')
    call close_to(bates_interval_intensity(0._dp,.37_dp,back)+bates_interval_intensity(.37_dp,1._dp,back), &
        m,1.e-14_dp,'interval additivity')
    tiny_mass=bates_interval_intensity(.5_dp,1._dp,bates_jump_intensity(0._dp,1.e-20_dp,1._dp))
    call close_to(tiny_mass,3.75e-21_dp,1.e-34_dp,'nonzero small-decay mass')
    call close_to(bates_interval_intensity(.5_dp,nearest(.5_dp,1._dp),flat), &
        1.1_dp*spacing(.5_dp),1.e-29_dp,'one-ulp interval')
    if (.not.ieee_is_nan(bates_interval_intensity(1._dp,.5_dp,front))) error stop 'reversed interval'
    if (.not.ieee_is_nan(bates_interval_intensity(0._dp,.5_dp,bates_jump_intensity(0._dp,2._dp,-1._dp)))) &
        error stop 'negative long-run rate'

    j=bates_jumps(1.1_dp,-.12_dp,.18_dp)
    h=heston_parameters(.04_dp,1.3_dp,.04_dp,.35_dp,-.65_dp)
    call make_exercise_schedule([.23_dp,.53_dp,.78_dp],dates,status)
    if (status/=qf_ok) error stop 'dates fixture'
    a=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.03_dp,h,j,dates,2048,4096,8,22)
    b=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.03_dp,h,j,dates,2048,4096,8,22,jump_intensity=flat)
    call same(a,b)
    flat%mean_reversion=0
    flat%long_run=2
    b=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.03_dp,h,j,dates,2048,4096,8,22,jump_intensity=flat)
    call same(a,b)
    a=heston_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.03_dp,h,dates,2048,4096,8,22)
    b=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.03_dp,h,j,dates,2048,4096,8,22,jump_intensity=off)
    call same(a,b)

    a=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.06_dp,h,j,pricing_paths=8192,steps=12, &
        jump_intensity=front)
    b=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.06_dp,h,j,pricing_paths=8192,steps=12, &
        jump_intensity=back)
    call same(a,b)
    off=bates_jump_intensity(0._dp,8._dp,1.5_dp)
    b=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.06_dp,h,j,dates,2048,4096,8,22,jump_intensity=off)
    if (b%estimate%status/=qf_ok.or.b%estimate%training_paths/=2048) error stop 'zero initial but active later'
    off%mean_reversion=-1
    b=bates_bermudan_mc(qf_put,100._dp,100._dp,1._dp,.06_dp,.06_dp,h,j,dates,2048,4096,8,22,jump_intensity=off)
    if (b%estimate%status/=qf_invalid) error stop 'invalid profile'

    call make_cash_dividends([.37_dp,.53_dp],[3._dp,8._dp],cash,status)
    if (status/=qf_ok) error stop 'cash fixture'
    c=bates_bermudan_mc_strip([qf_put,qf_call],100._dp,[100._dp,90._dp],1._dp,.06_dp,.06_dp,h,j,dates, &
        2048,4096,8,22,dividends=cash,exercise_before_cash=.true.,jump_intensity=front)
    call bates_bermudan_mc_position([qf_put,qf_call],100._dp,[100._dp,90._dp],1._dp,.06_dp,.06_dp,h,j, &
        [2._dp,-1._dp],d,position,dates,2048,4096,8,22,dividends=cash,exercise_before_cash=.true.,jump_intensity=front)
    call same(c(1),d(1))
    call same(c(2),d(2))
    if (position%status/=qf_ok.or.position%standard_error<=0) error stop 'timed jump position status'
    call close_to(position%price,2*c(1)%estimate%price-c(2)%estimate%price,1.e-11_dp,'shared position')
    print '(a)', 'Bates deterministic jump Bermudan interval and API tests passed'
contains
    subroutine close_to(x,y,tol,label)
        real(dp), intent(in) :: x,y,tol
        character(*), intent(in) :: label
        if (.not.(abs(x-y)<=tol)) error stop label
    end subroutine
    subroutine same(x,y)
        type(heston_lsm_result), intent(in) :: x,y
        if (x%estimate%status/=qf_ok.or.y%estimate%status/=qf_ok) error stop 'expected successful prices'
        call close_to(x%estimate%price,y%estimate%price,1.e-12_dp,'price identity')
        call close_to(x%estimate%standard_error,y%estimate%standard_error,1.e-12_dp,'error identity')
        call close_to(x%estimate%early_exercise_fraction,y%estimate%early_exercise_fraction,0._dp,'exercise identity')
    end subroutine
end program

program test_sv_mc_strip
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston_lsm, only: heston_lsm_result,heston_bermudan_mc,heston_bermudan_mc_strip
    use qf_bates_lsm, only: bates_bermudan_mc,bates_bermudan_mc_strip,heston_parameters,bates_jumps
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_discount, only: forward_path
    implicit none
    type(heston_parameters) :: model,constant
    type(bates_jumps) :: jump
    type(exercise_schedule) :: exercise
    type(cash_dividends) :: cash
    type(forward_path) :: rp,qp
    type(heston_lsm_result) :: strip(6),single,permuted(6),bad(3)
    real(dp), parameter :: strikes(6)=[92._dp,110._dp,105._dp,92._dp,100._dp,155._dp]
    integer, parameter :: sides(6)=[qf_put,qf_call,qf_put,qf_put,qf_call,qf_put]
    integer, parameter :: permutation(6)=[3,6,2,5,4,1]
    integer :: i,status
    real(dp) :: nan
    model=heston_parameters(.035_dp,1.4_dp,.05_dp,.50_dp,-.65_dp)
    jump=bates_jumps(.85_dp,-.11_dp,.20_dp)
    call make_exercise_schedule([0._dp,.23_dp,.50_dp,.74_dp],exercise,status)
    if (status/=qf_ok) error stop 'exercise fixture'
    call make_cash_dividends([.19_dp,.50_dp],[3._dp,5._dp],cash,status)
    if (status/=qf_ok) error stop 'cash fixture'
    rp=forward_path([.25_dp,.5_dp,1._dp],[.075_dp,-.015_dp,.05_dp])
    qp=forward_path([.2_dp,.5_dp,1._dp],[.025_dp,.012_dp,.016_dp])

    strip=heston_bermudan_mc_strip(sides,100._dp,strikes,1._dp,.04_dp,.012_dp,model,exercise,2048,8192,24,21, &
        rate_path=rp,yield_path=qp,stock_control=.true.)
    do i=1,size(strikes)
        single=heston_bermudan_mc(sides(i),100._dp,strikes(i),1._dp,.04_dp,.012_dp,model,exercise,2048,8192,24,21, &
            rate_path=rp,yield_path=qp,stock_control=.true.)
        call same(strip(i),single)
    end do
    call same(strip(1),strip(4))
    if (.not. any(strip%stock_control_used)) error stop 'stock control inactive'
    if (strip(6)%estimate%pricing_paths/=0) error stop 'immediate decision not isolated to its contract'

    strip=bates_bermudan_mc_strip(sides,100._dp,strikes,1._dp,.04_dp,.012_dp,model,jump,exercise,2048,8192,24,21, &
        cash,.true.,rp,qp)
    permuted=bates_bermudan_mc_strip(sides(permutation),100._dp,strikes(permutation),1._dp,.04_dp,.012_dp, &
        model,jump,exercise,2048,8192,24,21,cash,.true.,rp,qp)
    do i=1,size(strikes)
        single=bates_bermudan_mc(sides(i),100._dp,strikes(i),1._dp,.04_dp,.012_dp,model,jump,exercise,2048,8192,24,21, &
            cash,.true.,rp,qp)
        call same(strip(i),single)
        call same(permuted(i),strip(permutation(i)))
    end do

    nan=ieee_value(0._dp,ieee_quiet_nan)
    bad=bates_bermudan_mc_strip([qf_put,7,qf_call],100._dp,[92._dp,110._dp,nan],1._dp,.04_dp,.012_dp, &
        model,jump,exercise,2048,8192,24,21,cash,.true.,rp,qp)
    call same(bad(1),strip(1))
    if (bad(2)%estimate%status/=qf_invalid .or. bad(3)%estimate%status/=qf_invalid) error stop 'bad contract isolation'
    bad=bates_bermudan_mc_strip([qf_put],100._dp,[92._dp,100._dp,111._dp],1._dp,.04_dp,.012_dp,model,jump,exercise)
    do i=1,size(bad)
        if (bad(i)%estimate%status/=qf_invalid) error stop 'shape validation'
    end do

    strip=bates_bermudan_mc_strip(sides,100._dp,strikes,1._dp,.04_dp,.012_dp,model,jump, &
        pricing_paths=4096,steps=12,seed=9)
    do i=1,size(strikes)
        single=bates_bermudan_mc(sides(i),100._dp,strikes(i),1._dp,.04_dp,.012_dp,model,jump, &
            pricing_paths=4096,steps=12,seed=9)
        call same(strip(i),single)
    end do

    constant=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.6_dp)
    strip=heston_bermudan_mc_strip(sides,100._dp,strikes,1._dp,.04_dp,.012_dp,constant,exercise,1024,4096,24,21,cash)
    do i=1,size(strikes)
        single=heston_bermudan_mc(sides(i),100._dp,strikes(i),1._dp,.04_dp,.012_dp,constant,exercise,1024,4096,24,21,cash)
        call same(strip(i),single)
    end do
    print '(a)', 'Bermudan strip: exact scalar equality, permutation, duplicates, invalid rows, shortcuts and cash/curve checks'
contains
    subroutine same(a,b)
        type(heston_lsm_result), intent(in) :: a,b
        associate(x=>a%estimate,y=>b%estimate)
            if (x%status/=qf_ok .or. y%status/=qf_ok) error stop 'price status'
            if (any([x%price,x%standard_error,x%ci_lower,x%ci_upper,x%early_exercise_fraction]/= &
                    [y%price,y%standard_error,y%ci_lower,y%ci_upper,y%early_exercise_fraction])) error stop 'price metrics'
            if (any([x%training_paths,x%pricing_paths,x%positive_payoff_paths,x%sparse_dates,x%reduced_rank_dates]/= &
                    [y%training_paths,y%pricing_paths,y%positive_payoff_paths,y%sparse_dates,y%reduced_rank_dates])) &
                error stop 'path counts'
        end associate
        if (a%simulation_steps/=b%simulation_steps .or. (a%stock_control_used .neqv. b%stock_control_used)) &
            error stop 'diagnostics'
        if (any([a%raw_price,a%raw_standard_error,a%stock_beta]/=[b%raw_price,b%raw_standard_error,b%stock_beta])) &
            error stop 'stock-control metrics'
    end subroutine same
end program test_sv_mc_strip

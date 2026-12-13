program test_fd
    use iso_fortran_env, only: error_unit, iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put, bsm_result, bsm_price_greeks
    use qf_fd
    use qf_tridiagonal, only: solve_policy_tridiagonal
    use qf_tree, only: binomial_price, tree_result
    implicit none
    type(fd_result) :: value, low, put, pair(2)
    type(bsm_result) :: exact
    type(tree_result) :: tree
    real(dp) :: s,k,t,r,q,vol,lattice,reference,emax(0:1),tree_err,ed,eg
    real(dp) :: sol(3),work(3)
    logical :: ok
    character(120) :: header
    integer :: unit,io,side,american,steps,counts(0:1),maxpolicy

    call solve_policy_tridiagonal(-.25_dp,-.25_dp,[.5_dp,1._dp,2.5_dp],[0._dp,0._dp,0._dp], &
        [.false.,.false.,.false.],sol,work,ok)
    call require(ok,'tridiagonal control status')
    call require(maxval(abs(sol-[1._dp,2._dp,3._dp])) < 1.e-14_dp,'tridiagonal control')
    call solve_policy_tridiagonal(-.25_dp,-.25_dp,[1._dp,0._dp,3._dp],[0._dp,2._dp,0._dp], &
        [.false.,.true.,.false.],sol,work,ok)
    call require(ok,'constrained tridiagonal status')
    call require(maxval(abs(sol-[1.5_dp,2._dp,3.5_dp])) < 1.e-14_dp,'fixed obstacle row affects both neighbors')

    open(newunit=unit,file='fixtures/tree_quantlib_1_41.csv',action='read',status='old')
    read(unit,'(a)') header
    emax = 0
    tree_err = 0
    ed = 0
    eg = 0
    counts = 0
    maxpolicy = 0
    do
        read(unit,*,iostat=io) side,american,s,k,t,r,q,vol,steps,lattice,reference
        if (io == iostat_end) exit
        call require(io == 0,'read independent benchmark')
        if (steps /= 400) cycle
        counts(american) = counts(american)+1
        value = finite_difference_price(side,s,k,t,r,q,vol,1200,1250,american == 1)
        call require(value%status == qf_ok,'converged for independent benchmark')
        emax(american) = max(emax(american),abs(value%price-reference))
        maxpolicy = max(maxpolicy,value%max_policy_iterations)
        if (american == 0) then
            exact = bsm_price_greeks(side,s,k,t,r,q,vol)
            ed = max(ed,abs(value%delta-exact%delta))
            eg = max(eg,abs(value%gamma-exact%gamma))
        else
            tree = binomial_price(side,s,k,t,r,q,vol,4096)
            call require(tree%status == qf_ok,'independent tree')
            tree_err = max(tree_err,abs(value%price-tree%price))
            call require(value%price >= max(0._dp,side*(s-k))-2.e-12_dp,'American obstacle')
            call require(value%max_policy_iterations > 0,'American steps use policy solve')
        end if
    end do
    close(unit)
    call require(all(counts == 16),'32 independent reference prices')
    write(*,'(a,2es14.5)') 'Worst price difference (analytic European, QuantLib American): ',emax
    write(*,'(a,3es14.5)') 'Worst tree, European delta, European gamma difference: ',tree_err,ed,eg
    write(*,'(a,i0)') 'Maximum policy iterations: ',maxpolicy
    call require(maxval(emax)<.008_dp,'price agreement')
    call require(tree_err<.008_dp,'tree agreement')
    call require(ed<2.e-4_dp .and. eg<2.e-4_dp,'delta and gamma agreement')

    exact = bsm_price_greeks(qf_call,100._dp,100._dp,1._dp,.05_dp,.015_dp,.25_dp)
    low = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.05_dp,.015_dp,.25_dp,100,100,american=.false.)
    value = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.05_dp,.015_dp,.25_dp,400,400,american=.false.)
    call require(value%status == qf_ok .and. low%status == qf_ok,'refinement status')
    call require(abs(value%price-exact%price) < abs(low%price-exact%price)/5,'spatial and time refinement')

    pair = finite_difference_price([qf_call,qf_put],100._dp,100._dp,1._dp,.05_dp,.015_dp,.25_dp,300,500,.false.)
    call require(all(pair%status == qf_ok),'elemental calls')
    call require(abs(pair(1)%price-pair(2)%price - (100*exp(-.015_dp)-100*exp(-.05_dp))) < .002_dp,'parity')
    put = finite_difference_price(qf_put,60._dp,100._dp,1._dp,.05_dp,0._dp,.18_dp,400,400)
    call require(put%status == qf_ok .and. abs(put%price-40)<1.e-12_dp,'optimal immediate exercise')
    call require(abs(put%delta+1)<3.e-5_dp .and. abs(put%gamma)<3.e-6_dp,'exercise derivatives')
    value = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.20_dp,0._dp,.01_dp,64,200,.false.)
    call require(value%status == qf_ok .and. value%one_sided_drift,'one-sided fallback')
    value = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.05_dp,0._dp,.2_dp,500,4,.false.)
    call require(value%status == qf_ok .and. value%extra_implicit,'monotone time fallback')
    value = finite_difference_price(qf_call,100._dp,80._dp,0._dp,0._dp,0._dp,.2_dp,100,100)
    call require(value%status == qf_ok .and. value%price == 20 .and. ieee_is_nan(value%gamma),'expiry')
    value = finite_difference_price(qf_call,100._dp,75._dp,5._dp,.4_dp,.2_dp,0._dp,100,100)
    call require(value%status == qf_ok .and. abs(value%price-100._dp/3)<2.e-13_dp,'zero-volatility stopping')
    value = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.4_dp,0._dp,.2_dp,99,100)
    call require(value%status == qf_invalid,'odd grid rejected')
    value = finite_difference_price(qf_call,100._dp,100._dp,1._dp,-.6_dp,0._dp,.2_dp,100,1)
    call require(value%status == fd_bad_grid,'overly large time step with negative rate')
    print '(a)', 'Finite differences: 32 reference prices, Greeks, independent tree and boundary checks passed.'
contains
    subroutine require(ok,where)
        logical, intent(in) :: ok
        character(*), intent(in) :: where
        if (ok) return
        write(error_unit,'(a)') where
        stop 1
    end subroutine require
end program test_fd

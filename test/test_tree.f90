program test_tree
    use iso_fortran_env, only: error_unit, iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, bsm_price_greeks, bsm_result
    use qf_tree
    implicit none
    type(tree_result) :: result, amer, euro, pair(2)
    type(tree_refinement) :: refined
    type(bsm_result) :: analytic
    real(dp) :: s,k,t,r,q,v,ref,limit,err,err_euro,err_amer,err_lattice,nan,payoff_now
    integer :: u,ios,side,early,steps,cases,lim_amer,lim_euro
    character(120) :: line

    open(newunit=u,file='fixtures/tree_quantlib_1_41.csv',status='old',action='read')
    read(u,'(a)') line
    cases = 0
    lim_amer = 0
    lim_euro = 0
    err_lattice = 0
    err_amer = 0
    err_euro = 0
    do
        read(u,*,iostat=ios) side,early,s,k,t,r,q,v,steps,ref,limit
        if (ios == iostat_end) exit
        call require(ios == 0,'parse QuantLib fixture')
        cases = cases+1
        result = binomial_price(side,s,k,t,r,q,v,steps,early == 1,tree_ql_crr)
        call require(result%status == qf_ok,'reference lattice status')
        err_lattice = max(err_lattice,abs(result%price-ref))
        call close_to(result%price,ref,1.e-8_dp,'QuantLib log-drift CRR lattice')
        if (steps /= 400) cycle
        result = binomial_price(side,s,k,t,r,q,v,4096,early == 1)
        call require(result%status == qf_ok,'exact-martingale lattice status')
        err = abs(result%price-limit)
        if (early == 1) then
            err_amer = max(err_amer,err)
            lim_amer = lim_amer+1
            payoff_now = max(0._dp,side*(s-k))
            call require(result%price >= payoff_now,'American price at least intrinsic')
        else
            err_euro = max(err_euro,err)
            lim_euro = lim_euro+1
        end if
    end do
    close(u)
    write(*,'(a,es14.6)') 'Worst same-lattice difference: ',err_lattice
    call require(cases == 96 .and. lim_amer == 16 .and. lim_euro == 16,'reference coverage')
    write(*,'(a,f10.7,a,f10.7)') 'Worst absolute difference at 4096 steps: American FD ',err_amer, &
        ', European analytic ',err_euro
    call require(err_amer < .012_dp .and. err_euro < .012_dp,'refined CRR convergence against independent engines')

    pair = binomial_price([qf_call,qf_put],100._dp,100._dp,1._dp,0._dp,0._dp,log(1.25_dp),1)
    call require(all(pair%status == qf_ok),'elemental tree results')
    call close_to(pair(1)%price,100._dp/9,5.e-14_dp,'hand-calculated one-step call')
    call close_to(pair(2)%price,100._dp/9,5.e-14_dp,'hand-calculated one-step put')

    pair = binomial_price([qf_call,qf_put],100._dp,103._dp,.7_dp,.04_dp,.01_dp,.2_dp,101,american=.false.)
    call close_to(pair(1)%price-pair(2)%price,100*exp(-.007_dp)-103*exp(-.028_dp),7.e-12_dp,'exact forward parity')

    amer = binomial_price(qf_put,100._dp,110._dp,1._dp,.06_dp,0._dp,.25_dp,512)
    euro = binomial_price(qf_put,100._dp,110._dp,1._dp,.06_dp,0._dp,.25_dp,512,american=.false.)
    call require(amer%price > euro%price,'early-exercise premium')
    amer = binomial_price(qf_put,50._dp,100._dp,.5_dp,.06_dp,0._dp,.2_dp,512)
    call close_to(amer%price,50._dp,1.e-14_dp,'immediate exercise value')
    call require(amer%exercise_now,'immediate exercise flag')
    amer = binomial_price(qf_call,100._dp,100._dp,1._dp,.03_dp,0._dp,.2_dp,1024)
    euro = binomial_price(qf_call,100._dp,100._dp,1._dp,.03_dp,0._dp,.2_dp,1024,american=.false.)
    call close_to(amer%price,euro%price,1.e-12_dp,'no call early exercise when q=0 and r>=0')
    call require(.not. amer%exercise_now,'no immediate exercise on the no-dividend call')
    analytic = bsm_price_greeks(qf_call,100._dp,100._dp,1._dp,.03_dp,0._dp,.2_dp)
    refined = refine_binomial(qf_call,100._dp,100._dp,1._dp,.03_dp,0._dp,.2_dp,128)
    call require(refined%coarse%status == qf_ok .and. refined%fine%status == qf_ok,'refinement status')
    call close_to(refined%abs_change,abs(refined%fine%price-refined%coarse%price),1.e-14_dp,'refinement change')
    call require(abs(refined%fine%price-analytic%price)<abs(refined%coarse%price-analytic%price),'refinement control')

    ! Zero-volatility optimum strictly inside the exercise window:
    ! s=100,k=75,q=0.2,r=0.4; exp(-q*t*)=2/3, discounted payoff=100/3.
    amer = binomial_price(qf_call,100._dp,75._dp,5._dp,.4_dp,.2_dp,0._dp,1)
    call close_to(amer%price,100._dp/3,2.e-13_dp,'deterministic interior optimum')
    call require(.not. amer%exercise_now,'interior optimum not immediate')
    euro = binomial_price(qf_call,100._dp,75._dp,5._dp,.4_dp,.2_dp,0._dp,1,american=.false.)
    call close_to(euro%price,100*exp(-1._dp)-75*exp(-2._dp),1.e-13_dp,'deterministic European')
    amer = binomial_price(qf_put,95._dp,100._dp,0._dp,.4_dp,.2_dp,.2_dp,1)
    call close_to(amer%price,5._dp,0._dp,'expiry')
    result = binomial_price(qf_call,100._dp,100._dp,1._dp,.8_dp,0._dp,.1_dp,1)
    call require(result%status == tree_bad_probability .and. ieee_is_nan(result%price),'invalid probability is not clipped')
    result = binomial_price(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,1.e-20_dp,256)
    call require(result%status == tree_resolution,'unresolved jump size')
    result = binomial_price(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,.2_dp,huge(steps))
    call require(result%status == qf_invalid,'step cap')
    refined = refine_binomial(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,.2_dp,huge(steps))
    call require(refined%fine%status == qf_invalid,'refinement cap before doubling')
    nan = ieee_value(0._dp,ieee_quiet_nan)
    result = binomial_price(qf_call,nan,100._dp,1._dp,0._dp,0._dp,.2_dp,10)
    call require(result%status == qf_invalid,'nonfinite input')
    print '(a,i0,a)', 'Tree: ',cases,' QuantLib lattice comparisons; independent limit and edge checks passed.'
contains
    subroutine require(ok,context)
        logical, intent(in) :: ok
        character(*), intent(in) :: context
        if (ok) return
        write(error_unit,'(a,i0,2a)') 'Failure at tree fixture ',cases,': ',context
        stop 1
    end subroutine require
    subroutine close_to(got,want,tol,context)
        real(dp), intent(in) :: got,want,tol
        character(*), intent(in) :: context
        if (abs(got-want) <= tol) return
        write(error_unit,*) 'Got, expected:',got,want
        call require(.false.,context)
    end subroutine close_to
end program test_tree

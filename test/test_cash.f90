program test_cash
    use iso_fortran_env, only: error_unit,iostat_end
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_fd
    use qf_cash, only: apply_cash_jump
    implicit none
    type(cash_dividends) :: schedule
    type(fd_result) :: val,vanilla,pair(2),coarse
    real(dp) :: time(2),amount(2),s,k,t,r,q,vol,price,delta,gamma,err(3)
    real(dp) :: stock(0:2),obstacle(0:2),after(0:2),before(0:2)
    integer :: unit,io,n,side,early,rows,status
    character(160) :: header

    open(newunit=unit,file='fixtures/cash_quantlib_1_41.csv',status='old',action='read')
    read(unit,'(a)') header
    rows = 0
    err = 0
    do
        read(unit,*,iostat=io) side,early,s,k,t,r,q,vol,n,time(1),amount(1),time(2),amount(2),price,delta,gamma
        if (io == iostat_end) exit
        call require(io == 0,'read QuantLib cash reference')
        call require(n >= 1 .and. n <= 2,'reference schedule size')
        call make_cash_dividends(time(:n),amount(:n),schedule,status)
        call require(status == qf_ok,'build reference schedule')
        val = finite_difference_price(side,s,k,t,r,q,vol,1000,1200,american=(early == 1),dividends=schedule)
        call require(val%status == qf_ok,'price cash reference')
        err = max(err,abs([val%price-price,val%delta-delta,val%gamma-gamma]))
        rows = rows+1
    end do
    close(unit)
    call require(rows == 24,'reference count')
    write(*,'(a,3es14.5)') 'Worst QuantLib Spot-model cash price, delta, gamma differences: ',err
    call require(err(1) < .002_dp .and. err(2) < .0005_dp .and. err(3) < .0005_dp,'QuantLib cash agreement')

    ! The first ex date is not on the nominal three-step grid. In a
    ! deterministic rising market, the correct exercise spot is just before it.
    call make_cash_dividends([.2_dp],[30._dp],schedule,status)
    pair = finite_difference_price(qf_call,120._dp,100._dp,.5_dp,.05_dp,0._dp,0._dp,60,3, &
        american=[.true.,.false.],dividends=schedule)
    call require(all(pair%status == qf_ok),'elemental deterministic exercise')
    call check(pair(1)%price,120-100*exp(-.01_dp),5.e-14_dp,'exercise immediately before dividend')
    call check(pair(2)%price,0._dp,1.e-14_dp,'European call expires worthless after dividend')

    ! When the jump exhausts the stock, zero is absorbing.
    call make_cash_dividends([.35_dp],[200._dp],schedule,status)
    pair = finite_difference_price(qf_put,100._dp,100._dp,1._dp,.05_dp,0._dp,0._dp,60,3, &
        american=[.true.,.false.],dividends=schedule)
    call require(all(pair%status == qf_ok),'deterministic absorbing-zero status')
    call check(pair(1)%price,100*exp(-.05_dp*.35_dp),5.e-14_dp,'American exercise after exhausting jump')
    call check(pair(2)%price,100*exp(-.05_dp),5.e-14_dp,'European absorbing-zero value')

    ! A linear post-jump continuation is reproduced exactly between grid
    ! nodes and between the first node and absorbing zero.
    stock = [1._dp,3._dp,5._dp]
    after = stock
    obstacle = 0
    call apply_cash_jump(qf_call,stock,obstacle,2._dp,0._dp,0._dp,1.5_dp,.false.,after,before)
    call require(maxval(abs(after-[0._dp,1.5_dp,3.5_dp])) < 1.e-14_dp,'linear cash jump')
    after = stock
    call apply_cash_jump(qf_call,stock,stock-1._dp,2._dp,0._dp,0._dp,1.5_dp,.true.,after,before)
    call require(maxval(abs(after-[0._dp,2._dp,4._dp])) < 1.e-14_dp,'pre-jump exercise projection')
    after = stock
    call apply_cash_jump(qf_call,stock,obstacle,2._dp,0._dp,0._dp,.25_dp,.false.,after,before)
    call check(after(0),.75_dp,1.e-14_dp,'interpolate between zero and low grid boundary')

    call make_cash_dividends([.29_dp,.83_dp],[1._dp,2._dp],schedule,status)
    call require(status == qf_ok,'two cash events')
    pair = finite_difference_price(qf_put,100._dp,103._dp,1._dp,.05_dp,0._dp,.2_dp,600,503, &
        american=[.true.,.false.],dividends=schedule)
    call require(all(pair%status == qf_ok),'off-grid cash status')
    call require(pair(1)%price > pair(2)%price,'cash American premium')
    coarse = finite_difference_price(qf_put,100._dp,103._dp,1._dp,.05_dp,0._dp,.2_dp,300,251,dividends=schedule)
    call require(coarse%status == qf_ok,'coarse cash grid')
    call check(coarse%price,pair(1)%price,.018_dp,'cash grid refinement')
    vanilla = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.05_dp,0._dp,.2_dp,200,200,.false.)
    call make_cash_dividends([.4_dp],[0._dp],schedule,status)
    val = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.05_dp,0._dp,.2_dp,200,200,.false.,dividends=schedule)
    call require(val%status == qf_ok .and. vanilla%status == qf_ok,'zero event equals no event')
    call check(val%price,vanilla%price,0._dp,'bitwise zero event price')
    call make_cash_dividends([.7_dp,.3_dp],[1._dp,2._dp],schedule,status)
    call require(status == qf_invalid,'unsorted events rejected')
    val = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.05_dp,0._dp,.2_dp,100,100,dividends=schedule)
    call require(val%status == qf_invalid,'failed constructor invalidates schedule')
    call make_cash_dividends([.5_dp,.5_dp],[1._dp,2._dp],schedule,status)
    call require(status == qf_invalid,'duplicate events rejected')
    call make_cash_dividends([.0_dp],[1._dp],schedule,status)
    call require(status == qf_invalid,'valuation-date events rejected')
    call make_cash_dividends([.5_dp],[-1._dp],schedule,status)
    call require(status == qf_invalid,'negative cash rejected')
    call make_cash_dividends([1._dp],[1._dp],schedule,status)
    val = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.05_dp,0._dp,.2_dp,100,100,dividends=schedule)
    call require(val%status == qf_invalid,'expiry-date event rejected')
    print '(a)', 'Cash dividends: 24 QuantLib comparisons and jump, schedule, and boundary checks passed.'
contains
    subroutine require(ok,message)
        logical, intent(in) :: ok
        character(*), intent(in) :: message
        if (ok) return
        write(error_unit,'(a)') message
        stop 1
    end subroutine require
    subroutine check(a,b,tol,message)
        real(dp), intent(in) :: a,b,tol
        character(*), intent(in) :: message
        if (abs(a-b) <= tol) return
        write(error_unit,*) a,b
        call require(.false.,message)
    end subroutine check
end program test_cash

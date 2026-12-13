program test_fd_mesh
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,bsm_result,bsm_price_greeks
    use qf_fd_mesh, only: concentrated_log_grid,local_generator
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,make_cash_dividends
    use qf_fd_iv, only: fd_implied_vol,fd_iv_result
    use qf_fd_refine, only: fd_iv_grid_check,fd_iv_grid_result,grid_compared
    use qf_fd_quotes, only: fd_bid_ask_result,fd_quote_iv_triplet,bid_ask_ok
    use qf_tridiagonal, only: solve_variable_policy_tridiagonal
    implicit none
    real(dp) :: x(0:160),hm,hp,down,up,sol(3),work(3),t,vol
    logical :: one,ok
    type(fd_result) :: uniform,cluster,call_put(2),cash(2),zero_a,zero_b
    type(fd_iv_result) :: fit
    type(fd_iv_grid_result) :: grid
    type(fd_bid_ask_result) :: band
    type(bsm_result) :: ref
    type(cash_dividends) :: schedule
    integer :: status

    call concentrated_log_grid(2._dp,.3_dp,x)
    if (x(0) /= -2 .or. x(80) /= 0 .or. x(160) /= 2) error stop 'mesh anchors'
    if (any(x(1:) <= x(:159))) error stop 'mesh must increase'
    hm = x(80)-x(79)
    hp = x(81)-x(80)
    if (max(hm,hp) >= .025_dp) error stop 'no concentration at spot'
    call local_generator(hm,hp,.25_dp,.03_dp,down,up,one)
    if (one .or. min(down,up) <= 0) error stop 'diffusive generator'
    if (abs(down*hm**2+up*hp**2-.25_dp**2) > 1.e-14_dp) error stop 'log variance'
    if (abs(down*(exp(-hm)-1)+up*(exp(hp)-1)-.03_dp) > 1.e-13_dp) error stop 'stock drift'
    call local_generator(hm,hp,1.e-8_dp,-.04_dp,down,up,one)
    if (.not. one .or. up /= 0 .or. down <= 0) error stop 'positive one-sided fallback'
    if (abs(down*(exp(-hm)-1)+.04_dp) > 1.e-14_dp) error stop 'fallback drift'

    call solve_variable_policy_tridiagonal([0._dp,-.2_dp,-.1_dp],[-.3_dp,-.4_dp,0._dp], &
        [.4_dp,.6_dp,2.8_dp],[0._dp,0._dp,0._dp],[.false.,.false.,.false.],sol,work,ok)
    if (.not. ok .or. maxval(abs(sol-[1._dp,2._dp,3._dp])) > 1.e-14_dp) error stop 'variable tridiagonal'

    t = 3._dp/365
    vol = .24_dp
    ref = bsm_price_greeks(qf_call,100._dp,100._dp,t,.035_dp,.01_dp,vol)
    uniform = finite_difference_price(qf_call,100._dp,100._dp,t,.035_dp,.01_dp,vol,160,240,american=.false.)
    cluster = finite_difference_price(qf_call,100._dp,100._dp,t,.035_dp,.01_dp,vol,160,240, &
        american=.false.,concentrated=.true.)
    if (uniform%status /= qf_ok .or. cluster%status /= qf_ok) error stop 'short time pricing'
    if (abs(cluster%price-ref%price) >= abs(uniform%price-ref%price)) error stop 'ATM price improvement'
    if (abs(cluster%delta-ref%delta) > 2.e-4_dp .or. abs(cluster%gamma-ref%gamma) > 3.e-4_dp) &
        error stop 'short European Greeks'
    fit = fd_implied_vol(qf_call,100._dp,100._dp,t,.035_dp,.01_dp,ref%price,160,240, &
        american=.false.,concentrated=.true.)
    if (fit%status /= qf_ok .or. abs(fit%vol-vol) > .00025_dp) error stop 'short European IV'
    call_put = finite_difference_price([qf_call,qf_put],100._dp,107._dp,.8_dp,.03_dp,.01_dp,.2_dp,220,400, &
        american=.false.,concentrated=.true.)
    if (any(call_put%status /= qf_ok)) error stop 'parity pricing'
    if (abs(call_put(1)%price-call_put(2)%price-(100*exp(-.008_dp)-107*exp(-.024_dp))) > 1.e-4_dp) &
        error stop 'stock drift parity'

    call make_cash_dividends([.2_dp,.7_dp],[1.25_dp,1.5_dp],schedule,status)
    if (status /= qf_ok) error stop 'test schedule'
    cash = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,[.23_dp,.31_dp],160,240, &
        dividends=schedule,concentrated=.true.)
    if (any(cash%status /= qf_ok) .or. any(cash%price < 5._dp)) error stop 'cash and exercise'
    call fd_quote_iv_triplet(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(1)%price,cash(2)%price,160,240, &
        fit,band,dividends=schedule,concentrated=.true.)
    if (band%status /= bid_ask_ok .or. abs(band%bid%vol-.23_dp) > 1.e-8_dp .or. abs(band%ask%vol-.31_dp) > 1.e-8_dp) &
        error stop 'cash endpoints use concentrated grid'
    grid = fd_iv_grid_check(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(1)%price,160,240, &
        dividends=schedule,concentrated=.true.)
    if (grid%status /= grid_compared .or. abs(grid%coarse%vol-.23_dp) > 1.e-8_dp) error stop 'concentrated refinement'
    fit = fd_implied_vol(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,cash(1)%price,320,480, &
        dividends=schedule,concentrated=.true.)
    if (grid%fine%vol /= fit%vol) error stop 'refinement must use concentrated grid twice'
    zero_a = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,0._dp,160,240,dividends=schedule)
    zero_b = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,0._dp,160,240, &
        dividends=schedule,concentrated=.true.)
    if (zero_a%status /= qf_ok .or. zero_b%status /= qf_ok .or. zero_a%price /= zero_b%price) error stop 'zero vol'
    print '(a)', 'FD concentrated mesh: generator, short options, parity, cash, IV and refinement passed.'
end program test_fd_mesh

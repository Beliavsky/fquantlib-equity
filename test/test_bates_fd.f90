program test_bates_fd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_bates, only: bates_price,heston_result
    use qf_heston_fd, only: heston_fd_price
    use qf_bates_fd, only: bates_fd_price,bates_jumps,heston_fd_result,heston_parameters,cash_dividends,make_cash_dividends
    use qf_bates_jump_grid, only: bates_jump_grid,build_jump_grid,add_jump_generator,jump_operator_rate
    implicit none
    type(heston_parameters), parameter :: p=heston_parameters(.04_dp,2._dp,.04_dp,.25_dp,-.5_dp)
    type(heston_parameters), parameter :: pure_jump=heston_parameters(0._dp,0._dp,0._dp,0._dp,0._dp)
    type(bates_jumps), parameter :: jump=bates_jumps(.2_dp,-.5_dp,.4_dp),zero=bates_jumps(0._dp,-.5_dp,.4_dp)
    type(bates_jumps), parameter :: fixed=bates_jumps(.9_dp,log(.75_dp),0._dp)
    real(dp), parameter :: spots(3) = [90._dp,100._dp,110._dp]
    real(dp), parameter :: american_ref(3) = [11.619920_dp,6.714240_dp,4.261583_dp]
    real(dp), parameter :: european_ref(3) = [11.302917_dp,6.589881_dp,4.191455_dp]
    type(heston_fd_result) :: euro,america,base,no_jump,bad
    type(heston_result) :: formula
    type(cash_dividends) :: cash
    type(bates_jump_grid) :: operators
    real(dp) :: stock(0:40),u(0:40,0:1),value(0:40,0:1),exact
    integer :: i,status

    do i=0,40
        stock(i)=exp((i-20)*.13_dp)
    end do
    call build_jump_grid(stock,jump,32,operators)
    u(:,0)=1
    u(:,1)=stock
    value=0
    call add_jump_generator(operators,u,value)
    exact=jump%intensity*(exp(jump%log_mean+.5_dp*jump%log_stddev**2)-1)
    if (abs(jump_operator_rate(jump)-exact) > 2e-16_dp) error stop 'Bates drift compensation'
    if (maxval(abs(value(:,0))) > 1e-13_dp) error stop 'Bates jump constant invariant'
    if (maxval(abs(value(1:39,1)-exact*stock(1:39))) > 2e-13_dp) error stop 'Bates jump stock invariant'

    do i=1,3
        euro=bates_fd_price(qf_put,spots(i),100._dp,.5_dp,.03_dp,0._dp,p,jump,.false.,192,64,180)
        america=bates_fd_price(qf_put,spots(i),100._dp,.5_dp,.03_dp,0._dp,p,jump,.true.,192,64,180)
        formula=bates_price(qf_put,spots(i),100._dp,.5_dp,.03_dp,0._dp,p,jump)
        if (any([euro%status,america%status,formula%status] /= qf_ok)) error stop 'Bates put status'
        if (abs(euro%price-european_ref(i)) > .018_dp .or. abs(euro%price-formula%price) > .018_dp) &
            error stop 'Bates European literature and Fourier checks'
        if (abs(america%price-american_ref(i)) > .018_dp .or. america%price <= euro%price) &
            error stop 'Bates American literature check'
    end do
    euro=bates_fd_price(qf_call,100._dp,100._dp,.5_dp,.03_dp,0._dp,p,jump,.false.,160,48,144)
    america=bates_fd_price(qf_call,100._dp,100._dp,.5_dp,.03_dp,0._dp,p,jump,.true.,160,48,144)
    if (any([euro%status,america%status] /= qf_ok)) error stop 'Bates non-dividend call'
    if (abs(america%price-euro%price) > .001_dp) error stop 'Unexpected Bates call exercise premium'

    call make_cash_dividends([.25_dp],[8._dp],cash,status)
    if (status /= qf_ok) error stop 'Bates cash event'
    base=heston_fd_price(qf_put,100._dp,100._dp,.5_dp,.04_dp,0._dp,p,.true.,192,64,160,dividends=cash)
    no_jump=bates_fd_price(qf_put,100._dp,100._dp,.5_dp,.04_dp,0._dp,p,zero,.true.,192,64,160,dividends=cash)
    if (base%status /= qf_ok .or. no_jump%status /= qf_ok .or. base%price /= no_jump%price) &
        error stop 'Zero jumps must recover Heston with cash exactly'
    euro=bates_fd_price(qf_call,100._dp,100._dp,.5_dp,.04_dp,0._dp,pure_jump,fixed,.false.,480,12,400,dividends=cash)
    america=bates_fd_price(qf_call,100._dp,100._dp,.5_dp,.04_dp,0._dp,pure_jump,fixed,.true.,480,12,400,dividends=cash)
    if (any([euro%status,america%status] /= qf_ok)) error stop 'Bates pure jump cash status'
    if (abs(euro%price-3.512482217061263_dp) > .015_dp) error stop 'Double Poisson cash European'
    if (abs(america%price-5.414920737624788_dp) > .015_dp) error stop 'Double Poisson pre-dividend exercise'
    euro=bates_fd_price(qf_put,100._dp,100._dp,.5_dp,.04_dp,0._dp,pure_jump,fixed,.false.,480,12,400)
    america=bates_fd_price(qf_put,100._dp,100._dp,.5_dp,.04_dp,0._dp,pure_jump,fixed,.true.,480,12,400)
    if (any([euro%status,america%status] /= qf_ok)) error stop 'Bates pure jump put status'
    if (abs(euro%price-6.8748379731_dp) > .02_dp) error stop 'Pure jump European put'
    if (abs(america%price-7.25906_dp) > .025_dp) error stop 'American put consistent with refined Bermudan ladder'
    bad=bates_fd_price(qf_put,100._dp,100._dp,.5_dp,.04_dp,0._dp,p,jump,jump_order=31)
    if (bad%status /= qf_invalid .or. .not. ieee_is_nan(bad%price)) error stop 'Invalid jump quadrature order'
    print '(a)', 'Bates FD: generator invariants, literature and Fourier prices, and pure-jump cash ordering passed.'
end program test_bates_fd

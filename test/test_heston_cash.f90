program test_heston_cash
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters
    use qf_heston_fd, only: heston_fd_price,heston_fd_result,cash_dividends,make_cash_dividends
    use qf_fd, only: finite_difference_price,fd_result
    implicit none
    type(heston_parameters), parameter :: p=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1.6_dp,.04_dp,0._dp,0._dp)
    type(heston_parameters), parameter :: deterministic=heston_parameters(0._dp,1.6_dp,0._dp,.48_dp,-.65_dp)
    type(heston_parameters) :: model
    type(heston_fd_result) :: european,american,out,base,zero,fine
    type(fd_result) :: old
    type(cash_dividends) :: schedule,bad
    real(dp) :: expected,ref,t,s,k,r,q,ts(3),ds(3),emax,amax
    integer :: status,unit,io,side,early,n,nd
    logical :: ex

    ! The only optimal opportunity in this deterministic witness is just BEFORE the jump.
    call make_cash_dividends([.37_dp],[15._dp],schedule,status)
    if (status /= qf_ok) error stop 'Cash schedule setup'
    european=heston_fd_price(qf_call,100._dp,90._dp,1._dp,.05_dp,0._dp,deterministic,dividends=schedule)
    american=heston_fd_price(qf_call,100._dp,90._dp,1._dp,.05_dp,0._dp,deterministic,american=.true.,dividends=schedule)
    expected=100-90*exp(-.05_dp*.37_dp)
    if (european%status /= qf_ok .or. american%status /= qf_ok) error stop 'Deterministic cash exercise status'
    if (abs(european%price-max(0._dp,100-15*exp(-.05_dp*.37_dp)-90*exp(-.05_dp))) > 1.e-11_dp) &
        error stop 'Deterministic cash European'
    if (abs(american%price-expected) > 1.e-11_dp .or. american%time_steps /= 0) error stop 'Pre-dividend exercise ordering'

    ! Shift goes all the way to absorbing S=0, not the lowest positive grid point.
    call make_cash_dividends([.21_dp,.46_dp,.78_dp],[15._dp,120._dp,3._dp],schedule,status)
    out=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,0._dp,deterministic,dividends=schedule)
    if (out%status /= qf_ok .or. abs(out%price-100*exp(-.04_dp)) > 1.e-11_dp) error stop 'Cash absorption'

    call make_cash_dividends([.21_dp,.46_dp,.78_dp],[2._dp,2.6_dp,3._dp],schedule,status)
    out=heston_fd_price(qf_put,98._dp,100._dp,1._dp,.04_dp,.01_dp,constant,.true.,320,92,400,dividends=schedule)
    old=finite_difference_price(qf_put,98._dp,100._dp,1._dp,.04_dp,.01_dp,.2_dp,1024,1536,.true., &
                                dividends=schedule,concentrated=.true.)
    if (out%status /= qf_ok .or. old%status /= qf_ok) error stop 'Constant variance scheduled put'
    if (abs(out%price-old%price) > .018_dp) error stop 'Cash Heston versus constant-volatility FD'
    if (out%time_steps < 400 .or. out%time_steps > 404) error stop 'Exact cash event step count'

    european=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,p,dividends=schedule)
    fine=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,p,.false.,320,96,320,1.25_dp,dividends=schedule)
    if (european%status /= qf_ok .or. fine%status /= qf_ok) error stop 'Scheduled tail availability'
    if (abs(european%price-fine%price) > .02_dp) error stop 'Cash domain/mesh sensitivity'

    call make_cash_dividends([.37_dp],[0._dp],schedule,status)
    base=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,p,.true.)
    zero=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,p,.true.,dividends=schedule)
    if (zero%status /= qf_ok .or. zero%price /= base%price .or. zero%time_steps /= base%time_steps) &
        error stop 'Zero cash must preserve the old price'
    call make_cash_dividends([1._dp],[2._dp],schedule,status)
    out=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,.01_dp,p,dividends=schedule)
    if (out%status /= qf_invalid .or. .not. ieee_is_nan(out%price)) error stop 'Dividend on expiry allowed'
    out=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,.01_dp,p,dividends=bad)
    if (out%status /= qf_invalid) error stop 'Unconstructed dividend schedule allowed'

    open(newunit=unit,file='fixtures/heston_fd_cash_reference.csv',status='old',action='read')
    read(unit,*)
    n=0
    emax=0
    amax=0
    do
        read(unit,*,iostat=io) side,early,s,k,t,r,q,model%v0,model%kappa,model%theta,model%sigma,model%rho, &
                              ref,nd,ts(1),ds(1),ts(2),ds(2),ts(3),ds(3)
        if (io == iostat_end) exit
        if (io /= 0 .or. nd < 1 .or. nd > 3) error stop 'Invalid cash Heston fixture'
        call make_cash_dividends(ts(:nd),ds(:nd),schedule,status)
        if (status /= qf_ok) error stop 'Invalid fixture schedule'
        ex=early==1
        out=heston_fd_price(side,s,k,t,r,q,model,ex,256,84,240,dividends=schedule)
        if (out%status /= qf_ok) error stop 'Cash Heston reference status'
        if (ex) then
            amax=max(amax,abs(out%price-ref))
        else
            emax=max(emax,abs(out%price-ref))
        end if
        n=n+1
    end do
    close(unit)
    if (n /= 25 .or. max(emax,amax) > .035_dp) error stop 'Cash Heston reference error'
    print '(a,i0,a,2es12.4)', 'Cash Heston: ',n,' references; max European / American errors ',emax,amax
end program test_heston_cash

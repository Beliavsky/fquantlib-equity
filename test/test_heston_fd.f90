program test_heston_fd
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid
    use qf_fd, only: fd_result,finite_difference_price
    use qf_heston, only: heston_parameters,heston_result,heston_price
    use qf_heston_fd, only: heston_fd_result,heston_fd_price
    implicit none
    type(heston_parameters), parameter :: model=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1.6_dp,.04_dp,0._dp,-.65_dp)
    type(heston_parameters), parameter :: no_variance=heston_parameters(0._dp,0._dp,.04_dp,.48_dp,-.65_dp)
    type(heston_parameters) :: p
    type(heston_fd_result) :: out,american,european,expanded,low,high,upp
    type(heston_result) :: analytic
    type(fd_result) :: classic
    integer :: io,unit,n,side,early
    real(dp) :: s,k,t,r,q,ref,max_e,max_a,parity
    logical :: ee

    open(newunit=unit,file='fixtures/heston_fd_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    n=0
    max_e=0
    max_a=0
    do
        read(unit,*,iostat=io) side,early,s,k,t,r,q,p%v0,p%kappa,p%theta,p%sigma,p%rho,ref
        if (io == iostat_end) exit
        if (io /= 0) error stop 'invalid Heston FD fixture'
        ee=early==1
        out=heston_fd_price(side,s,k,t,r,q,p,ee,192,64,240)
        if (out%status /= qf_ok) error stop 'No Heston FD reference price'
        if (ee) then
            max_a=max(max_a,abs(out%price-ref))
        else
            max_e=max(max_e,abs(out%price-ref))
        end if
        n=n+1
    end do
    close(unit)
    if (n /= 34 .or. max_e > .025_dp .or. max_a > .035_dp) error stop 'Heston FD reference tolerance'

    european=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,.false.)
    american=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,.true.)
    expanded=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,.true.,256,100,320,1.25_dp)
    if (any([european%status,american%status,expanded%status] /= qf_ok)) error stop 'Heston put convergence'
    if (american%price-european%price < .15_dp) error stop 'American put premium missing'
    if (abs(expanded%price-american%price) > .02_dp) error stop 'Heston FD domain sensitivity'
    out=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,.01_dp,model,.false.)
    parity=100*(exp(-.01_dp)-exp(-.04_dp))
    if (abs(out%price-european%price-parity) > .002_dp) error stop 'European Heston FD parity'
    out=heston_fd_price(qf_call,100._dp,97._dp,1._dp,.025_dp,.10_dp,model,.true.)
    european=heston_fd_price(qf_call,100._dp,97._dp,1._dp,.025_dp,.10_dp,model,.false.)
    if (out%status /= qf_ok .or. european%status /= qf_ok) error stop 'Heston call convergence'
    if (out%price-european%price < .8_dp) error stop 'Dividend call exercise premium missing'
    american=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,0._dp,model,.true.)
    european=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,0._dp,model,.false.)
    if (abs(american%price-european%price) > .002_dp) error stop 'Non-dividend call early-exercise artifact'

    ! Constant variance should give the existing one-dimensional FD price.
    out=heston_fd_price(qf_put,96._dp,100._dp,1._dp,.045_dp,.01_dp,constant,.true.,256,88,320)
    classic=finite_difference_price(qf_put,96._dp,100._dp,1._dp,.045_dp,.01_dp,.2_dp,640,1024,.true.,concentrated=.true.)
    if (out%status /= qf_ok .or. classic%status /= qf_ok) error stop 'Constant-variance American put'
    if (abs(out%price-classic%price) > .015_dp) error stop 'Constant variance vs one-dimensional FD'
    out=heston_fd_price(qf_call,103._dp,100._dp,1._dp,.045_dp,.01_dp,no_variance)
    if (out%status /= qf_ok .or. out%time_steps /= 0 .or. &
        abs(out%price-(103*exp(-.01_dp)-100*exp(-.045_dp))) > 1.0e-11_dp) error stop 'Absorbing zero variance'
    p=model
    p%v0=0
    out=heston_fd_price(qf_put,100._dp,100._dp,.5_dp,.02_dp,.01_dp,p,.false.,256,100,300)
    analytic=heston_price(qf_put,100._dp,100._dp,.5_dp,.02_dp,.01_dp,p)
    if (out%status /= qf_ok .or. analytic%status /= qf_ok) error stop 'Zero initial variance'
    if (abs(out%price-analytic%price) > .02_dp) error stop 'Zero initial variance vs analytic'
    out=heston_fd_price(qf_call,105._dp,100._dp,0._dp,.045_dp,.01_dp,model)
    if (out%status /= qf_expired .or. out%price /= 5) error stop 'Heston expiry'
    out=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.045_dp,.01_dp,model,spot_steps=21)
    if (out%status /= qf_invalid .or. .not. ieee_is_nan(out%price)) error stop 'Invalid Heston grid'
    low=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.035_dp,.01_dp,model,.false.,80,28,80)
    high=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.035_dp,.01_dp,model,.false.,256,96,360)
    upp=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.035_dp,.01_dp,model,.false.,320,110,400)
    analytic=heston_price(qf_call,100._dp,100._dp,1._dp,.035_dp,.01_dp,model)
    if (any([low%status,high%status,upp%status,analytic%status] /= qf_ok)) error stop 'Heston refinement availability'
    if (abs(high%price-analytic%price) >= abs(low%price-analytic%price)) error stop 'Heston mesh refinement'
    if (abs(high%price-upp%price) > .008_dp) error stop 'Heston higher-resolution consistency'
    print '(a,i0,a,2(es11.4,1x))', 'Heston FD: ',n,' references; max European / American error ',max_e,max_a
end program test_heston_fd

program test_sv_mc_position
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston_lsm, only: sv_mc_position,heston_lsm_result,heston_bermudan_mc_position
    use qf_bates_lsm, only: bates_bermudan_mc_position,bates_jumps,heston_parameters,cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    integer, parameter :: np=262144
    type(heston_lsm_result) :: legs(2),reverse(2)
    type(sv_mc_position) :: pos,other
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(exercise_schedule) :: dates
    type(cash_dividends) :: cash
    real(dp) :: mean,sd,independent
    integer :: status

    model=heston_parameters(.22_dp**2,1._dp,.22_dp**2,0._dp,0._dp)
    call heston_bermudan_mc_position([qf_call,qf_call],100._dp,[100._dp,101._dp],.5_dp,.03_dp,.012_dp,model, &
        [1._dp,-1._dp],legs,pos,pricing_paths=np,steps=32,seed=49)
    call check(pos,.4721473531_dp,.4879278927_dp)
    call leg_sum(pos,legs,[1._dp,-1._dp])
    independent=norm2([legs(1)%estimate%standard_error,legs(2)%estimate%standard_error])
    if (independent<25*pos%standard_error) error stop 'call spread covariance not captured'
    print '(a,3f14.8)', 'European spread: price, paired SE, independent-leg SE ',pos%price,pos%standard_error,independent

    call heston_bermudan_mc_position([qf_call,qf_put],100._dp,[100._dp,100._dp],.5_dp,.03_dp,.012_dp,model, &
        [1._dp,1._dp],legs,pos,pricing_paths=np,steps=32,seed=49)
    call check(pos,12.2907631633_dp,9.5791659671_dp)
    call leg_sum(pos,legs,[1._dp,1._dp])
    call heston_bermudan_mc_position([qf_call,qf_put],100._dp,[100._dp,100._dp],.5_dp,.03_dp,.012_dp,model, &
        [1._dp,-1._dp],legs,pos,training_paths=4096,pricing_paths=32768,steps=32,seed=49,stock_control=.true.)
    call leg_sum(pos,legs,[1._dp,-1._dp])
    if (abs(pos%price-.8906024451_dp)>1.e-10_dp .or. abs(pos%stock_beta-1)>1.e-12_dp .or. &
        pos%standard_error>1.e-12_dp .or. pos%raw_standard_error<.07_dp) error stop 'controlled put-call parity'

    ! Independent pure-jump cash witness. The call exercises before
    ! the second dividend on no-jump histories; the put continues to
    ! expiry. The oracle enumerates the shared arrival counts at each
    ! cash interval. Including the 0.35 decision does not change it.
    model=heston_parameters(0._dp,1._dp,0._dp,.25_dp,-.5_dp)
    jump=bates_jumps(.9_dp,log(.75_dp),0._dp)
    call make_exercise_schedule([.35_dp,.50_dp],dates,status)
    if (status/=qf_ok) error stop 'exercise fixture'
    call make_cash_dividends([.20_dp,.50_dp],[8._dp,6._dp],cash,status)
    if (status/=qf_ok) error stop 'cash fixture'
    call cash_oracle(mean,sd)
    call bates_bermudan_mc_position([qf_call,qf_put],100._dp,[100._dp,100._dp],.75_dp,.04_dp,0._dp,model,jump, &
        [1.25_dp,-.65_dp],legs,pos,dates,32768,np,48,51,cash,.true.)
    call check(pos,mean,sd)
    call leg_sum(pos,legs,[1.25_dp,-.65_dp])
    if (abs(legs(1)%estimate%early_exercise_fraction-exp(-.45_dp))>.012_dp .or. &
        legs(2)%estimate%early_exercise_fraction>.01_dp) error stop 'fixture did not stop legs on different dates'
    print '(a,4f14.8)', 'Bermudan cash: price, oracle price, paired SE, oracle SE ', &
        pos%price,mean,pos%standard_error,sd/sqrt(real(np,dp))
    call bates_bermudan_mc_position([qf_put,qf_call],100._dp,[100._dp,100._dp],.75_dp,.04_dp,0._dp,model,jump, &
        [-.65_dp,1.25_dp],reverse,other,dates,32768,np,48,51,cash,.true.)
    if (other%status/=qf_ok .or. abs(other%price-pos%price)>1.e-12_dp .or. other%standard_error/=pos%standard_error) &
        error stop 'reordered legs'
    call bates_bermudan_mc_position([qf_put,qf_put],100._dp,[100._dp,100._dp],.75_dp,.04_dp,0._dp,model,jump, &
        [1._dp,-1._dp],legs,pos,dates,2048,8192,24,17,cash,.true.)
    if (pos%status/=qf_ok .or. pos%price/=0 .or. pos%standard_error/=0) error stop 'identical cash positions must cancel'

    call bates_bermudan_mc_position([qf_put,7],100._dp,[100._dp,100._dp],.75_dp,.04_dp,0._dp,model,jump, &
        [1._dp,1._dp],legs,pos,dates,2048,8192,24,17,cash,.true.)
    if (pos%status/=qf_invalid .or. legs(1)%estimate%status/=qf_ok) error stop 'bad weighted leg'
    call bates_bermudan_mc_position([qf_put,7],100._dp,[100._dp,100._dp],.75_dp,.04_dp,0._dp,model,jump, &
        [1._dp,0._dp],legs,pos,dates,2048,8192,24,17,cash,.true.)
    if (pos%status/=qf_ok .or. pos%price/=legs(1)%estimate%price .or. &
        pos%standard_error/=legs(1)%estimate%standard_error) error stop 'ignored zero-quantity leg'
contains
    subroutine leg_sum(p,rows,quantity)
        type(sv_mc_position), intent(in) :: p
        type(heston_lsm_result), intent(in) :: rows(:)
        real(dp), intent(in) :: quantity(:)
        integer :: i
        real(dp) :: value
        if (p%status/=qf_ok) error stop 'position status'
        value=0
        do i=1,size(rows)
            if (rows(i)%estimate%status/=qf_ok) error stop 'leg status'
            value=value+quantity(i)*rows(i)%estimate%price
        end do
        if (abs(value-p%price)>3.e-11_dp) error stop 'position is not the signed sum'
    end subroutine leg_sum

    subroutine check(p,expected,expected_sd)
        type(sv_mc_position), intent(in) :: p
        real(dp), intent(in) :: expected,expected_sd
        real(dp) :: target
        if (p%status/=qf_ok .or. p%pricing_paths/=np) error stop 'position samples'
        target=expected_sd/sqrt(real(np,dp))
        if (abs(p%price-expected)>4*target .or. abs(p%standard_error-target)>.025_dp*target) error stop 'paired moments'
    end subroutine check

    pure subroutine cash_oracle(mean,sd)
        real(dp), intent(out) :: mean,sd
        real(dp) :: w1,w2,w3,pre,post,terminal,call_pay,put_pay,z,m2
        integer :: a,b,c
        mean=0
        m2=0
        w1=exp(-.18_dp)
        do a=0,16
            w2=exp(-.27_dp)
            do b=0,16
                pre=max(0._dp,100*exp(.265_dp*.20_dp)*.75_dp**a-8)*exp(.265_dp*.30_dp)*.75_dp**b
                post=max(0._dp,pre-6)
                w3=exp(-.225_dp)
                do c=0,16
                    terminal=post*exp(.265_dp*.25_dp)*.75_dp**c
                    call_pay=max(0._dp,terminal-100)*exp(-.04_dp*.75_dp)
                    if (a+b==0) call_pay=max(0._dp,pre-100)*exp(-.04_dp*.50_dp)
                    put_pay=max(0._dp,100-terminal)*exp(-.04_dp*.75_dp)
                    z=1.25_dp*call_pay-.65_dp*put_pay
                    mean=mean+w1*w2*w3*z
                    m2=m2+w1*w2*w3*z*z
                    w3=w3*.225_dp/(c+1)
                end do
                w2=w2*.27_dp/(b+1)
            end do
            w1=w1*.18_dp/(a+1)
        end do
        sd=sqrt(m2-mean*mean)
    end subroutine cash_oracle
end program test_sv_mc_position

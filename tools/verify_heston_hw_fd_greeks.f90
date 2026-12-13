program verify_heston_hw_fd_greeks
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: a
    type(cash_dividends) :: cash
    type(exercise_schedule) :: ex
    integer :: grid,i,side,style,j,st,k
    integer, parameter :: nx(2)=[129,241],nv(2)=[37,51],nr(2)=[21,27],nt(2)=[96,170]
    real(dp), parameter :: strikes(3)=[85._dp,100._dp,110._dp]
    real(dp) :: t,ex_date,strike
    print '(a)', 'mode,grid,style,side,strike,t,ex_date,price,delta,gamma,vega'
    do grid=1,2
        m=heston_parameters(.05_dp,1.1_dp,.045_dp,.38_dp,-.55_dp)
        hw=heston_hw_rate_parameters(.09_dp,.018_dp)
        do style=0,2
            do side=qf_put,qf_call,2
                do k=1,size(strikes)
                    strike=strikes(k)
                    if (style==1) then
                        ! Quarterly dates plus terminal exercise.
                        call make_exercise_schedule([91._dp,182._dp,273._dp]/365,ex,st)
                        if (st/=qf_ok) error stop 'quarterly schedule'
                        a=heston_hw_fd_price(side,100._dp,strike,1._dp,.035_dp,.018_dp,m,hw,.3_dp, &
                            nx(grid),nv(grid),nr(grid),nt(grid),exercise=ex,greeks=.true.)
                    else
                        a=heston_hw_fd_price(side,100._dp,strike,1._dp,.035_dp,.018_dp,m,hw,.3_dp, &
                            nx(grid),nv(grid),nr(grid),nt(grid),american=style==2,greeks=.true.)
                    end if
                    call emit(0,grid,style,side,strike,1._dp,0._dp,a)
                end do
            end do
        end do

        ! sigma_v=kappa=0: independent conditional Gaussian reference with a
        ! single cash dividend on the one Bermudan decision date.
        m=heston_parameters(.04_dp,0._dp,.04_dp,0._dp,-.3_dp)
        hw=heston_hw_rate_parameters(.15_dp,.025_dp)
        do i=1,2
            ex_date=merge(.5_dp,1._dp/365,i==1)
            t=merge(1.25_dp,45._dp/365,i==1)
            call make_cash_dividends([ex_date],[12._dp],cash,st)
            if (st/=qf_ok) error stop 'cash event'
            call make_exercise_schedule([ex_date],ex,st)
            if (st/=qf_ok) error stop 'cash schedule'
            do j=0,1
                do side=qf_put,qf_call,2
                    strike=merge(95._dp,105._dp,side==qf_call)
                    if (i==2) strike=merge(99._dp,88._dp,side==qf_call)
                    a=heston_hw_fd_price(side,100._dp,strike,t,.04_dp,.01_dp,m,hw,.35_dp, &
                        nx(grid),nv(grid),nr(grid),nt(grid),exercise=ex,dividends=cash, &
                        exercise_before_cash=j==1,greeks=.true.)
                    call emit(i,grid,j,side,strike,t,ex_date,a)
                end do
            end do
        end do
    end do
contains
    subroutine emit(mode,grid,style,side,strike,t,ex_date,r)
        integer, intent(in) :: mode,grid,style,side
        real(dp), intent(in) :: strike,t,ex_date
        type(heston_hw_fd_result), intent(in) :: r
        if (r%status/=qf_ok.or.r%greeks_status/=qf_ok) error stop 'Greek benchmark status'
        print '(4(i0,a),6(es24.15,a),es24.15)',mode,',',grid,',',style,',',side,',', &
            strike,',',t,',',ex_date,',',r%price,',',r%delta,',',r%gamma,',',r%initial_vol_vega
    end subroutine
end program

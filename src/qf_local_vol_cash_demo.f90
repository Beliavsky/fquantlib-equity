! Reproducible synthetic benchmark with genuinely spot-dependent diffusion.
module qf_local_vol_cash_demo
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,qf_invalid
    use qf_discount, only: forward_path
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_fd, only: fd_result
    use qf_local_vol_strip, only: local_vol_strip
    implicit none
    private
    integer, parameter, public :: cash_demo_side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp), parameter, public :: cash_demo_strikes(6)=[85._dp,100._dp,115._dp,85._dp,100._dp,115._dp]
    real(dp), parameter :: spot=100._dp,r=.08_dp,change=.125_dp,ex=.375_dp,t=.75_dp,amount=10._dp
    real(dp), parameter :: context(4,1)=reshape([spot,r,change,ex],[4,1])
    type, public :: local_vol_cash_report
        integer :: status=qf_invalid
        type(fd_result) :: european(6),pre(6),post(6),american(6),expiry_pre(6),expiry_post(6)
    end type
    public :: run_local_vol_cash_demo,cash_demo_sigma
contains
    pure function run_local_vol_cash_demo(nspace,ntime) result(out)
        integer, intent(in) :: nspace,ntime
        type(local_vol_cash_report) :: out
        type(cash_dividends) :: cash
        type(exercise_schedule) :: exercise
        type(forward_path) :: rates
        integer :: stat
        call make_cash_dividends([ex],[amount],cash,stat)
        if (stat/=qf_ok) return
        call make_exercise_schedule([ex],exercise,stat)
        if (stat/=qf_ok) return
        rates%ends=[change,ex,t]
        rates%rates=[r,r,r]
        out%european=local_vol_strip(cash_demo_side,spot,cash_demo_strikes,t,r,0._dp,cash_demo_sigma,context, &
            .34_dp,nspace,ntime,american=.false.,dividends=cash,concentrated=.true.,rate_path=rates)
        out%pre=local_vol_strip(cash_demo_side,spot,cash_demo_strikes,t,r,0._dp,cash_demo_sigma,context, &
            .34_dp,nspace,ntime,dividends=cash,concentrated=.true.,rate_path=rates,exercise=exercise,exercise_before_cash=.true.)
        out%post=local_vol_strip(cash_demo_side,spot,cash_demo_strikes,t,r,0._dp,cash_demo_sigma,context, &
            .34_dp,nspace,ntime,dividends=cash,concentrated=.true.,rate_path=rates,exercise=exercise,exercise_before_cash=.false.)
        out%american=local_vol_strip(cash_demo_side,spot,cash_demo_strikes,t,r,0._dp,cash_demo_sigma,context, &
            .34_dp,nspace,ntime,american=.true.,dividends=cash,concentrated=.true.,rate_path=rates)
        rates%ends=[change,ex]
        rates%rates=[r,r]
        out%expiry_pre=local_vol_strip(cash_demo_side,spot,cash_demo_strikes,ex,r,0._dp,cash_demo_sigma,context, &
            .34_dp,nspace,ntime,american=.false.,dividends=cash,concentrated=.true.,rate_path=rates,expiry_before_cash=.true.)
        out%expiry_post=local_vol_strip(cash_demo_side,spot,cash_demo_strikes,ex,r,0._dp,cash_demo_sigma,context, &
            .34_dp,nspace,ntime,american=.false.,dividends=cash,concentrated=.true.,rate_path=rates,expiry_before_cash=.false.)
        if (any([out%european%status,out%pre%status,out%post%status,out%american%status, &
            out%expiry_pre%status,out%expiry_post%status]/=qf_ok)) return
        out%status=qf_ok
    end function run_local_vol_cash_demo

    pure real(dp) function cash_demo_sigma(time,s,input) result(vol)
        real(dp), intent(in) :: time,s,input(:,:)
        real(dp) :: k,v1,v2,log_ratio,w
        if (time<=input(3,1)) then
            vol=.20_dp
        else if (time<input(4,1)) then
            k=log(s/input(1,1))-input(2,1)*time
            v1=.04_dp*time
            v2=.04_dp*input(3,1)+.36_dp*(time-input(3,1))
            log_ratio=-log(9._dp)+.5_dp*log(v1/v2)+.5_dp*((k+v1/2)**2/v1-(k+v2/2)**2/v2)
            if (log_ratio>0) then
                w=1/(1+exp(-log_ratio))
            else
                w=exp(log_ratio)/(1+exp(log_ratio))
            end if
            vol=sqrt(.04_dp+.32_dp*w)
        else
            vol=.22_dp
        end if
    end function cash_demo_sigma
end module qf_local_vol_cash_demo

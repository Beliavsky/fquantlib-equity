! Fitted local volatility with exercise in currency units. No cash dividend jumps.
module qf_essvi_exercise
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_discount, only: forward_path
    use qf_ssvi, only: essvi_fit_result,max_ssvi_expiries
    use qf_dupire, only: essvi_wing_local_vol,dupire_result,dupire_outside_domain
    use qf_exercise, only: make_exercise_schedule,exercise_schedule,exercise_event_grid
    use qf_fd, only: fd_result,local_vol_fd_price_with_context,fd_max_space,fd_max_time
    implicit none
    private
    integer, parameter :: nk=800,nt=120,max_rows=512
    type, public :: essvi_exercise_strip_result
        integer :: status=qf_invalid,wing_nodes=0,sampled_nodes=0
        real(dp) :: log_extent=0
        type(fd_result), allocatable :: european(:),bermudan(:),american(:)
    end type
    public :: essvi_exercise_strip
contains
    pure function essvi_exercise_strip(fit,times,k_lows,k_highs,expiry,side,spot,strike,r,q,exercise_times, &
        wing_limit,space_steps,time_steps,domain_sd) result(out)
        ! One shared coefficient table. The payoff rollbacks are independent.
        ! Rates and continuous yields are flat; the surface forward is spot*exp((r-q)*t).
        ! The first expiry uses the linear short-end rule. No default wing cap.
        type(essvi_fit_result), intent(in) :: fit
        real(dp), intent(in) :: times(:),k_lows(:),k_highs(:),spot,strike(:),r,q,exercise_times(:),wing_limit
        integer, intent(in) :: expiry,side(:),space_steps,time_steps
        real(dp), optional, intent(in) :: domain_sd
        type(essvi_exercise_strip_result) :: out
        type(exercise_schedule) :: exercise
        type(forward_path) :: rates
        real(dp), allocatable :: table(:,:),dummy_tau(:)
        real(dp) :: mesh,t,bound,cov,carry,span
        integer :: n,j,stat

        n=size(times)
        if (fit%status/=qf_ok) then
            out%status=fit%status
            return
        end if
        if (n<2 .or. n>max_ssvi_expiries .or. expiry<1 .or. expiry>n) return
        if (size(k_lows)/=n .or. size(k_highs)/=n .or. .not. allocated(fit%theta)) return
        if (size(fit%theta)/=n) return
        if (size(side)/=size(strike) .or. size(strike)<1 .or. size(strike)>max_rows) return
        if (any(side/=qf_call .and. side/=qf_put)) return
        if (.not. all(ieee_is_finite([times,fit%theta,spot,strike,r,q,wing_limit]))) return
        if (any(times<1.e-10_dp) .or. any(times>1.e6_dp)) return
        if (any(times(2:)-times(:n-1)<1.e-10_dp)) return
        if (min(spot,minval(strike))<1.e-100_dp .or. max(spot,maxval(strike))>1.e100_dp) return
        if (max(abs(r),abs(q))>1.e6_dp .or. wing_limit<=0 .or. wing_limit>5) return
        if (any(fit%theta<1.e-8_dp) .or. any(fit%theta>256)) return
        if (space_steps<16 .or. space_steps>fd_max_space .or. mod(space_steps,2)/=0) return
        if (time_steps<1 .or. time_steps>fd_max_time) return
        cov=8
        if (present(domain_sd)) cov=domain_sd
        if (.not. ieee_is_finite(cov)) return
        if (cov<4 .or. cov>16) return
        t=times(expiry)
        carry=r-q
        if (max(abs(r*t),abs(q*t),abs(carry*t))>100) return
        call make_exercise_schedule(exercise_times,exercise,stat)
        if (stat/=qf_ok) return
        call exercise_event_grid(exercise,t,dummy_tau,stat)
        if (stat/=qf_ok) return

        mesh=sqrt(fit%theta(expiry)/t)
        span=abs(carry-.5_dp*mesh**2)*t
        ! FD log spot is centered at today's spot. Its full excursion in
        ! moving-forward moneyness includes the additional forward shift.
        bound=max(.025_dp,maxval(abs(log(strike/spot)))+span+cov*sqrt(fit%theta(expiry)))+abs(carry*t)
        bound=bound*(1+128*epsilon(bound))
        out%log_extent=bound
        if (bound>wing_limit) then
            out%status=dupire_outside_domain
            return
        end if
        call build_table(fit,times,k_lows,k_highs,expiry,bound,wing_limit,spot,carry,table,out)
        if (out%status/=qf_ok) return

        rates%ends=times(:expiry)
        rates%rates=spread(r,1,expiry)
        allocate(out%european(size(side)),out%bermudan(size(side)),out%american(size(side)))
        ! Even the European and American rollbacks use the supplied time
        ! partition, but only the Bermudan interprets it as exercise dates.
        do j=1,size(side)
            out%european(j)=local_vol_fd_price_with_context(side(j),spot,strike(j),t,r,q,local_vol,table, &
                mesh,space_steps,time_steps,american=.false.,domain_sd=cov,rate_path=rates,exercise=exercise)
            out%bermudan(j)=local_vol_fd_price_with_context(side(j),spot,strike(j),t,r,q,local_vol,table, &
                mesh,space_steps,time_steps,domain_sd=cov,rate_path=rates,exercise=exercise)
            out%american(j)=local_vol_fd_price_with_context(side(j),spot,strike(j),t,r,q,local_vol,table, &
                mesh,space_steps,time_steps,american=.true.,domain_sd=cov,rate_path=rates,exercise=exercise)
            if (out%status==qf_ok .and. out%european(j)%status/=qf_ok) out%status=out%european(j)%status
            if (out%status==qf_ok .and. out%bermudan(j)%status/=qf_ok) out%status=out%bermudan(j)%status
            if (out%status==qf_ok .and. out%american(j)%status/=qf_ok) out%status=out%american(j)%status
        end do
    end function essvi_exercise_strip

    pure subroutine build_table(fit,times,lo,hi,expiry,bound,cap,spot,carry,table,out)
        type(essvi_fit_result), intent(in) :: fit
        real(dp), intent(in) :: times(:),lo(:),hi(:),bound,cap,spot,carry
        integer, intent(in) :: expiry
        real(dp), allocatable, intent(out) :: table(:,:)
        type(essvi_exercise_strip_result), intent(inout) :: out
        type(dupire_result) :: v
        integer :: b,i,j,side
        real(dp) :: start,finish,t,k
        logical :: wing

        allocate(table(0:nk,0:expiry*(nt+1)))
        table(:,0)=0
        table(0,0)=bound
        table(1,0)=log(spot)
        table(2,0)=carry
        table(3:expiry+2,0)=times(:expiry)
        start=0
        do b=1,expiry
            finish=times(b)
            do j=0,nt
                side=0
                t=start+(finish-start)*real(j,dp)/nt
                if (j==0) then
                    t=start
                    side=1
                else if (j==nt) then
                    t=finish
                    side=-1
                end if
                do i=0,nk
                    k=bound*(2*real(i,dp)/nk-1)
                    call essvi_wing_local_vol(fit,times,lo,hi,t,k,cap,v,wing,side,0._dp)
                    if (v%status/=qf_ok) then
                        out%status=v%status
                        return
                    end if
                    table(i,1+(b-1)*(nt+1)+j)=v%local_variance
                    out%sampled_nodes=out%sampled_nodes+1
                    if (wing) out%wing_nodes=out%wing_nodes+1
                end do
            end do
            start=finish
        end do
        out%status=qf_ok
    end subroutine build_table

    pure real(dp) function local_vol(t,spot,table) result(vol)
        real(dp), intent(in) :: t,spot,table(0:,0:)
        real(dp) :: k,bound,start,x,y,fx,fy
        integer :: i,j,b,n
        vol=ieee_value(0._dp,ieee_quiet_nan)
        k=(log(spot)-table(1,0))-table(2,0)*t
        bound=table(0,0)
        n=ubound(table,2)/(nt+1)
        if (abs(k)>bound .or. t<0 .or. t>table(n+2,0)) return
        b=1
        do while(b<n)
            if (t<table(b+2,0)) exit
            b=b+1
        end do
        start=0
        if (b>1) start=table(b+1,0)
        x=nk*(1+k/bound)/2
        y=nt*(t-start)/(table(b+2,0)-start)
        i=min(nk-1,int(x))
        j=min(nt-1,int(y))
        fx=x-i
        fy=y-j
        j=j+1+(b-1)*(nt+1)
        vol=sqrt((1-fy)*((1-fx)*table(i,j)+fx*table(i+1,j))+fy*((1-fx)*table(i,j+1)+fx*table(i+1,j+1)))
    end function local_vol
end module qf_essvi_exercise

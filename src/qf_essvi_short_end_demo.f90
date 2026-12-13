! Synthetic fitted-smile verification; not a market pricing adapter.
module qf_essvi_short_end_demo
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_put,qf_call
    use qf_ssvi, only: essvi_fit_result,ssvi_parameters,ssvi_price,fit_essvi_prices,evaluate_essvi,evaluate_ssvi
    use qf_dupire, only: dupire_result,essvi_local_vol
    use qf_fd, only: fd_result,local_vol_fd_price_with_context
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    private
    real(dp), parameter :: r=.08_dp,s=100._dp,times(2)=[.75_dp,1.125_dp], &
        lo(2)=-2.5_dp,hi(2)=2.5_dp, clocks(3)=[.8_dp,0._dp,-.8_dp]
    integer, parameter :: nk=800,nt=100,grids(2)=[240,720]
    type, public :: short_end_demo_result
        integer :: status=qf_invalid
        real(dp) :: fit_rms, max_error(2,3), european(3), bermudan(3)
    end type
    public :: short_end_demo
contains
    pure function short_end_demo() result(out)
        type(short_end_demo_result) :: out
        type(essvi_fit_result) :: fit
        type(ssvi_price) :: prices(13),ref
        type(fd_result) :: value
        type(exercise_schedule) :: exercise
        real(dp), parameter :: strikes(13)=[.56_dp,.65_dp,.75_dp,.82_dp,.88_dp,.94_dp,1._dp, &
            1.05_dp,1.12_dp,1.19_dp,1.28_dp,1.40_dp,1.60_dp]
        real(dp) :: k(26),c(26),atm(2),rho(2),market_strike,expected
        real(dp), allocatable :: table(:,:)
        integer :: i,j,a,m,stat,side,l

        atm=[.048_dp,.081_dp]
        rho=[-.55_dp,-.42_dp]
        do j=1,2
            i=13*(j-1)
            k(i+1:i+13)=log(strikes)
            prices=evaluate_ssvi(ssvi_parameters(rho(j),.53_dp,.29_dp),atm(j),log(strikes))
            if (any(prices%status/=qf_ok)) return
            c(i+1:i+13)=prices%normalized_call
        end do
        fit=fit_essvi_prices([13,13],k,c,[s,s])
        out%status=fit%status
        if (out%status/=qf_ok) return
        out%fit_rms=fit%rms
        out%max_error=0
        do a=1,3
            call make_table(fit,clocks(a),table,stat)
            out%status=stat
            if (stat/=qf_ok) return
            do j=1,2
                ! Both maturities have time grids aligned to the first smile knot.
                do m=1,3
                    i=2+3*m
                    market_strike=s*exp(r*times(j))*strikes(i)
                    ref=evaluate_essvi(fit,j,log(strikes(i)))
                    if (ref%status/=qf_ok) then
                        out%status=ref%status
                        return
                    end if
                    do side=qf_call,qf_put,-2
                        expected=s*merge(ref%normalized_call,ref%normalized_put,side==qf_call)
                        do l=1,2
                            value=local_vol_fd_price_with_context(side,s,market_strike,times(j),r,0._dp,volatility,table, &
                                .30_dp,grids(l),grids(l),american=.false.,concentrated=.true.,domain_sd=6._dp)
                            out%status=value%status
                            if (out%status/=qf_ok) return
                            out%max_error(l,a)=max(out%max_error(l,a),abs(value%price-expected))
                        end do
                    end do
                end do
            end do
        end do

        ! Independent witness: deterministic time-varying variance, identical
        ! expiry marginals, one optional exercise date at the midpoint.
        fit%theta=.09_dp*times
        fit%rho=0
        fit%eta=0
        call make_exercise_schedule([times(1)/2],exercise,stat)
        out%status=stat
        if (stat/=qf_ok) return
        do a=1,3
            call make_table(fit,clocks(a),table,stat)
            out%status=stat
            if (stat/=qf_ok) return
            value=local_vol_fd_price_with_context(qf_put,s,s,times(1),r,0._dp,volatility,table,.30_dp, &
                1200,1200,american=.false.,concentrated=.true.,domain_sd=6._dp)
            out%status=value%status
            if (out%status/=qf_ok) return
            out%european(a)=value%price
            value=local_vol_fd_price_with_context(qf_put,s,s,times(1),r,0._dp,volatility,table,.30_dp, &
                1200,1200,exercise=exercise,concentrated=.true.,domain_sd=6._dp)
            out%status=value%status
            if (out%status/=qf_ok) return
            out%bermudan(a)=value%price
        end do
    end function

    pure subroutine make_table(fit,clock,table,stat)
        type(essvi_fit_result), intent(in) :: fit
        real(dp), intent(in) :: clock
        real(dp), allocatable, intent(out) :: table(:,:)
        integer, intent(out) :: stat
        integer :: bucket,i,j,side
        real(dp) :: a,b,t,k
        type(dupire_result) :: node
        allocate(table(0:nk,0:2*nt+1))
        do bucket=0,1
            a=0
            b=times(1)
            side=-1
            if (bucket==1) then
                a=times(1)
                b=times(2)
                side=1
            end if
            do j=0,nt
                t=a+(b-a)*real(j,dp)/nt
                if (bucket==1 .and. j==nt) side=-1
                do i=0,nk
                    k=lo(1)+(hi(1)-lo(1))*real(i,dp)/nk
                    node=essvi_local_vol(fit,times,lo,hi,t,k,knot_side=side,short_end_clock=clock)
                    stat=node%status
                    if (stat/=qf_ok) return
                    ! Interpolate variance, not volatility. For the flat-smile
                    ! witness this exactly preserves the linear variance rate.
                    table(i,j+bucket*(nt+1))=node%local_variance
                end do
            end do
        end do
    end subroutine

    pure real(dp) function volatility(t,spot,table) result(vol)
        real(dp), intent(in) :: t,spot,table(0:,0:)
        real(dp) :: k,x,y,fx,fy
        integer :: i,j,offset
        vol=ieee_value(0._dp,ieee_quiet_nan)
        k=log(spot/s)-r*t
        if (k<lo(1) .or. k>hi(1) .or. t<0 .or. t>times(2)) return
        x=nk*(k-lo(1))/(hi(1)-lo(1))
        y=nt*t/times(1)
        offset=0
        if (t>=times(1)) then
            y=nt*(t-times(1))/(times(2)-times(1))
            offset=nt+1
        end if
        i=min(nk-1,int(x))
        j=min(nt-1,int(y))
        fx=x-i
        fy=y-j
        j=j+offset
        vol=sqrt((1-fy)*((1-fx)*table(i,j)+fx*table(i+1,j))+fy*((1-fx)*table(i,j+1)+fx*table(i+1,j+1)))
    end function
end module

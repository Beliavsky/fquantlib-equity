! Scheduled Bachelier futures exercise by positive Gaussian rollback.
module qf_futures_normal_exercise
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_expired
    use qf_dates, only: valid_day
    use qf_exercise, only: max_exercise_dates
    use qf_futures_market, only: futures_option_market, futures_premium_style, futures_option_terms
    use qf_futures_bachelier, only: normal_result, bachelier_futures_option
    use qf_bachelier, only: normal_price
    use qf_fd, only: fd_bad_grid
    implicit none
    private
    real(dp), parameter :: width = 12.0_dp
    integer, parameter :: max_half_grid = 4096, block_size = 24
    type, public :: normal_exercise_result
        real(dp) :: price, european_price, early_exercise_premium
        integer :: status
    end type normal_exercise_result
    public :: futures_option_market, futures_premium_style
    public :: bachelier_bermudan_option, bachelier_bermudan_strip
contains
    pure function bachelier_bermudan_option(market, side, strike, volatility, exercise_days, half_grid) result(out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side, exercise_days(:), half_grid
        real(dp), intent(in) :: strike, volatility
        type(normal_exercise_result) :: out, row(1)

        call bachelier_bermudan_strip(market,[side],[strike],[volatility],exercise_days,half_grid,row)
        out = row(1)
    end function bachelier_bermudan_option

    pure subroutine bachelier_bermudan_strip(market, side, strike, volatility, exercise_days, half_grid, out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side(:), exercise_days(:), half_grid
        real(dp), intent(in) :: strike(:), volatility(:)
        type(normal_exercise_result), intent(out) :: out(:)
        type(normal_result) :: eu, tail
        real(dp), allocatable :: values(:,:), padded(:), weights(:), payoff(:,:), grid(:)
        real(dp), allocatable :: total_sd(:), k(:)
        integer, allocatable :: pending(:)
        real(dp) :: nan, t, df, log_df, first_discount, intrinsic, h, tau, disc, vol_gap, slope
        integer :: n, days, status, m, i, j, begin, last, slot, row, event, next_day, nk, l

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = normal_exercise_result(nan,nan,nan,qf_invalid)
        if (size(out) /= size(side) .or. size(out) /= size(strike) .or. size(out) /= size(volatility)) return
        if (size(out) == 0 .or. market%margining /= futures_premium_style) return
        m = half_grid
        if (m < 32 .or. m > max_half_grid) return
        call futures_option_terms(market,t,df,status)
        if (status == qf_invalid) return
        n = 0
        days = market%option_expiry_day-market%valuation_day
        log_df = log(df)
        first_discount = 1.0_dp
        if (days >= 0) then
            if (size(exercise_days) > max_exercise_dates+1 .or. .not. all(valid_day(exercise_days))) return
            if (any(exercise_days<market%valuation_day) .or. any(exercise_days>market%option_expiry_day)) return
            do i=2,size(exercise_days)
                if (exercise_days(i)<=exercise_days(i-1)) return
            end do
            n=count(exercise_days<market%option_expiry_day)
            if (n>max_exercise_dates) return
            if (n>0) first_discount=exp(log_df*real(exercise_days(1)-market%valuation_day,dp)/days)
        end if
        allocate(total_sd(size(out)),k(size(out)),pending(size(out)),stat=status)
        if (status/=0) return
        l=0
        do i=1,size(out)
            eu=bachelier_futures_option(market,side(i),strike(i),volatility(i))
            if (eu%status==qf_invalid) cycle
            out(i)%status=eu%status
            if (days<0) cycle
            out(i)%european_price=eu%price
            if (n==0 .or. df>=1.0_dp) then
                out(i)=normal_exercise_result(eu%price,eu%price,0.0_dp,eu%status)
                cycle
            end if
            total_sd(i)=volatility(i)*sqrt(t)
            intrinsic=side(i)*(market%futures_price-strike(i))
            if (total_sd(i)<=0) then
                intrinsic=max(0.0_dp,intrinsic)
                out(i)=normal_exercise_result(first_discount*intrinsic,eu%price,(first_discount-df)*intrinsic,qf_ok)
                cycle
            end if
            out(i)%status=fd_bad_grid
            if (abs(intrinsic)>(width-2)*total_sd(i)) cycle
            k(i)=(strike(i)-market%futures_price)/total_sd(i)
            l=l+1
            pending(l)=i
        end do
        if (l==0) return

        h=width/m
        allocate(values(-m:m,min(block_size,l)),payoff(-m:m,min(block_size,l)),grid(-m:m), &
            padded(-2*m:2*m),weights(0:m),stat=status)
        if (status/=0) return
        grid=[(i*h,i=-m,m)]
        do begin=1,l,block_size
            last=min(l,begin+block_size-1)
            tau=real(market%option_expiry_day-exercise_days(n),dp)/days
            disc=exp(log_df*tau)
            do j=begin,last
                slot=j-begin+1
                row=pending(j)
                payoff(:,slot)=max(0.0_dp,side(row)*(grid-k(row)))
                do i=-m,m
                    tail=normal_price(side(row),grid(i),k(row),tau,disc,1.0_dp)
                    values(i,slot)=max(tail%price,payoff(i,slot))
                end do
            end do
            do event=n,1,-1
                next_day=market%valuation_day
                if (event>1) next_day=exercise_days(event-1)
                if (exercise_days(event)==next_day) cycle
                tau=real(exercise_days(event)-next_day,dp)/days
                vol_gap=sqrt(tau)
                disc=exp(log_df*tau)
                nk=ceiling(9*vol_gap/h)+1
                call gaussian_weights(h,vol_gap,weights(:nk))
                do j=begin,last
                    slot=j-begin+1
                    row=pending(j)
                    padded(-m:m)=values(:,slot)
                    slope=real(side(row),dp)
                    do i=1,nk
                        padded(-m-i)=values(-m,slot)-min(0.0_dp,slope)*h*i
                        padded(m+i)=values(m,slot)+max(0.0_dp,slope)*h*i
                    end do
                    if (event==1) then
                        values(0,slot)=disc*(weights(0)*padded(0)+sum(weights(1:nk)*(padded(1:nk)+padded(-1:-nk:-1))))
                    else
                        do i=-m,m
                            values(i,slot)=disc*(weights(0)*padded(i)+ &
                                sum(weights(1:nk)*(padded(i+1:i+nk)+padded(i-1:i-nk:-1))))
                        end do
                        values(:,slot)=max(values(:,slot),payoff(:,slot))
                    end if
                end do
            end do
            do j=begin,last
                slot=j-begin+1
                row=pending(j)
                out(row)%price=values(0,slot)*total_sd(row)
                out(row)%early_exercise_premium=out(row)%price-out(row)%european_price
                out(row)%status=qf_ok
            end do
        end do
    end subroutine bachelier_bermudan_strip

    ! Positive cell hat weights: centered differences of the exact normal
    ! expectation of a unit-slope call. Symmetry and normalization make the
    ! truncated kernel preserve constants and affine payoffs.
    pure subroutine gaussian_weights(h,s,weights)
        real(dp), intent(in) :: h,s
        real(dp), intent(out) :: weights(0:)
        type(normal_result) :: g
        real(dp) :: prev,curr,next
        integer :: j

        g=normal_price(qf_call,0.0_dp,0.0_dp,1.0_dp,1.0_dp,s)
        curr=g%price
        g=normal_price(qf_call,0.0_dp,h,1.0_dp,1.0_dp,s)
        weights(0)=max(0.0_dp,1.0_dp+2*(g%price-curr)/h)
        prev=curr
        curr=g%price
        do j=1,ubound(weights,1)
            g=normal_price(qf_call,0.0_dp,(j+1)*h,1.0_dp,1.0_dp,s)
            next=g%price
            weights(j)=max(0.0_dp,((next-curr)+(prev-curr))/h)
            prev=curr
            curr=next
        end do
        weights=weights/(weights(0)+2*sum(weights(1:)))
    end subroutine gaussian_weights
end module qf_futures_normal_exercise

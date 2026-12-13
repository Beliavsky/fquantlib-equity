module qf_fd_iv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_ok,qf_invalid,qf_outside_bounds,qf_at_lower,qf_at_upper, &
        qf_ill_conditioned,qf_no_convergence,qf_expired
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,fd_status_name
    use qf_discount, only: forward_path
    use qf_exercise, only: exercise_schedule
    use qf_variance_clock, only: variance_path,variance_years
    use qf_fd_schedule, only: max_discount_exponent
    use qf_payoff, only: payoff_at
    implicit none
    private
    integer, parameter, public :: fd_iv_unbracketed = 15, fd_iv_flat = 16, fd_iv_nonmonotone = 17
    integer, parameter, public :: fd_iv_below_zero = 63
    real(dp), parameter :: probes(*) = [1._dp/64,1._dp/32,1._dp/16,1._dp/8,1._dp/4, &
        .375_dp,.5_dp,.75_dp,1._dp]
    type, public :: fd_iv_result
        real(dp) :: vol,price_error,vega,vol_uncertainty,zero_vol_price,cap_price
        integer :: status,evaluations
    end type fd_iv_result
    ! One cache is local to one batch with an identical market and grid.
    ! The bound covers all probes plus three full root solves. If it fills,
    ! later misses are still priced normally.
    integer, parameter :: cache_capacity = 256
    type :: price_cache
        integer :: used = 0, reusable = 0
        logical :: enabled = .false.
        real(dp) :: vol(cache_capacity)
        type(fd_result) :: value(cache_capacity)
    end type price_cache
    public :: fd_implied_vol, fd_implied_vol_batch, fd_iv_status_name
contains
    pure elemental function fd_implied_vol(side,s,k,t,r,q,quote,space_steps,time_steps, &
        american,dividends,max_vol,quote_tol,domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock, &
            escrowed,exercise_before_cash) result(out)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,quote
        logical, intent(in), optional :: american,concentrated,escrowed,exercise_before_cash
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        real(dp), intent(in), optional :: max_vol,quote_tol,domain_sd
        type(fd_iv_result) :: out
        type(price_cache) :: cache

        call solve_iv(side,s,k,t,r,q,quote,space_steps,time_steps,american,dividends, &
            max_vol,quote_tol,domain_sd,out,cache,concentrated,rate_path,yield_path,exercise,variance_clock, &
            escrowed,exercise_before_cash)
    end function fd_implied_vol

    pure subroutine fd_implied_vol_batch(side,s,k,t,r,q,quotes,space_steps,time_steps,results, &
        american,dividends,max_vol,quote_tols,domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock, &
        escrowed,exercise_before_cash)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,quotes(:)
        type(fd_iv_result), intent(out) :: results(size(quotes))
        logical, intent(in), optional :: american,concentrated,escrowed,exercise_before_cash
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        real(dp), intent(in), optional :: max_vol,quote_tols(size(quotes)),domain_sd
        type(price_cache) :: cache
        integer :: j

        cache%enabled = .true.
        do j = 1,size(quotes)
            ! Preserve the exact pricing path within the first solve and only
            ! reuse prices already computed by earlier quotes in this batch.
            cache%reusable = cache%used
            if (present(quote_tols)) then
                call solve_iv(side,s,k,t,r,q,quotes(j),space_steps,time_steps,american,dividends, &
                    max_vol,quote_tols(j),domain_sd,results(j),cache,concentrated,rate_path,yield_path,exercise,variance_clock, &
                    escrowed,exercise_before_cash)
            else
                call solve_iv(side,s,k,t,r,q,quotes(j),space_steps,time_steps,american,dividends, &
                    max_vol,domain_sd=domain_sd,out=results(j),cache=cache,concentrated=concentrated, &
                    rate_path=rate_path,yield_path=yield_path,exercise=exercise,variance_clock=variance_clock,escrowed=escrowed, &
                    exercise_before_cash=exercise_before_cash)
            end if
        end do
    end subroutine fd_implied_vol_batch

    pure subroutine solve_iv(side,s,k,t,r,q,quote,space_steps,time_steps, &
        american,dividends,max_vol,quote_tol,domain_sd,out,cache,concentrated,rate_path,yield_path,exercise,variance_clock, &
        escrowed,exercise_before_cash)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,quote
        logical, intent(in), optional :: american,concentrated,escrowed,exercise_before_cash
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        real(dp), intent(in), optional :: max_vol,quote_tol,domain_sd
        type(fd_iv_result), intent(out) :: out
        type(price_cache), intent(inout) :: cache
        type(fd_result) :: price
        real(dp) :: nan,scale,cap,tol,solve_tol,monotone_tol,econ_low,econ_high, &
            v,p,previous_v,previous_p,lo,hi,plo,phi,h,fraction,left,right,price_l,price_r,vega,root_time
        logical :: early,found,decline,bermudan
        integer :: j

        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = fd_iv_result(nan,nan,nan,nan,nan,nan,qf_invalid,0)
        if (.not. ieee_is_finite(quote)) return
        if (present(quote_tol)) then
            if (.not. ieee_is_finite(quote_tol)) return
            if (quote_tol < 0 .or. quote_tol > 1.e250_dp) return
        end if
        if (present(max_vol)) then
            if (.not. ieee_is_finite(max_vol)) return
            if (max_vol <= 0 .or. max_vol > 1.e12_dp) return
        end if
        early = .true.
        if (present(american)) early = american
        bermudan=present(exercise) .and. .not. present(american)

        ! Zero vol validates the market and yields the deterministic endpoint.
        call get_price(side,s,k,t,r,q,0._dp,space_steps,time_steps,american,domain_sd,dividends,cache, &
                price,out%evaluations,concentrated,rate_path,yield_path,exercise,variance_clock,escrowed,exercise_before_cash)
        out%status = price%status
        if (price%status /= qf_ok) return
        out%zero_vol_price = price%price
        out%status = qf_outside_bounds
        scale = max(s,k)
        solve_tol = 1.e-11_dp*scale
        monotone_tol = 2.e-5_dp*scale
        tol = 1.e-8_dp*scale
        if (present(quote_tol)) tol = quote_tol
        tol = max(tol,solve_tol)
        if (t == 0) then
            if (abs(quote-price%price) <= solve_tol) out%status = qf_expired
            return
        end if

        ! Loose model-independent payoff bounds, valid with nonnegative
        ! cash reductions and even with negative rates or continuous yield.
        econ_low = 0
        if (early .and. .not. bermudan) econ_low = payoff_at(side,s,k)
        if (side == qf_call) then
            econ_high = s*exp(max_discount_exponent(t,q,yield_path,early))
        else
            econ_high = k*exp(max_discount_exponent(t,r,rate_path,early))
        end if
        if (quote < econ_low-solve_tol .or. quote > econ_high+solve_tol) return
        root_time=sqrt(t)
        if (present(variance_clock)) root_time=sqrt(variance_years(variance_clock))
        cap = min(2._dp,4/root_time)
        if (present(max_vol)) cap = max_vol
        if (cap*root_time > 32 .or. cap*root_time*probes(1) < 1.e-12_dp) then
            out%status = qf_invalid
            return
        end if

        ! Sample the entire requested span before rooting. The spot floor
        ! can make some cash-dividend puts nonmonotone; an arbitrary root
        ! is not an implied volatility for a nonmonotone price curve.
        previous_v = 0
        previous_p = out%zero_vol_price
        found = .false.
        decline = .false.
        do j = 1,size(probes)
            v = cap*probes(j)
            call get_price(side,s,k,t,r,q,v,space_steps,time_steps,american,domain_sd,dividends,cache, &
                price,out%evaluations,concentrated,rate_path,yield_path,exercise,variance_clock,escrowed,exercise_before_cash)
            if (price%status /= qf_ok) then
                out%status = price%status
                return
            end if
            p = price%price
            if (p < previous_p-monotone_tol) decline = .true.
            if (.not. found .and. p >= quote .and. previous_p <= quote) then
                lo = previous_v
                hi = v
                plo = previous_p
                phi = p
                found = .true.
            end if
            if (j == 1) price_l = p
            previous_v = v
            previous_p = p
        end do
        out%cap_price = previous_p
        if (decline) then
            out%status = fd_iv_nonmonotone
            return
        end if
        if (abs(quote-out%zero_vol_price) <= solve_tol) then
            out%status = fd_iv_flat
            if (price_l-out%zero_vol_price > solve_tol) then
                out%status = qf_at_lower
                out%vol = 0
                out%price_error = out%zero_vol_price-quote
            end if
            return
        end if
        if (abs(quote-econ_high) <= solve_tol .and. quote > out%cap_price+solve_tol) then
            out%status = qf_at_upper
            return
        end if
        if (.not. found) then
            out%status = fd_iv_unbracketed
            if (present(exercise) .or. present(variance_clock)) then
                if (quote<out%zero_vol_price-solve_tol) out%status=fd_iv_below_zero
            end if
            return
        end if

        ! Safeguarded bracketed secant. A narrow volatility bracket alone
        ! is not enough: the recovered volatility must reprice the quote.
        out%status = qf_no_convergence
        do j = 1,72
            if (abs(plo-quote) <= solve_tol) then
                v = lo
                p = plo
                exit
            end if
            if (abs(phi-quote) <= solve_tol) then
                v = hi
                p = phi
                exit
            end if
            if (hi-lo <= 8*epsilon(hi)*hi .or. phi <= plo) return
            fraction = (quote-plo)/(phi-plo)
            if (fraction < .1_dp .or. fraction > .9_dp) fraction = .5_dp
            v = lo+fraction*(hi-lo)
            call get_price(side,s,k,t,r,q,v,space_steps,time_steps,american,domain_sd,dividends,cache, &
                price,out%evaluations,concentrated,rate_path,yield_path,exercise,variance_clock,escrowed,exercise_before_cash)
            if (price%status /= qf_ok) then
                out%status = price%status
                return
            end if
            p = price%price
            if (p < plo-monotone_tol .or. p > phi+monotone_tol) then
                out%status = fd_iv_nonmonotone
                return
            end if
            if (abs(p-quote) <= solve_tol) exit
            if (p < quote) then
                lo = v
                plo = p
            else
                hi = v
                phi = p
            end if
        end do
        if (abs(p-quote) > solve_tol) return
        out%vol = v
        out%price_error = p-quote

        ! Same model, same resolution, small bracket-clamped vol bumps.
        h = min(max(1.e-4_dp,1.e-3_dp*v),cap/8)
        left = max(0._dp,v-h)
        right = min(cap,v+h)
        out%status = qf_ill_conditioned
        if (right <= left) return
        call get_price(side,s,k,t,r,q,left,space_steps,time_steps,american,domain_sd,dividends,cache, &
                price,out%evaluations,concentrated,rate_path,yield_path,exercise,variance_clock,escrowed,exercise_before_cash)
        if (price%status /= qf_ok) return
        price_l = price%price
        call get_price(side,s,k,t,r,q,right,space_steps,time_steps,american,domain_sd,dividends,cache, &
                price,out%evaluations,concentrated,rate_path,yield_path,exercise,variance_clock,escrowed,exercise_before_cash)
        if (price%status /= qf_ok) return
        price_r = price%price
        vega = (price_r-price_l)/(right-left)
        out%vega = vega
        if (vega <= tiny(vega) .or. vega < 1.e-100_dp*tol) return
        out%vol_uncertainty = tol/vega
        if (out%vol_uncertainty <= .01_dp) out%status = qf_ok
    end subroutine solve_iv

    pure subroutine get_price(side,s,k,t,r,q,vol,space_steps,time_steps,american,domain_sd,dividends,cache,value,count, &
        concentrated,rate_path,yield_path,exercise,variance_clock,escrowed,exercise_before_cash)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,vol
        logical, intent(in), optional :: american,concentrated,escrowed,exercise_before_cash
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        type(price_cache), intent(inout) :: cache
        type(fd_result), intent(out) :: value
        integer, intent(inout) :: count
        integer :: j

        do j = 1,cache%reusable
            if (vol /= cache%vol(j)) cycle
            value = cache%value(j)
            return
        end do
        value = finite_difference_price(side,s,k,t,r,q,vol,space_steps,time_steps,american,domain_sd, &
            dividends,concentrated,rate_path,yield_path,exercise,variance_clock,escrowed,exercise_before_cash)
        count = count+1
        if (.not. cache%enabled .or. cache%used >= cache_capacity) return
        cache%used = cache%used+1
        cache%vol(cache%used) = vol
        cache%value(cache%used) = value
    end subroutine get_price

    pure function fd_iv_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(fd_iv_unbracketed)
            name = 'unbracketed_volatility'
        case(fd_iv_flat)
            name = 'flat_at_zero_vol_price'
        case(fd_iv_below_zero)
            name = 'below_zero_vol_price'
        case(fd_iv_nonmonotone)
            name = 'nonmonotone_price'
        case default
            name = fd_status_name(status)
        end select
    end function fd_iv_status_name
end module qf_fd_iv

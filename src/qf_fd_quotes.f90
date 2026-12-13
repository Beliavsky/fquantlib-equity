module qf_fd_quotes
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_at_lower,qf_ill_conditioned
    use qf_fd, only: cash_dividends
    use qf_fd_iv, only: fd_iv_result,fd_implied_vol_batch
    use qf_exercise, only: exercise_schedule
    use qf_variance_clock, only: variance_path
    use qf_discount, only: forward_path
    implicit none
    private
    integer, parameter, public :: bid_ask_ok = 0, bid_ask_partial = 1, bid_ask_unavailable = 2, &
        bid_ask_trial = 3, bid_ask_reversed = 4, bid_ask_invalid = 5
    type, public :: fd_bid_ask_result
        type(fd_iv_result) :: bid,ask
        real(dp) :: width
        integer :: status,evaluations
    end type fd_bid_ask_result
    public :: fd_bid_ask_iv, fd_quote_iv_triplet, bid_ask_status_name
contains
    pure elemental function fd_bid_ask_iv(side,s,k,t,r,q,bid,ask,space_steps,time_steps, &
        american,dividends,max_vol,quote_tol,domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock, &
        escrowed,exercise_before_cash) result(out)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,bid,ask
        logical, intent(in), optional :: american,concentrated,escrowed,exercise_before_cash
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        real(dp), intent(in), optional :: max_vol,quote_tol,domain_sd
        type(fd_bid_ask_result) :: out
        type(fd_iv_result) :: fits(2)
        integer :: n
        real(dp) :: quotes(2),tols(2)

        out = invalid_band()
        if (.not. valid_book(bid,ask)) return
        n = 2
        quotes = [bid,ask]
        if (bid == ask) n = 1
        if (present(quote_tol)) then
            tols = quote_tol
            call fd_implied_vol_batch(side,s,k,t,r,q,quotes(:n),space_steps,time_steps, &
                fits(:n),american,dividends,max_vol,tols(:n),domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock, &
                escrowed,exercise_before_cash)
        else
            call fd_implied_vol_batch(side,s,k,t,r,q,quotes(:n),space_steps,time_steps, &
                fits(:n),american,dividends,max_vol,domain_sd=domain_sd,concentrated=concentrated, &
                    rate_path=rate_path,yield_path=yield_path,exercise=exercise,variance_clock=variance_clock, &
                    escrowed=escrowed,exercise_before_cash=exercise_before_cash)
        end if
        call complete_band(fits(:n),out)
    end function fd_bid_ask_iv

    pure elemental subroutine fd_quote_iv_triplet(side,s,k,t,r,q,bid,ask,space_steps,time_steps, &
        midpoint,band,american,dividends,max_vol,domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,bid,ask
        type(fd_iv_result), intent(out) :: midpoint
        type(fd_bid_ask_result), intent(out) :: band
        logical, intent(in), optional :: american,concentrated
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        real(dp), intent(in), optional :: max_vol,domain_sd
        type(fd_iv_result) :: fits(3)
        real(dp) :: half,endpoint_tol,quotes(3),tols(3)
        integer :: n

        band = invalid_band()
        midpoint = band%bid
        if (.not. valid_book(bid,ask)) return
        half = (ask-bid)/2
        endpoint_tol = 0
        if (ieee_is_finite(s) .and. ieee_is_finite(k)) then
            endpoint_tol = 1.e-8_dp*max(0._dp,min(1.e100_dp,max(s,k)))
        end if
        quotes = [bid+half,bid,ask]
        tols = [half,endpoint_tol,endpoint_tol]
        n = 3
        if (bid == ask) n = 2
        call fd_implied_vol_batch(side,s,k,t,r,q,quotes(:n),space_steps,time_steps, &
            fits(:n),american,dividends,max_vol,tols(:n),domain_sd,concentrated,rate_path,yield_path,exercise,variance_clock)
        midpoint = fits(1)
        call complete_band(fits(2:n),band)
    end subroutine fd_quote_iv_triplet

    pure elemental logical function valid_book(bid,ask)
        real(dp), intent(in) :: bid,ask
        valid_book = .false.
        if (.not. ieee_is_finite(bid) .or. .not. ieee_is_finite(ask)) return
        valid_book = bid >= 0 .and. ask >= bid
    end function valid_book

    pure function invalid_band() result(out)
        type(fd_bid_ask_result) :: out
        real(dp) :: nan

        nan = ieee_value(0._dp,ieee_quiet_nan)
        out%bid = fd_iv_result(nan,nan,nan,nan,nan,nan,qf_invalid,0)
        out%ask = out%bid
        out%width = nan
        out%status = bid_ask_invalid
        out%evaluations = 0
    end function invalid_band

    pure subroutine complete_band(fits,out)
        type(fd_iv_result), intent(in) :: fits(:) ! one for locked quotes, otherwise two
        type(fd_bid_ask_result), intent(inout) :: out
        logical :: have_bid,have_ask

        out%bid = fits(1)
        out%ask = fits(size(fits))
        out%evaluations = sum(fits%evaluations)
        have_bid = usable(out%bid)
        have_ask = usable(out%ask)
        out%status = bid_ask_unavailable
        if (have_bid .neqv. have_ask) out%status = bid_ask_partial
        if (.not. (have_bid .and. have_ask)) return
        ! Never repair an inconsistent price-to-vol mapping by sorting it.
        out%status = bid_ask_reversed
        if (out%ask%vol < out%bid%vol) return
        out%status = bid_ask_trial
        if (out%bid%status == qf_ill_conditioned .or. out%ask%status == qf_ill_conditioned) return
        out%status = bid_ask_ok
        out%width = out%ask%vol-out%bid%vol
    end subroutine complete_band

    pure elemental logical function usable(fit)
        type(fd_iv_result), intent(in) :: fit
        usable = ieee_is_finite(fit%vol) .and. &
            (fit%status == qf_ok .or. fit%status == qf_at_lower .or. fit%status == qf_ill_conditioned)
    end function usable

    pure function bid_ask_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(bid_ask_ok)
            name = 'ok'
        case(bid_ask_partial)
            name = 'one_iv_available'
        case(bid_ask_unavailable)
            name = 'both_ivs_unavailable'
        case(bid_ask_trial)
            name = 'ill_conditioned_band'
        case(bid_ask_reversed)
            name = 'reversed_ivs'
        case(bid_ask_invalid)
            name = 'bad_quote'
        case default
            name = 'unknown_band_status'
        end select
    end function bid_ask_status_name
end module qf_fd_quotes

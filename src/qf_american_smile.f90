! American bid/ask -> cash-dividend European prices -> common-forward Black IV.
module qf_american_smile
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_is_finite,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_at_lower,qf_call,qf_put,iv_result,bsm_implied_vol
    use qf_fd, only: fd_result,finite_difference_price,cash_dividends
    use qf_fd_quotes, only: fd_bid_ask_iv,fd_bid_ask_result,bid_ask_ok,bid_ask_invalid
    use qf_exercise, only: exercise_schedule
    use qf_surface, only: smile_slice,make_smile,axis_log_moneyness
    implicit none
    private
    integer, parameter, public :: smile_overlap=0,smile_disjoint=1,smile_one_side=2,smile_no_band=3
    integer, parameter, public :: quote_no_input=-1,quote_not_converted=-2,quote_reversed=-3
    type, public :: european_quote_band
        real(dp) :: model_iv(2),european(2),black_iv(2)
        integer :: american_status(2),european_status(2),black_status(2),book_status,status
    end type
    type, public :: american_smile_node
        type(european_quote_band) :: call,put
        real(dp) :: lower,upper,vol,gap,parity_low,parity_high
        integer :: status
    end type
    public :: convert_american_band,american_smile_pair,build_american_smile,smile_pair_status_name
contains
    pure elemental function convert_american_band(side,s,k,t,r,q,forward,bid,ask,nx,nt, &
                                                   dividends,escrowed,exercise,exercise_before_cash) result(out)
        integer, intent(in) :: side,nx,nt
        real(dp), intent(in) :: s,k,t,r,q,forward,bid,ask
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: escrowed,exercise_before_cash
        type(exercise_schedule), intent(in), optional :: exercise
        type(european_quote_band) :: out
        type(fd_bid_ask_result) :: roots
        type(fd_result) :: price
        type(iv_result) :: iv
        real(dp) :: vols(2),nan,prepaid
        integer :: j
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=european_quote_band([nan,nan],[nan,nan],[nan,nan],[quote_no_input,quote_no_input], &
            [quote_not_converted,quote_not_converted],[quote_not_converted,quote_not_converted],quote_no_input,quote_no_input)
        ! A missing side is encoded by two negative sentinels, never by a zero bid.
        if (bid==-1._dp.and.ask==-1._dp) return
        out%book_status=bid_ask_invalid
        out%status=qf_invalid
        out%american_status=qf_invalid
        if (.not.all(ieee_is_finite([forward,t,r]))) return
        if (forward<1.e-80_dp.or.forward>1.e80_dp.or.t<=0) return
        if (.not.ieee_is_finite(r*t)) return
        if (abs(r*t)>100) return
        prepaid=forward*exp(-r*t)
        roots=fd_bid_ask_iv(side,s,k,t,r,q,bid,ask,nx,nt,dividends=dividends,concentrated=.true., &
            american=.not.present(exercise),escrowed=escrowed,exercise=exercise,exercise_before_cash=exercise_before_cash)
        out%book_status=roots%status
        out%american_status=[roots%bid%status,roots%ask%status]
        out%status=quote_not_converted
        vols=[roots%bid%vol,roots%ask%vol]
        out%model_iv=vols
        do j=1,2
            if (.not.reliable(out%american_status(j))) cycle
            price=finite_difference_price(side,s,k,t,r,q,vols(j),nx,nt,american=.false., &
                                           dividends=dividends,concentrated=.true.,escrowed=escrowed)
            out%european_status(j)=price%status
            if (price%status/=qf_ok) cycle
            out%european(j)=price%price
            iv=bsm_implied_vol(side,prepaid,k,t,r,0._dp,price%price)
            out%black_status(j)=iv%status
            if (reliable(iv%status)) out%black_iv(j)=iv%vol
        end do
        if (roots%status/=bid_ask_ok.or..not.all(reliable(out%black_status))) return
        if (out%black_iv(1)>out%black_iv(2).or.out%european(1)>out%european(2)) then
            out%status=quote_reversed
            return
        end if
        out%status=qf_ok
    end function

    pure elemental logical function reliable(status)
        integer, intent(in) :: status
        reliable=status==qf_ok.or.status==qf_at_lower
    end function

    pure elemental function american_smile_pair(call_band,put_band,strike,discount) result(out)
        type(european_quote_band), intent(in) :: call_band,put_band
        real(dp), intent(in), optional :: strike,discount
        type(american_smile_node) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=american_smile_node(call_band,put_band,nan,nan,nan,nan,nan,nan,smile_no_band)
        ! Report parity constraints in price units even if the supplied
        ! Black reference forward makes one of the Black roots unavailable.
        if (present(strike).and.present(discount)) then
            if (ieee_is_finite(strike).and.ieee_is_finite(discount)) then
                if (strike>0.and.discount>1.e-100_dp.and.call_band%book_status==bid_ask_ok.and. &
                    put_band%book_status==bid_ask_ok.and.all(call_band%european_status==qf_ok).and. &
                    all(put_band%european_status==qf_ok)) then
                    if (call_band%european(1)<=call_band%european(2).and.put_band%european(1)<=put_band%european(2)) then
                        out%parity_low=strike+(call_band%european(1)-put_band%european(2))/discount
                        out%parity_high=strike+(call_band%european(2)-put_band%european(1))/discount
                    end if
                end if
            end if
        end if
        if (call_band%status==qf_ok.and.put_band%status==qf_ok) then
            out%lower=max(call_band%black_iv(1),put_band%black_iv(1))
            out%upper=min(call_band%black_iv(2),put_band%black_iv(2))
            out%gap=out%lower-out%upper
            if (out%gap>0) then
                out%status=smile_disjoint
                out%lower=nan
                out%upper=nan
                return
            end if
            out%status=smile_overlap
        else if (call_band%status==qf_ok) then
            out%lower=call_band%black_iv(1)
            out%upper=call_band%black_iv(2)
            out%status=smile_one_side
        else if (put_band%status==qf_ok) then
            out%lower=put_band%black_iv(1)
            out%upper=put_band%black_iv(2)
            out%status=smile_one_side
        else
            return
        end if
        out%vol=out%lower+(out%upper-out%lower)/2
    end function

    ! Default: only agreed call+put nodes. Excluding disjoint or unavailable
    ! nodes is not a repair; any resulting interpolation is only exploratory.
    pure subroutine build_american_smile(t,forward,strikes,nodes,smile,status,include_single)
        real(dp), intent(in) :: t,forward,strikes(:)
        type(american_smile_node), intent(in) :: nodes(:)
        type(smile_slice), intent(out) :: smile
        integer, intent(out) :: status
        logical, intent(in), optional :: include_single
        logical :: mask(size(nodes)),single
        real(dp), allocatable :: x(:)
        status=qf_invalid
        if (size(strikes)/=size(nodes)) return
        if (.not.ieee_is_finite(forward).or..not.all(ieee_is_finite(strikes))) return
        if (forward<=0.or.any(strikes<=0)) return
        if (any(strikes(2:)<=strikes(:size(strikes)-1))) return
        single=.false.
        if (present(include_single)) single=include_single
        mask=nodes%status==smile_overlap.or.(single.and.nodes%status==smile_one_side)
        x=log(pack(strikes,mask))-log(forward)
        call make_smile(t,x,pack(nodes%vol,mask),axis_log_moneyness,smile,status)
    end subroutine

    pure function smile_pair_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(smile_overlap)
            name='overlap'
        case(smile_disjoint)
            name='disjoint'
        case(smile_one_side)
            name='one_side'
        case default
            name='no_band'
        end select
    end function
end module

! ICE BRM conventions. Published exchange dates are inputs, not guessed.
module qf_brent_spread
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_dates, only: valid_day,iso_day,actual_365_fixed
    implicit none
    private
    integer, parameter, public :: brm_barrels=1000
    type, public :: brm_market
        real(dp) :: spread,t,premium_df,payment_df,quote_df
        integer :: status
    end type
    public :: brm_market_from_dates
contains
    pure elemental function brm_market_from_dates(asof,fixing,premium,payment,near_month,next_month, &
            near_price,next_price,rate) result(m)
        integer, intent(in) :: asof,fixing,premium,payment
        character(*), intent(in) :: near_month,next_month
        real(dp), intent(in) :: near_price,next_price,rate
        type(brm_market) :: m
        real(dp) :: nan
        integer :: a,b
        nan=ieee_value(0._dp,ieee_quiet_nan)
        m=brm_market(nan,nan,nan,nan,nan,qf_invalid)
        if (.not. all(valid_day([asof,fixing,premium,payment]))) return
        if (fixing<asof .or. premium<asof .or. payment<max(fixing,premium)) return
        a=month_id(near_month)
        b=month_id(next_month)
        if (a<1 .or. b/=a+1) return
        if (fixing>=iso_day(trim(near_month)//'-01')) return
        if (.not. all(ieee_is_finite([near_price,next_price,rate]))) return
        if (max(abs(near_price),abs(next_price))>1.e59_dp .or. abs(rate)>1) return
        if (actual_365_fixed(asof,payment)>30) return
        m%spread=near_price-next_price
        m%t=actual_365_fixed(asof,fixing)
        m%premium_df=exp(-rate*actual_365_fixed(asof,premium))
        m%payment_df=exp(-rate*actual_365_fixed(asof,payment))
        m%quote_df=m%payment_df/m%premium_df
        m%status=qf_ok
    end function

    pure elemental integer function month_id(text) result(i)
        character(*), intent(in) :: text
        integer :: y,m,ios
        i=0
        if (len_trim(text)/=7) return
        if (iso_day(trim(text)//'-01')==0) return
        read(text(:4),'(i4)',iostat=ios) y
        if (ios/=0) return
        read(text(6:7),'(i2)',iostat=ios) m
        if (ios/=0) return
        i=12*y+m
    end function
end module

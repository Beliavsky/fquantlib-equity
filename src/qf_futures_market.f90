! Shared dated inputs and settlement conventions for European futures options.
module qf_futures_market
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_expired
    use qf_dates, only: valid_day, actual_365_fixed
    implicit none
    private
    integer, parameter, public :: futures_premium_style = 1, futures_daily_margin = 2
    type, public :: futures_option_market
        integer :: valuation_day, option_expiry_day, futures_maturity_day, margining
        real(dp) :: futures_price, expiry_discount
    end type futures_option_market
    public :: futures_option_terms
contains
    ! A negative tenor means the fixing is already in the past.
    pure elemental subroutine futures_option_terms(market, maturity, discount, status)
        type(futures_option_market), intent(in) :: market
        real(dp), intent(out) :: maturity, discount
        integer, intent(out) :: status

        maturity = 0.0_dp
        discount = 0.0_dp
        status = qf_invalid
        if (.not. valid_day(market%valuation_day) .or. .not. valid_day(market%option_expiry_day) .or. &
            .not. valid_day(market%futures_maturity_day)) return
        if (market%option_expiry_day > market%futures_maturity_day) return
        if (.not. all(ieee_is_finite([market%futures_price, market%expiry_discount]))) return
        discount = market%expiry_discount
        if (discount < 1.0e-75_dp .or. discount > 1.0e75_dp) return
        select case (market%margining)
        case (futures_premium_style)
            ! Discounted value in futures price units.
        case (futures_daily_margin)
            ! Idealized variation-margin settlement quote, not upfront PV.
            discount = 1.0_dp
        case default
            return
        end select
        maturity = actual_365_fixed(market%valuation_day, market%option_expiry_day)
        if (maturity == 0) discount = 1.0_dp
        status = qf_ok
        if (maturity <= 0) status = qf_expired
    end subroutine futures_option_terms
end module qf_futures_market

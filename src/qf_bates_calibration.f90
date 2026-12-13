module qf_bates_calibration
    use qf_heston_calibration, only: heston_price_slice,bates_fit_result,fit_bates_prices
    implicit none
    private
    public :: heston_price_slice,bates_fit_result,fit_bates_prices
end module qf_bates_calibration

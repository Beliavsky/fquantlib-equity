module qf_bates_lsm
    use qf_heston, only: bates_jumps,heston_parameters
    use qf_heston_lsm, only: heston_lsm_result,bates_bermudan_mc,bates_bermudan_mc_strip
    use qf_heston_lsm, only: sv_mc_position,bates_bermudan_mc_position
    use qf_bates_det_jump, only: bates_jump_intensity,bates_interval_intensity
    use qf_cash, only: cash_dividends,make_cash_dividends
    implicit none
    private
    public :: bates_jumps,heston_parameters,heston_lsm_result,bates_bermudan_mc,bates_bermudan_mc_strip
    public :: sv_mc_position,bates_bermudan_mc_position
    public :: bates_jump_intensity,bates_interval_intensity
    public :: cash_dividends,make_cash_dividends
end module qf_bates_lsm

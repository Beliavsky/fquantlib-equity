module qf_bates_mc
    use qf_heston, only: bates_jumps,heston_parameters
    use qf_heston_mc, only: bates_european_mc,heston_mc_result
    use qf_bates_mc_jumps, only: bates_log_jump
    implicit none
    private
    public :: bates_jumps,heston_parameters,bates_european_mc,heston_mc_result,bates_log_jump
end module qf_bates_mc

module qf_bates
    use qf_heston, only: bates_jumps,bates_price,bates_price_strip,heston_parameters,heston_result
    use qf_heston, only: bates_double_exp_jumps,bates_double_exp_price,bates_double_exp_price_strip
    use qf_bates_det_jump, only: bates_jump_intensity,bates_mean_intensity,bates_cumulative_intensity,bates_interval_intensity, &
        bates_det_jump_price,bates_det_jump_price_strip,bates_double_exp_det_jump_price,bates_double_exp_det_jump_price_strip
    implicit none
    private
    public :: bates_jumps,bates_price,bates_price_strip,heston_parameters,heston_result
    public :: bates_double_exp_jumps,bates_double_exp_price,bates_double_exp_price_strip
    public :: bates_jump_intensity,bates_mean_intensity,bates_cumulative_intensity,bates_interval_intensity
    public :: bates_det_jump_price,bates_det_jump_price_strip,bates_double_exp_det_jump_price,bates_double_exp_det_jump_price_strip
end module qf_bates

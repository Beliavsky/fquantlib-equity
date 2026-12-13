program test_chain_qdfp
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_ill_conditioned
    use qf_fd_iv, only: fd_iv_result,fd_iv_flat
    use qf_fd_quotes, only: fd_bid_ask_result,bid_ask_partial,bid_ask_ok,bid_ask_invalid
    use qf_qdfp_iv, only: qdfp_iv_result
    use qf_chain_qdfp, only: chain_qdfp_quotes
    use qf_tree, only: tree_result,binomial_price
    implicit none
    type(fd_iv_result) :: mid
    type(fd_bid_ask_result) :: band
    type(qdfp_iv_result) :: box(3)
    type(tree_result) :: tree
    character(20) :: info
    call chain_qdfp_quotes(qf_call,100._dp,100._dp,.25_dp,0._dp,0._dp,3.7885269663_dp,4.1869704664_dp, &
        .true.,mid,band,box,info)
    if (mid%status/=qf_ok.or.band%status/=bid_ask_ok.or.info/='separated') error stop 'analytic book'
    if (box(2)%vol_lo>.19_dp.or.box(2)%vol_hi<.19_dp.or.box(3)%vol_lo>.21_dp.or.box(3)%vol_hi<.21_dp) &
        error stop 'analytic bid/ask brackets'
    if (abs(mid%price_error)>1.e-3_dp.or.mid%vega<=0.or.mid%evaluations<2) error stop 'actual price diagnostic'
    call chain_qdfp_quotes(qf_call,105._dp,100._dp,.25_dp,0._dp,0._dp,5._dp,7.0640191379_dp, &
        .true.,mid,band,box,info)
    if (band%bid%status/=fd_iv_flat.or..not.ieee_is_nan(band%bid%vol).or.band%status/=bid_ask_partial) &
        error stop 'do not fill intrinsic bid'
    if (band%ask%status/=qf_ok.or.abs(band%ask%vol-.2_dp)>.00025_dp) error stop 'isolated ask remains usable'
    call chain_qdfp_quotes(qf_call,100._dp,100._dp,.25_dp,0._dp,0._dp,3.9877611677_dp,3.9877611677_dp, &
        .true.,mid,band,box,info)
    if (info/='locked'.or.band%evaluations/=0.or.band%width/=0) error stop 'locked book avoids duplicate work'
    tree=binomial_price(qf_put,100._dp,110._dp,.77_dp,.06_dp,0._dp,.20_dp,8192,.true.)
    if (tree%status/=qf_ok.or.abs(tree%price-11.30117_dp)>.0002_dp) error stop 'independent tree price'
    call chain_qdfp_quotes(qf_put,100._dp,110._dp,.77_dp,.06_dp,0._dp,tree%price-.01_dp,tree%price+.01_dp, &
        .true.,mid,band,box,info)
    if (mid%status/=qf_ok.or.band%status/=bid_ask_ok.or.abs(mid%vol-.2_dp)>.00025_dp) error stop 'American tree IV'
    call chain_qdfp_quotes(qf_put,57.38184876659490_dp,100._dp,1._dp,.07_dp,.10_dp,42.618151939014957_dp, &
        42.618151939014957_dp,.true.,mid,band,box,info)
    if (mid%status/=qf_ill_conditioned.or..not.ieee_is_nan(mid%vol)) error stop 'unresolved numerical floor'
    call chain_qdfp_quotes(qf_call,100._dp,100._dp,.25_dp,0._dp,0._dp,5._dp,4._dp,.true.,mid,band,box,info)
    if (band%status/=bid_ask_invalid.or.mid%evaluations/=0) error stop 'crossed book rejected'
    print '(a)', 'QdFp chain: analytic, independent CRR American, locked, intrinsic, and crossed books passed.'
end program

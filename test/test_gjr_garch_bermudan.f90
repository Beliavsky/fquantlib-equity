program test_gjr_garch_bermudan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_gjr_garch, only: gjr_garch_parameters
    use qf_gjr_garch_mc, only: gjr_garch_bermudan_result,gjr_garch_mc_result,gjr_garch_bermudan_strip,gjr_garch_mc_strip
    implicit none
    type(gjr_garch_parameters) :: p
    type(gjr_garch_bermudan_result) :: b(3),r(3)
    type(gjr_garch_mc_result) :: e(3)
    integer, parameter :: side(3)=[qf_call,qf_put,qf_put], pairs=8192
    integer(int64), parameter :: seed=213_int64
    real(dp), parameter :: k(3)=[95._dp,102._dp,113._dp],df=.985_dp,qdf=.97_dp

    p=gjr_garch_parameters(.00036_dp,9.e-6_dp,.08_dp,.8_dp,.12_dp,-.15_dp)
    e=gjr_garch_mc_strip(side,100._dp,k,df,qdf,9,p,pairs,seed)
    b=gjr_garch_bermudan_strip(side,100._dp,k,df,qdf,9,9,p,pairs,seed)
    if (any(b%status/=qf_ok).or.any(e%status/=qf_ok)) error stop 'expiry-only status'
    if (any(abs(b%price-e%price)>1.e-13_dp).or.any(b%premium/=0)) error stop 'expiry-only delegation'
    b=gjr_garch_bermudan_strip(side,100._dp,k,df,qdf,9,8,p,pairs,seed)
    if (any(b%status/=qf_ok).or.any(b%training_pairs/=0)) error stop 'known continuation'
    if (any(b%premium<0)) error stop 'known continuation must not lower the price'
    if (any(abs(b%european-e%price)>1.e-12_dp)) error stop 'European baseline shares shocks'
    b=gjr_garch_bermudan_strip(side,100._dp,k,df,qdf,9,4,p,pairs,seed,4096)
    if (any(b%status/=qf_ok).or.any(b%training_pairs/=4096).or.any(b%fit_rank/=6)) error stop 'fitted continuation'
    if (any(abs(b%european-e%price)>1.e-12_dp)) error stop 'learned policy changed European baseline'
    if (any(abs(b%price-b%european-b%premium)>1.e-12_dp)) error stop 'paired premium'
    r=gjr_garch_bermudan_strip(side(3:1:-1),100._dp,k(3:1:-1),df,qdf,9,4,p,pairs,seed,4096)
    if (any(abs(b%price-r(3:1:-1)%price)>1.e-12_dp)) error stop 'strike order'
    b=gjr_garch_bermudan_strip(side,100._dp,k,df,1._dp,9,4,p,pairs,seed,4096)
    if (b(1)%early_exercise_fraction/=0.or.b(1)%premium/=0) error stop 'no-yield call exercise'
    b=gjr_garch_bermudan_strip(side,100._dp,k,df,1._dp,9,0,p,pairs,seed)
    if (any(b%status/=qf_invalid)) error stop 'exercise today unsupported'
    p%alpha=0
    p%gamma=0
    b=gjr_garch_bermudan_strip(side,100._dp,k,df,qdf,9,4,p,pairs,seed,4096)
    if (any(b%status/=qf_ok).or.any(b%training_pairs/=0).or.any(b%premium<0)) error stop 'deterministic variance'
end program test_gjr_garch_bermudan

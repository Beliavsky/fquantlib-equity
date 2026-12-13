program american_tree
    use qf_equity, only: dp, qf_call, qf_put, qf_ok
    use qf_tree
    implicit none
    type(tree_refinement) :: put
    type(tree_result) :: american_call, european_call
    real(dp), parameter :: s=100._dp, k=105._dp, t=1._dp, r=.05_dp, q=0._dp, vol=.24_dp

    put = refine_binomial(qf_put,s,k,t,r,q,vol,256)
    american_call = binomial_price(qf_call,s,k,t,r,q,vol,512)
    european_call = binomial_price(qf_call,s,k,t,r,q,vol,512,american=.false.)
    if (any([put%coarse%status,put%fine%status,american_call%status,european_call%status] /= qf_ok)) &
        error stop 'could not price demo contracts'
    print '(a,f10.6)', 'American put, 256 steps: ',put%coarse%price
    print '(a,f10.6)', 'American put, 512 steps: ',put%fine%price
    print '(a,f10.6)', 'Change on doubling steps: ',put%abs_change
    print '(a,f10.6)', 'American call, 512 steps: ',american_call%price
    print '(a,f10.6)', 'European call, 512 steps: ',european_call%price
end program american_tree

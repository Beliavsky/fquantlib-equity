program american_fd
    use qf_equity, only: dp, qf_put, qf_ok
    use qf_fd, only: fd_result, finite_difference_price
    use qf_tree, only: tree_result, binomial_price
    implicit none
    type(fd_result) :: coarse, fine
    type(tree_result) :: tree
    real(dp), parameter :: s=100._dp, k=105._dp, t=1._dp, r=.05_dp, q=.015_dp, vol=.24_dp

    coarse = finite_difference_price(qf_put,s,k,t,r,q,vol,300,400)
    fine = finite_difference_price(qf_put,s,k,t,r,q,vol,600,800)
    tree = binomial_price(qf_put,s,k,t,r,q,vol,4096)
    if (any([coarse%status,fine%status,tree%status] /= qf_ok)) error stop 'could not price demo'
    print '(a,f10.6)', 'American put, coarse finite differences: ',coarse%price
    print '(a,f10.6)', 'American put, fine finite differences:   ',fine%price
    print '(a,f10.6)', 'American put, 4096-step tree:           ',tree%price
    print '(a,f10.6)', 'Finite-difference delta:                ',fine%delta
    print '(a,f10.6)', 'Finite-difference gamma:                ',fine%gamma
end program american_fd

program tree_prices
    use qf_equity, only: dp
    use qf_tree, only: tree_result,binomial_price,tree_leisen_reimer,tree_joshi4,tree_max_steps
    implicit none
    integer :: n,i,status,side,method,early,steps,used
    real(dp) :: s,k,t,r,q,v
    type(tree_result) :: out
    read(*,*,iostat=status) n
    if (status/=0) error stop 'Expected case count'
    if (n<1.or.n>1000000) error stop 'Invalid case count'
    print '(a)','case,price,steps,status,exercise_now'
    do i=1,n
        read(*,*,iostat=status) side,method,early,steps,s,k,t,r,q,v
        if (status/=0) error stop 'Expected SIDE SCHEME AMERICAN STEPS SPOT STRIKE YEARS RATE YIELD VOL'
        if (early<0.or.early>1) error stop 'AMERICAN must be 0 or 1'
        out=binomial_price(side,s,k,t,r,q,v,steps,early==1,method)
        used=steps
        if ((method==tree_leisen_reimer.or.method==tree_joshi4).and.steps>=1.and.steps<=tree_max_steps) then
            if (mod(steps,2)==0) used=steps+1
        end if
        print '(i0,a,es24.16e3,2(a,i0),a,i0)',i,',',out%price,',',used,',',out%status,',',merge(1,0,out%exercise_now)
    end do
end program

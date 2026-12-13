program test_qdfp
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_fd, only: fd_result,finite_difference_price
    use qf_qdfp
    implicit none
    integer :: unit,rc,i,side,probe,exercise,n_fixed,n_euro,n_forma,n_exercise
    real(dp) :: s,k,t,r,q,v,baw,bs,acc,high,err,nearerr,center,offset,intrinsic_value,fd_error
    type(qdfp_result) :: x,y,vec(2)
    type(fd_result) :: f
    open(newunit=unit,file='fixtures/american_qdfp_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    err=0; n_fixed=0; n_euro=0
    do i=1,272
        read(unit,*,iostat=rc) side,s,k,t,r,q,v,baw,probe,bs,acc,high
        if (rc/=0) error stop 'missing baseline fixture row'
        x=qdfp_price(side,s,k,t,r,q,v)
        call check_price(x,acc,i,err)
        if (x%branch==qdfp_fixed_point) n_fixed=n_fixed+1
        if (x%branch==qdfp_european) n_euro=n_euro+1
        if (x%price<max(x%raw_price,max(0._dp,side*(s-k)))) error stop 'intrinsic floor missing'
    end do
    read(unit,*,iostat=rc)
    if (rc/=iostat_end) error stop 'extra fixture rows'
    close(unit)
    if (n_fixed/=232 .or. n_euro/=40) error stop 'unexpected fixture branches'

    open(newunit=unit,file='fixtures/american_qdfp_boundary_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    nearerr=0; n_forma=0; n_exercise=0; fd_error=0
    do i=1,48
        read(unit,*,iostat=rc) side,s,k,t,r,q,v,center,offset,exercise,acc,high
        if (rc/=0) error stop 'missing exercise fixture row'
        x=qdfp_price(side,s,k,t,r,q,v)
        call check_price(x,acc,i,nearerr)
        if (x%branch/=qdfp_fixed_point) error stop 'missing fixed-point branch'
        if (abs(r-q)<.001_dp) n_forma=n_forma+1
        intrinsic_value=max(0._dp,side*(s-k))
        if (abs(x%exercise_boundary/center-1)>=.005_dp) error stop 'boundary outside independent probe bracket'
        if (side*(s-x%exercise_boundary)>0) then
            if (exercise/=1 .or. abs(high-intrinsic_value)>2.e-5_dp) error stop 'exercise side disagrees'
            n_exercise=n_exercise+1
        else
            if (exercise/=0 .or. x%price-intrinsic_value<2.e-5_dp) error stop 'continuation side disagrees'
        end if
        if (mod(i,4)==2) then
            f=finite_difference_price(side,s,k,t,r,q,v,1024,1536,concentrated=.true.)
            if (f%status/=qf_ok) error stop 'independent exercise FD check failed'
            fd_error=max(fd_error,abs(f%price-x%price))
        end if
    end do
    read(unit,*,iostat=rc)
    if (rc/=iostat_end .or. n_forma/=16 .or. n_exercise/=24) error stop 'incomplete boundary coverage'
    close(unit)

    if (fd_error>3.e-3_dp) error stop 'independent FD disagreement'

    ! Elemental pricing, no-exercise symmetry, deterministic maxima, and bad inputs.
    vec=qdfp_price([qf_put,qf_call],[90._dp,100._dp],[100._dp,90._dp],1._dp, &
        [.05_dp,.025_dp],[.025_dp,.05_dp],.25_dp)
    if (any(vec%status/=qf_ok)) error stop 'array evaluation failed'
    if (abs(vec(1)%price-vec(2)%price)>1.e-10_dp) error stop 'put-call symmetry'
    if (abs(vec(1)%exercise_boundary*vec(2)%exercise_boundary-9000)>1.e-8_dp) &
        error stop 'exercise boundary units for calls'
    x=qdfp_price(qf_call,100._dp,110._dp,1._dp,.04_dp,0._dp,.2_dp)
    if (x%branch/=qdfp_european .or. .not. ieee_is_nan(x%exercise_boundary)) error stop 'European call shortcut'
    if (abs(x%price-black_price(qf_call,100*exp(.04_dp),110._dp,exp(-.04_dp),.2_dp))>2.e-12_dp) &
        error stop 'European call value'
    x=qdfp_price(qf_put,55._dp,100._dp,4._dp,.05_dp,.10_dp,0._dp)
    y=qdfp_price(qf_put,80._dp,100._dp,0._dp,.05_dp,.10_dp,.2_dp)
    if (x%branch/=qdfp_deterministic .or. abs(x%price-45.45454545454545_dp)>1.e-10_dp) error stop 'zero vol'
    if (y%branch/=qdfp_deterministic .or. y%price/=20) error stop 'expiry'
    x=qdfp_price(qf_call,100._dp,100._dp,1._dp,-.01_dp,.02_dp,.2_dp)
    y=qdfp_price(qf_put,0._dp,100._dp,1._dp,.03_dp,.02_dp,.2_dp)
    if (x%status/=qdfp_domain .or. y%status/=qf_invalid) error stop 'domain/status checks'
    print '(a,2(1x,es13.5))','QdFp 272 baseline + 48 exercise-neighborhood cases: maximum raw differences',err,nearerr
    print '(a,es13.5)','QdFp: Max difference against 12 concentrated FD anchors: ',fd_error
contains
    subroutine check_price(a,reference,row,worst)
        type(qdfp_result), intent(in) :: a
        real(dp), intent(in) :: reference
        integer, intent(in) :: row
        real(dp), intent(inout) :: worst
        if (a%status/=qf_ok) then
            print *, 'Failed row',row,' status',a%status
            error stop 'missing QdFp price'
        end if
        if (abs(a%raw_price-reference)>2.e-7_dp) then
            print *, 'Failed row',row,' computed and reference',a%raw_price,reference
            error stop 'QdFp price mismatch'
        end if
        worst=max(worst,abs(a%raw_price-reference))
    end subroutine
end program test_qdfp

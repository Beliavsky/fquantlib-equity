program test_cev_fd
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cev, only: cev_result,cev_european
    use qf_cev_fd, only: cev_grid_result,cev_fd_strip,cev_spot_fd_strip
    implicit none
    type(cev_grid_result) :: v(1),w(1),e(2),b(2),a(2)
    type(cev_result) :: exact
    real(dp) :: strike,alpha,beta,r,ref,worst,err,drift,be,ee,high_err
    integer :: unit,ios,n,side,style
    integer, parameter :: rights(2)=[qf_call,qf_put]
    real(dp), parameter :: k(2)=[.07_dp,.07_dp], rhi=.15_dp,root_alpha=.4_dp
    real(dp), parameter :: dates(3)=[137._dp/365,291._dp/365,1._dp]
    character(160) :: header

    worst=0
    n=0
    open(newunit=unit,file='fixtures/cev_fd_quantlib.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) side,strike,alpha,beta,r,style,ref
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'bad QuantLib fixture'
        select case(style)
        case(0)
            v=cev_fd_strip([side],100._dp,[strike],1._dp,alpha,beta,r,840,1200)
            exact=cev_european(side,100._dp,strike,1._dp,alpha,beta,exp(-r))
            if (exact%status/=qf_ok .or. abs(exact%price-v(1)%price)>.002_dp) error stop 'European analytic check'
        case(1)
            v=cev_fd_strip([side],100._dp,[strike],1._dp,alpha,beta,r,840,1200,exercise_times=dates)
        case(2)
            v=cev_fd_strip([side],100._dp,[strike],1._dp,alpha,beta,r,840,1200,american=.true.)
        case default
            error stop 'bad exercise style'
        end select
        if (v(1)%status/=qf_ok) error stop 'QuantLib input rejected'
        err=abs(v(1)%price-ref)
        worst=max(worst,err)
        if (err>.0005_dp) then
            print *,side,strike,alpha,beta,r,style,ref,v(1)%price,err
            error stop 'QuantLib price difference'
        end if
        n=n+1
    end do
    close(unit)
    if (n/=216) error stop 'incomplete QuantLib fixture'
    print '(a,i0,a,es12.4)', 'Driftless CEV: ',n,' QuantLib prices; worst absolute difference ',worst

    open(newunit=unit,file='fixtures/cev_fd_absorbed.csv',status='old',action='read')
    read(unit,'(a)') header
    n=0
    high_err=0
    do
        read(unit,*,iostat=ios) side,strike,drift,ee,be
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'bad absorption fixture'
        v=cev_spot_fd_strip([side],.07_dp,[strike],2._dp,root_alpha,.5_dp,rhi,rhi-drift,900,1800)
        w=cev_spot_fd_strip([side],.07_dp,[strike],2._dp,root_alpha,.5_dp,rhi,rhi-drift,900,1800, &
            exercise_times=[1._dp])
        if (v(1)%status/=qf_ok .or. w(1)%status/=qf_ok) error stop 'absorption input rejected'
        err=max(abs(v(1)%price-ee),abs(w(1)%price-be))
        high_err=max(high_err,err)
        if (err>1.e-6_dp) then
            print *,side,strike,drift,ee,be,v(1)%price,w(1)%price,err
            error stop 'absorption exercise boundary'
        end if
        n=n+1
    end do
    close(unit)
    if (n/=12) error stop 'incomplete absorption fixture'
    print '(a,es12.4)', 'Independent absorption fixture; worst absolute difference ',high_err

    e=cev_fd_strip(rights,.07_dp,k,2._dp,root_alpha,.5_dp,rhi,900,1800)
    b=cev_fd_strip(rights,.07_dp,k,2._dp,root_alpha,.5_dp,rhi,900,1800,exercise_times=[1._dp])
    a=cev_fd_strip(rights,.07_dp,k,2._dp,root_alpha,.5_dp,rhi,900,1800,american=.true.)
    if (any(e%status/=qf_ok) .or. any(b%status/=qf_ok) .or. any(a%status/=qf_ok)) error stop 'mixed strip'
    if (any(a%price<b%price) .or. any(b%price<e%price)) error stop 'exercise ordering'
    if (maxval(abs(a%price-[.040978_dp,.042747_dp]))>1.5e-5_dp) error stop 'independent American grid'
    a=cev_spot_fd_strip(rights,.07_dp,k,2._dp,root_alpha,.5_dp,rhi,0._dp,900,1800,american=.true.)
    if (maxval(abs(a%price-[.052104196_dp,.039981_dp]))>1.5e-5_dp) error stop 'equity spot American limits'
    v=cev_fd_strip([qf_put],0._dp,[100._dp],2._dp,root_alpha,.5_dp,rhi,60,50,exercise_times=[1._dp,1.5_dp])
    if (abs(v(1)%price-100*exp(-rhi))>1.e-12_dp) error stop 'earliest put exercise at absorbing zero'
    v=cev_fd_strip([qf_put],0._dp,[100._dp],2._dp,root_alpha,.5_dp,-rhi,60,50,exercise_times=[1._dp,1.5_dp])
    if (abs(v(1)%price-100*exp(2*rhi))>1.e-12_dp) error stop 'latest put exercise at negative rates'
    v=cev_fd_strip([qf_call],110._dp,[90._dp],1._dp,0._dp,.5_dp,.08_dp,60,50,american=.true.)
    if (v(1)%price/=20) error stop 'deterministic driftless American call'
    v=cev_spot_fd_strip([qf_call],110._dp,[90._dp],1._dp,0._dp,.5_dp,.08_dp,0._dp,60,50,american=.true.)
    if (abs(v(1)%price-(110-90*exp(-.08_dp)))>1.e-12_dp) error stop 'deterministic spot American call'
    v=cev_fd_strip([qf_call],100._dp,[100._dp],1._dp,.2_dp,1._dp,.05_dp,400,630,exercise_times=[1._dp])
    exact=cev_european(qf_call,100._dp,100._dp,1._dp,.2_dp,1._dp,exp(-.05_dp))
    if (abs(v(1)%price-exact%price)>.001_dp) error stop 'beta one Black limit'
    v=cev_fd_strip([qf_call],100._dp,[100._dp],1._dp,.2_dp,.5_dp,.05_dp,40,20,exercise_times=[.6_dp,.4_dp])
    if (v(1)%status/=qf_invalid) error stop 'unsorted exercise dates accepted'
    v=cev_fd_strip([qf_call],100._dp,[100._dp],1._dp,.2_dp,.5_dp,.05_dp,40,20, &
        american=.true.,exercise_times=[.5_dp])
    if (v(1)%status/=qf_invalid) error stop 'ambiguous exercise style accepted'
end program

program test_andreasen_huge
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_andreasen_huge, only: ah_slice,ah_surface,ah_fit,ah_price,ah_build,fit_andreasen_huge,evaluate_andreasen_huge, &
        ah_interpolated_price,evaluate_ah_linear
    implicit none
    type(ah_slice) :: flat(1),data(2)
    type(ah_surface) :: surf
    type(ah_fit) :: fit
    type(ah_price) :: a,b,c
    type(ah_interpolated_price) :: lin,left,right,grid(101)
    real(dp) :: rel(101),prior(101),expiry_weight,call_target
    real(dp), parameter :: f=100._dp,t=.25_dp,v=.25_dp
    real(dp) :: expected,x,riskvol,df,k,values(3)
    integer :: i,j
    flat(1)=ah_slice(t,f,1._dp,[f],[0._dp])
    surf=ah_build(flat,reshape([v],[1,1]),4097)
    a=evaluate_andreasen_huge(surf,t,f,1._dp,f)
    call must(a%status==qf_ok.and.a%local_status==qf_ok,'Flat ATM slab')
    expected=f/sqrt(1+8/(t*v*v))
    riskvol=2/sqrt(t+8/(v*v))
    call near(a%call,expected,.0001_dp,'One full implicit step, not two half steps')
    call near(a%local_vol,riskvol,.0001_dp,'Local vol is not calibrated coefficient')
    call must(abs(a%call-4.68368921_dp)>.2_dp,'Reject chained half-step solution')
    b=evaluate_andreasen_huge(surf,t/2,f,1._dp,f)
    c=evaluate_andreasen_huge(surf,t,f,1._dp,f)
    call must(b%status==qf_ok.and.c%call==a%call,'Out-of-order evaluation is path independent')

    fwd: block
        real(dp), parameter :: forward=100.57665629805_dp
        df=.99128816984_dp
        flat(1)=ah_slice(t,forward,df,forward*exp([-.1_dp,.1_dp]),[11.70055197_dp,1.42424008_dp])
        fit=fit_andreasen_huge(flat,4097)
        call must(fit%status==qf_ok.and.fit%rms(1)<1.e-7_dp,'Independent skew calibration')
        values=[19.07088509_dp,4.90501913_dp,.41354779_dp]
        do i=1,3
            x=.2_dp*(i-2)
            k=forward*exp(x)
            a=evaluate_andreasen_huge(fit%surface,t,forward,df,k)
            call must(a%status==qf_ok,'Off-grid holdout')
            call near(a%call,values(i),.005_dp,'Converged continuous-space skew value')
            call near(a%call-a%put,df*(forward-k),1.e-10_dp,'Put/call parity')
        end do
    end block fwd

    ! Two slabs, known coefficients. Fit with only training premiums;
    ! use an intermediate expiry and a disjoint strike to check recovery.
    do i=1,2
        data(i)=ah_slice(.25_dp*i,100._dp+2*i,.98_dp**i,[80._dp,100._dp,120._dp],[0._dp,0._dp,0._dp])
    end do
    surf=ah_build(data,reshape([.23_dp,.25_dp,.27_dp,.19_dp,.28_dp,.32_dp],[3,2]),1025)
    do i=1,2
        do j=1,3
            a=evaluate_andreasen_huge(surf,data(i)%time,data(i)%forward,data(i)%discount,data(i)%strikes(j))
            call must(a%status==qf_ok,'Calibration quote')
            data(i)%calls(j)=a%call
        end do
    end do
    fit=fit_andreasen_huge(data,1025)
    call must(fit%status==qf_ok.and.maxval(fit%rms)<1.e-7_dp,'Two-slab recovery')
    a=evaluate_andreasen_huge(fit%surface,.375_dp,103._dp,.97_dp,93._dp)
    b=evaluate_andreasen_huge(surf,.375_dp,103._dp,.97_dp,93._dp)
    call near(a%call,b%call,1.e-6_dp,'Held-out maturity/strike')
    call near(a%local_vol,b%local_vol,1.e-6_dp,'Held-out local vol')
    a=evaluate_andreasen_huge(surf,.25_dp,102._dp,.98_dp,100._dp)
    call near(a%local_vol,.28_dp,1.e-8_dp,'Right-side local vol at fitted time')
    a=evaluate_andreasen_huge(surf,.6_dp,103._dp,.97_dp,93._dp)
    call must(a%status==qf_invalid,'No time extrapolation')
    ! Linear queries share the fitted rows but intentionally not the
    ! partial-step temporal shape. Carry and notional belong to the query.
    a=evaluate_andreasen_huge(fit%surface,data(1)%time,105._dp,.93_dp,97._dp)
    lin=evaluate_ah_linear(fit%surface,data(1)%time,105._dp,.93_dp,97._dp)
    call must(lin%status==qf_ok,'Linear at first fitted expiry')
    call near(lin%call,a%call,2.e-12_dp,'Linear first fitted price is unchanged')
    a=evaluate_andreasen_huge(fit%surface,data(2)%time,101._dp,.95_dp,110._dp)
    lin=evaluate_ah_linear(fit%surface,data(2)%time,101._dp,.95_dp,110._dp)
    call must(lin%status==qf_ok,'Linear at last fitted expiry')
    call near(lin%call,a%call,2.e-12_dp,'Linear last fitted price is unchanged')
    x=.96_dp
    left=evaluate_ah_linear(fit%surface,data(1)%time,90._dp,.99_dp,90*x)
    right=evaluate_ah_linear(fit%surface,data(2)%time,114._dp,.88_dp,114*x)
    expiry_weight=.3_dp
    lin=evaluate_ah_linear(fit%surface,.25_dp+.25_dp*expiry_weight,108._dp,.91_dp,108*x)
    call_target=108*.91_dp*((1-expiry_weight)*left%call/(90*.99_dp)+expiry_weight*right%call/(114*.88_dp))
    call near(lin%call,call_target,2.e-12_dp,'Interpolate normalized call, not cash price')
    call near(lin%call-lin%put,108*.91_dp*(1-x),2.e-12_dp,'Linear query parity')
    a=evaluate_andreasen_huge(fit%surface,.25_dp+.25_dp*expiry_weight,108._dp,.91_dp,108*x)
    call must(abs(a%call-lin%call)>1.e-4_dp,'Native local-vol query was not changed')
    rel=[(.5_dp+.01_dp*j,j=0,100)]
    prior=-1
    do i=0,8
        grid=evaluate_ah_linear(fit%surface,.25_dp+.25_dp*i/8,1._dp,1._dp,rel)
        call must(all(grid%status==qf_ok),'Linear convexity sample status')
        call must(all(grid%call>=prior-1.e-11_dp),'Normalized calendar order')
        call must(all(grid(2:)%call<=grid(:100)%call+1.e-11_dp),'Strike monotonicity')
        call must(all(grid(3:)%call-2*grid(2:100)%call+grid(:99)%call>=-1.e-11_dp),'Strike convexity')
        prior=grid%call
    end do
    lin=evaluate_ah_linear(fit%surface,.249_dp,103._dp,.97_dp,93._dp)
    call must(lin%status==qf_invalid,'Linear omits pre-first expiry')
    lin=evaluate_ah_linear(fit%surface,.501_dp,103._dp,.97_dp,93._dp)
    call must(lin%status==qf_invalid,'Linear omits post-last expiry')
    data(2)%time=data(1)%time
    fit=fit_andreasen_huge(data)
    call must(fit%status==qf_invalid,'Reject duplicated time knots')
    print '(a,f12.7,a,f12.7)', 'AH one-slab ATM price ',expected,'; local vol ',riskvol
contains
    subroutine must(ok,context)
        logical, intent(in) :: ok
        character(*), intent(in) :: context
        if (.not.ok) error stop context
    end subroutine
    subroutine near(a,b,tol,context)
        real(dp), intent(in) :: a,b,tol
        character(*), intent(in) :: context
        if (.not.(abs(a-b)<=tol)) then
            print *,a,b
            error stop context
        end if
    end subroutine
end program

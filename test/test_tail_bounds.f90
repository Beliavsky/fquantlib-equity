program test_tail_bounds
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_outside_bounds,black_price
    use qf_tail_bounds, only: tail_quote,tail_bounds_result,risk_neutral_tail_bounds
    implicit none
    type(tail_bounds_result) :: v, w
    type(tail_quote) :: q(6)
    real(dp) :: k,p,truth
    integer :: i,side
    v=risk_neutral_tail_bounds(100._dp,1._dp,0._dp,q(:0))
    call expect(v,0._dp,0._dp,'Strict cut at zero')
    v=risk_neutral_tail_bounds(100._dp,1._dp,50._dp,q(:0))
    call expect(v,0._dp,1._dp,'Supremum without a finite upper cap')
    v=risk_neutral_tail_bounds(100._dp,1._dp,200._dp,q(:0))
    call expect(v,0.5_dp,1._dp,'Markov bound')
    q(1)=tail_quote(qf_call,100._dp,0._dp,0._dp)
    v=risk_neutral_tail_bounds(100._dp,1._dp,100._dp,q(:1))
    call expect(v,0._dp,0._dp,'Atom at cut is not counted')
    v=risk_neutral_tail_bounds(100._dp,1._dp,101._dp,q(:1))
    call expect(v,1._dp,1._dp,'Atom strictly below cut is counted')
    q(1)=tail_quote(qf_call,100._dp,10._dp,10._dp)
    q(2)=tail_quote(qf_call,120._dp,10._dp,10._dp)
    v=risk_neutral_tail_bounds(100._dp,1._dp,90._dp,q(:2))
    if (v%status /= qf_outside_bounds .or. .not.ieee_is_nan(v%upper)) error stop 'Reject recession-only quotes'
    q(1)=tail_quote(qf_call,100._dp,5._dp,5._dp)
    q(2)=tail_quote(qf_put,100._dp,6._dp,6._dp)
    v=risk_neutral_tail_bounds(100._dp,1._dp,100._dp,q(:2))
    if (v%status /= qf_outside_bounds) error stop 'Reject broken parity'
    q(1)=tail_quote(qf_call,80._dp,20._dp,20._dp)
    q(2)=tail_quote(qf_put,100._dp,10._dp,10._dp)
    q(3)=tail_quote(qf_call,120._dp,0._dp,0._dp)
    q(4)=tail_quote(qf_call,100._dp,10._dp,10._dp)
    v=risk_neutral_tail_bounds(100._dp,1._dp,120._dp,q(:4))
    call expect(v,0.5_dp,0.5_dp,'Exactly pinned half mass at upper atom')
    v=risk_neutral_tail_bounds(100._dp,1._dp,80._dp,q(:4))
    call expect(v,0._dp,0._dp,'Exactly pinned lower atom is excluded')
    v=risk_neutral_tail_bounds(100._dp,1._dp,100._dp,q(:4))
    call expect(v,0.5_dp,0.5_dp,'Mixed put/call bounds')
    q(1)%strike = ieee_value(0._dp,ieee_quiet_nan)
    v=risk_neutral_tail_bounds(100._dp,1._dp,100._dp,q(:4))
    if (v%status /= qf_invalid) error stop 'Reject nonfinite quote'
    do i=1,6
        k=82+6*i
        side=merge(qf_put,qf_call,k<100)
        p=black_price(side,100._dp,k,.97_dp,.2_dp)
        q(i)=tail_quote(side,k,p-.01_dp,p+.01_dp)
    end do
    v=risk_neutral_tail_bounds(100._dp,.97_dp,95._dp,q(:2))
    w=risk_neutral_tail_bounds(100._dp,.97_dp,95._dp,q)
    truth=.5_dp*erfc(-(log(.95_dp)+.02_dp)/(.2_dp*sqrt(2._dp)))
    if (v%status /= qf_ok .or. w%status /= qf_ok) error stop 'Expected liquid synthetic strip'
    if (w%lower>truth .or. w%upper<truth .or. w%width>=v%width) error stop 'Dense bounds should contain truth and tighten'
    print *, 'Tail bounds checks passed'
contains
    subroutine expect(v,lo,hi,what)
        type(tail_bounds_result), intent(in) :: v
        real(dp), intent(in) :: lo,hi
        character(*), intent(in) :: what
        if (v%status /= qf_ok) then
            print *,v%status,what
            error stop 'Expected successful bound'
        end if
        if (max(abs(v%lower-lo),abs(v%upper-hi),abs(v%width-(hi-lo))) > 2.e-8_dp) then
            print *,v,lo,hi,what
            error stop 'Unexpected bounds'
        end if
    end subroutine
end program

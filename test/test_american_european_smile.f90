program test_american_european_smile
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,black_price
    use qf_fd, only: fd_result,finite_difference_price
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_surface, only: smile_slice,vol_point,evaluate_smile
    use qf_american_smile
    implicit none
    type(cash_dividends) :: cash
    type(fd_result) :: c(2),p(2)
    type(european_quote_band) :: a,b
    type(american_smile_node) :: nodes(3),row
    type(smile_slice) :: smile
    type(vol_point) :: point
    real(dp), parameter :: s=100._dp,t=1._dp,r=.04_dp,q=0._dp,k(3)=[90._dp,100._dp,110._dp]
    real(dp), parameter :: cv(2)=[.25_dp,.26_dp],pv(2)=[.255_dp,.265_dp]
    integer, parameter :: nx=192,nt=240
    real(dp) :: f
    integer :: j,status

    call make_cash_dividends([.25_dp],[8._dp],cash,status)
    if (status/=qf_ok) error stop 'cash setup'
    f=(s-8*exp(-r*.25_dp))*exp(r*t)
    do j=1,3
        c=finite_difference_price(qf_call,s,k(j),t,r,q,cv,nx,nt,american=.true., &
                                  concentrated=.true.,dividends=cash,escrowed=.true.)
        p=finite_difference_price(qf_put,s,k(j),t,r,q,pv,nx,nt,american=.true., &
                                  concentrated=.true.,dividends=cash,escrowed=.true.)
        a=convert_american_band(qf_call,s,k(j),t,r,q,f,c(1)%price,c(2)%price,nx,nt,cash,.true.)
        b=convert_american_band(qf_put,s,k(j),t,r,q,f,p(1)%price,p(2)%price,nx,nt,cash,.true.)
        nodes(j)=american_smile_pair(a,b,k(j),exp(-r*t))
        if (nodes(j)%status/=smile_overlap) error stop 'expected overlap'
        if (nodes(j)%parity_low>f.or.nodes(j)%parity_high<f) error stop 'parity forward band'
        if (maxval(abs(a%model_iv-cv))>1.e-6_dp.or.maxval(abs(b%model_iv-pv))>1.e-6_dp) error stop 'American IV'
        if (abs(nodes(j)%lower-pv(1))>.00015_dp.or.abs(nodes(j)%upper-cv(2))>.00015_dp) error stop 'intersection'
        if (maxval(abs(a%european-black_price(qf_call,f,k(j),exp(-r*t),cv*sqrt(t))))>.005_dp) &
            error stop 'European escrow benchmark'
    end do
    call build_american_smile(t,f,k,nodes,smile,status)
    if (status/=qf_ok) error stop 'smile slice'
    point=evaluate_smile(smile,log(k(2)/f))
    if (point%status/=qf_ok.or.abs(point%volatility-nodes(2)%vol)>1.e-12_dp) error stop 'smile knot'
    b%black_iv=a%black_iv+.1_dp
    row=american_smile_pair(a,b)
    if (row%status/=smile_disjoint.or.row%gap<=0.or..not.ieee_is_nan(row%vol)) error stop 'disjoint fabrication'
    b=convert_american_band(qf_put,s,k(3),t,r,q,f,-1._dp,-1._dp,nx,nt)
    row=american_smile_pair(a,b)
    if (row%status/=smile_one_side.or.b%status/=quote_no_input) error stop 'missing side'
    b=convert_american_band(qf_put,s,k(3),t,r,q,f,2._dp,1._dp,nx,nt)
    if (b%status==qf_ok) error stop 'crossed quotes'
    nodes(2)=row
    nodes(3)=american_smile_pair(a,convert_american_band(qf_put,s,k(3),t,r,q,f,-1._dp,-1._dp,nx,nt))
    call build_american_smile(t,f,k,nodes,smile,status)
    if (status==qf_ok) error stop 'single side should require opt-in'
    call build_american_smile(t,f,k,nodes,smile,status,include_single=.true.)
    if (status/=qf_ok) error stop 'single-side slice'
    print '(a)', 'American-to-European smile: inversion, European repricing, intersection, and rejection checks passed.'
end program

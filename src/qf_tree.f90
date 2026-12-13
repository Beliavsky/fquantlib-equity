module qf_tree
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, status_name
    use qf_payoff, only: payoff => payoff_at, deterministic_future
    implicit none
    private
    integer, parameter, public :: tree_crr = 1, tree_ql_crr = 2, tree_leisen_reimer = 3, tree_joshi4 = 4, tree_tian = 5
    integer, parameter, public :: tree_bad_probability = 11, tree_resolution = 12
    integer, parameter, public :: tree_max_steps = 8192
    type, public :: tree_result
        real(dp) :: price
        integer :: status
        logical :: exercise_now
    end type tree_result
    type, public :: tree_refinement
        type(tree_result) :: coarse, fine
        real(dp) :: abs_change
    end type tree_refinement
    type :: tree_grid
        real(dp) :: p, pd, discount, log_down, ratio
        integer :: status, n
    end type tree_grid
    public :: binomial_price, binomial_strip, refine_binomial, tree_status_name
contains
    pure elemental function worth_exercising(intrinsic,continuation,steps) result(yes)
        real(dp), intent(in) :: intrinsic,continuation
        integer, intent(in), optional :: steps
        logical :: yes
        real(dp) :: tol
        tol = 128*epsilon(1._dp)*max(intrinsic,continuation)
        if (present(steps)) tol = tol*max(1,steps/16)
        yes = intrinsic-continuation > tol
    end function worth_exercising

    pure elemental function deterministic(side,s,k,t,r,q,american) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        logical, intent(in) :: american
        type(tree_result) :: out
        real(dp) :: now,travel
        travel = deterministic_future(side,s,k,t,r,q,american)
        out = tree_result(travel,qf_ok,.false.)
        if (.not. american .or. t == 0) return
        now = payoff(side,s,k)
        out%price = max(now,travel)
        ! At zero volatility indifference is reported as no strict exercise.
        out%exercise_now = worth_exercising(now,travel)
    end function deterministic

    pure elemental real(dp) function pp2_small_tail(z,n) result(tail)
        ! Peizer-Pratt method 2, adapted from QuantLib 1.44.
        ! Copyright (C) 2003 Ferdinando Ametrano; see licenses/quantlib-leisen-reimer.txt.
        real(dp), intent(in) :: z
        integer, intent(in) :: n
        real(dp) :: a,e,one_minus_e
        a = (z/(n+1._dp/3+.1_dp/(n+1._dp)))**2*(n+1._dp/6)
        e = exp(-a)
        one_minus_e = 1-e
        if (a < 1.e-5_dp) one_minus_e = a*(1-a*(.5_dp-a/6))
        tail = .5_dp*e/(1+sqrt(one_minus_e))
    end function pp2_small_tail

    pure elemental real(dp) function joshi4_prob(z,n) result(p)
        ! QuantLib 1.44 Joshi4::computeUpProb.
        ! Copyright (C) 2001–2003 Sadruddin Rejeb, 2003 Ferdinando Ametrano,
        ! 2005 StatPro Italia srl; see licenses/quantlib-joshi4.txt.
        real(dp), intent(in) :: z
        integer, intent(in) :: n
        real(dp) :: k,rootk,a,a2,a3,a5,a7,b,c,d
        k = real(n-1,dp)/2
        rootk = sqrt(k)
        a = z/sqrt(8._dp)
        a2 = a*a
        a3 = a*a2
        a5 = a3*a2
        a7 = a5*a2
        b = -.375_dp*a-a3
        c = (5._dp/6)*a5 + (13._dp/12)*a3 + (25._dp/128)*a
        d = -.1025_dp*a-.9285_dp*a3-1.43_dp*a5-.5_dp*a7
        p = .5_dp + a/rootk + b/(k*rootk) + c/(k*k*rootk) + d/(k*k*k*rootk)
    end function joshi4_prob

    pure subroutine centered_parameters(s,k,grow,std,n,method,p,pdown,log_up,log_down,status)
        ! Risk-neutral and stock-numeraire probabilities imply the up/down factors.
        real(dp), intent(in) :: s,k,grow,std
        integer, intent(in) :: n,method
        real(dp), intent(out) :: p,pdown,log_up,log_down
        integer, intent(out) :: status
        real(dp) :: d1,d2,pstar,pdownstar
        status = tree_bad_probability
        d2 = (log(s/k)+grow*n)/std - std/2
        d1 = d2 + std
        if (method == tree_joshi4) then
            p = joshi4_prob(d2,n)
            pstar = joshi4_prob(d1,n)
            pdown = 1-p
            pdownstar = 1-pstar
            ! The expansion is not guaranteed to be in (0,1), especially on coarse wing grids.
            if (pstar <= p) return
        else
            p = pp2_small_tail(d2,n)
            pstar = pp2_small_tail(d1,n)
            pdown = 1-p
            pdownstar = 1-pstar
            if (d2 > 0) then
                pdown = p
                p = 1-pdown
            end if
            if (d1 > 0) then
                pdownstar = pstar
                pstar = 1-pdownstar
            end if
        end if
        if (min(p,pdown,pstar,pdownstar) < tiny(1._dp)) return
        log_up = grow + (log(pstar)-log(p))
        log_down = grow + (log(pdownstar)-log(pdown))
        status = tree_resolution
        if (log_up-log_down < 16*epsilon(1._dp) .or. max(abs(log_up),abs(log_down))*n > 300) return
        status = qf_ok
    end subroutine centered_parameters

    pure elemental logical function valid_contract(side,k) result(ok)
        integer, intent(in) :: side
        real(dp), intent(in) :: k
        ok = .false.
        if (.not.ieee_is_finite(k)) return
        ok = (side==qf_put.or.side==qf_call).and.k>=1.e-100_dp.and.k<=1.e100_dp
    end function valid_contract

    pure elemental logical function valid_market(s,t,r,q,vol,steps) result(ok)
        real(dp), intent(in) :: s,t,r,q,vol
        integer, intent(in) :: steps
        ok = .false.
        if (steps < 1 .or. steps > tree_max_steps) return
        if (.not. all(ieee_is_finite([s,t,r,q,vol]))) return
        if (s < 1.e-100_dp .or. s > 1.e100_dp) return
        if (t < 0 .or. t > 1.e6_dp .or. vol < 0 .or. vol > 1.e12_dp) return
        if (t > 0 .and. t < 1.e-16_dp) return
        if (max(abs(r),abs(q)) > 1.e6_dp) return
        ok = max(abs(r*t),abs(q*t),abs((r-q)*t)) <= 100
    end function valid_market

    pure elemental logical function centered(method) result(yes)
        integer, intent(in) :: method
        yes = method==tree_leisen_reimer.or.method==tree_joshi4
    end function centered

    pure subroutine tian_parameters(grow,v,n,p,pd,log_up,log_down,status)
        ! QuantLib v1.44 Tian, using algebraically equivalent stable factors.
        ! See licenses/quantlib-tian.txt.
        real(dp), intent(in) :: grow,v
        integer, intent(in) :: n
        real(dp), intent(out) :: p,pd,log_up,log_down
        integer, intent(out) :: status
        real(dp) :: e,rad,b,a
        status = tree_resolution
        if (v > 300._dp) return
        if (v < 1.e-5_dp) then
            e = v*(1+v*(.5_dp+v/6))
        else
            e = exp(v)-1
        end if
        rad = sqrt(e*(4+e))
        b = (e+rad)/2
        if (b < 1.e-5_dp) then
            a = b*(1-b*(.5_dp-b/3))
        else
            a = log(1+b)
        end if
        log_up = grow + v + a
        log_down = grow + v - a
        if (max(abs(log_up),abs(log_down))*n > 300) return
        ! (rad-e) is 4*e/(rad+e). Staged division avoids overflow.
        p = (((4*e/(rad+e))/rad)/exp(v))/(2+e+rad)
        pd = 1-p
        status = tree_bad_probability
        if (p<=0.or.p>=1) return
        status = qf_ok
    end subroutine tian_parameters

    pure function make_grid(method,s,k,t,r,q,vol,n) result(grid)
        integer, intent(in) :: method,n
        real(dp), intent(in) :: s,k,t,r,q,vol
        type(tree_grid) :: grid
        real(dp) :: dt,h,grow,p,pd,log_up,log_down
        integer :: istat
        grid = tree_grid(0._dp,0._dp,0._dp,0._dp,0._dp,tree_resolution,n)
        dt = t/n
        h = vol*sqrt(dt)
        if (h < 8*epsilon(h) .or. h*n > 300 .or. vol*sqrt(t) > 32) return
        grow = (r-q)*dt
        if (centered(method)) then
            call centered_parameters(s,k,grow,vol*sqrt(t),n,method,p,pd,log_up,log_down,istat)
            grid%status = istat
            if (istat /= qf_ok) return
        else if (method==tree_tian) then
            call tian_parameters(grow,h*h,n,p,pd,log_up,log_down,istat)
            grid%status = istat
            if (istat /= qf_ok) return
        else
            grid%status = tree_bad_probability
            if (method == tree_ql_crr) grow = grow - h*h/2
            if (abs(grow) >= h) return
            if (method == tree_crr) then
                p = exp((grow-h)/2)*sinh((grow+h)/2)/sinh(h)
            else
                p = 0.5_dp*(1+grow/h)
            end if
            if (p <= 0 .or. p >= 1) return
            pd = 1-p
            log_up = h
            log_down = -h
        end if
        grid=tree_grid(p,pd,exp(-r*dt),log_down,exp(log_up-log_down),qf_ok,n)
    end function make_grid

    pure elemental function binomial_price(side,s,k,t,r,q,vol,steps,american,scheme) result(out)
        integer, intent(in) :: side,steps
        real(dp), intent(in) :: s,k,t,r,q,vol
        logical, intent(in), optional :: american
        integer, intent(in), optional :: scheme
        type(tree_result) :: out
        type(tree_grid) :: grid
        real(dp), allocatable :: values(:)
        real(dp) :: p,pdown,df,up2,log_down,spot,continuation,intrinsic
        integer :: method,i,j,istat,n
        logical :: early

        out = tree_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid,.false.)
        if (.not.valid_contract(side,k).or..not.valid_market(s,t,r,q,vol,steps)) return
        method = tree_crr
        if (present(scheme)) method = scheme
        if (method < tree_crr .or. method > tree_tian) return
        early = .true.
        if (present(american)) early = american
        n = steps
        if (centered(method) .and. mod(n,2) == 0) n = n+1
        if (n > tree_max_steps) return
        if (t == 0 .or. vol == 0) then
            out = deterministic(side,s,k,t,r,q,early)
            return
        end if
        if (method == tree_joshi4 .and. n < 3) return
        grid = make_grid(method,s,k,t,r,q,vol,n)
        out%status = grid%status
        if (grid%status /= qf_ok) return
        df = grid%discount
        up2 = grid%ratio
        log_down = grid%log_down
        p = grid%p
        pdown = grid%pd
        allocate(values(0:n),stat=istat)
        if (istat /= 0) then
            out%status = tree_resolution
            return
        end if
        spot = s*exp(n*log_down)
        do j = 0,n
            values(j) = payoff(side,spot,k)
            if (j < n) spot = spot*up2
        end do
        ! Roll back in ascending node order so values(j+1) is still from the next time.
        do i = n-1,1,-1
            if (early) then
                spot = s*exp(i*log_down)
                do j = 0,i
                    continuation = df*(pdown*values(j)+p*values(j+1))
                    values(j) = max(continuation,payoff(side,spot,k))
                    if (j < i) spot = spot*up2
                end do
            else
                do j = 0,i
                    values(j) = df*(pdown*values(j)+p*values(j+1))
                end do
            end if
        end do
        continuation = df*(pdown*values(0)+p*values(1))
        out = tree_result(continuation,qf_ok,.false.)
        if (early) then
            intrinsic = payoff(side,s,k)
            out%price = max(continuation,intrinsic)
            out%exercise_now = worth_exercising(intrinsic,continuation,n)
        end if
    end function binomial_price

    pure function binomial_strip(sides,s,strikes,t,r,q,vol,steps,american,scheme) result(out)
        integer, intent(in) :: sides(:),steps
        real(dp), intent(in) :: s,strikes(:),t,r,q,vol
        logical, intent(in), optional :: american
        integer, intent(in), optional :: scheme
        type(tree_result) :: out(size(strikes))
        type(tree_grid) :: grid
        integer, parameter :: tile=64
        real(dp), allocatable :: values(:,:)
        real(dp) :: sign_side(tile),k(tile),spot,continuation,intrinsic
        integer :: method,ibase,a,b,i,j,m,n,st,ix(tile)
        logical :: early

        out = tree_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid,.false.)
        if (size(sides)/=size(strikes).or.size(strikes)==0) return
        method = tree_crr
        if (present(scheme)) method = scheme
        if (method < tree_crr.or.method > tree_tian) return
        if (.not.valid_market(s,t,r,q,vol,steps)) return
        if (centered(method).or.t==0.or.vol==0) then
            out=binomial_price(sides,s,strikes,t,r,q,vol,steps,american,method)
            return
        end if
        early = .true.
        if (present(american)) early = american
        n=steps
        grid=make_grid(method,s,1._dp,t,r,q,vol,n)
        where (valid_contract(sides,strikes)) out%status=grid%status
        if (grid%status/=qf_ok) return
        allocate(values(min(tile,size(strikes)),0:n),stat=st)
        if (st/=0) then
            where (valid_contract(sides,strikes)) out%status=tree_resolution
            return
        end if
        do ibase=1,size(strikes),tile
            m=0
            do b=ibase,min(size(strikes),ibase+tile-1)
                if (.not.valid_contract(sides(b),strikes(b))) cycle
                m=m+1
                ix(m)=b
                sign_side(m)=sides(b)
                k(m)=strikes(b)
            end do
            if (m==0) cycle
            spot=s*exp(n*grid%log_down)
            do j=0,n
                values(:m,j)=max(0._dp,sign_side(:m)*(spot-k(:m)))
                if (j<n) spot=spot*grid%ratio
            end do
            do i=n-1,1,-1
                if (early) then
                    spot=s*exp(i*grid%log_down)
                    do j=0,i
                        do a=1,m
                            values(a,j)=max(grid%discount*(grid%pd*values(a,j)+grid%p*values(a,j+1)), &
                                            max(0._dp,sign_side(a)*(spot-k(a))))
                        end do
                        if (j<i) spot=spot*grid%ratio
                    end do
                else
                    do j=0,i
                        values(:m,j)=grid%discount*(grid%pd*values(:m,j)+grid%p*values(:m,j+1))
                    end do
                end if
            end do
            do a=1,m
                continuation=grid%discount*(grid%pd*values(a,0)+grid%p*values(a,1))
                out(ix(a))=tree_result(continuation,qf_ok,.false.)
                if (early) then
                    intrinsic=max(0._dp,sign_side(a)*(s-k(a)))
                    out(ix(a))=tree_result(max(intrinsic,continuation),qf_ok,worth_exercising(intrinsic,continuation,n))
                end if
            end do
        end do
    end function binomial_strip

    pure elemental function refine_binomial(side,s,k,t,r,q,vol,steps,american,scheme) result(out)
        integer, intent(in) :: side,steps
        real(dp), intent(in) :: s,k,t,r,q,vol
        logical, intent(in), optional :: american
        integer, intent(in), optional :: scheme
        type(tree_refinement) :: out
        real(dp) :: nan
        integer :: n, fine_steps
        nan = ieee_value(0._dp,ieee_quiet_nan)
        out%abs_change = nan
        out%coarse = tree_result(nan,qf_invalid,.false.)
        out%fine = out%coarse
        if (steps < 1 .or. steps > tree_max_steps/2) return
        n = steps
        fine_steps = 2*steps
        if (present(scheme)) then
            if (scheme == tree_leisen_reimer .or. scheme == tree_joshi4) then
                if (mod(n,2) == 0) n = n+1
                fine_steps = min(2*n+1,tree_max_steps-1)
            end if
        end if
        out%coarse = binomial_price(side,s,k,t,r,q,vol,n,american,scheme)
        out%fine = binomial_price(side,s,k,t,r,q,vol,fine_steps,american,scheme)
        if (out%coarse%status == qf_ok .and. out%fine%status == qf_ok) &
            out%abs_change = abs(out%fine%price-out%coarse%price)
    end function refine_binomial

    pure function tree_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(tree_bad_probability)
            name = 'bad_tree_probability'
        case(tree_resolution)
            name = 'unsupported_tree_resolution'
        case default
            name = status_name(status)
        end select
    end function tree_status_name
end module qf_tree

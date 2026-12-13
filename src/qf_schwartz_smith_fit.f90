! Native qf-equity extension: joint calibration of a constant Schwartz--Smith model.
module qf_schwartz_smith_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_call, qf_put, black_price
    use qf_dates, only: valid_day, actual_365_fixed
    use qf_schwartz_smith, only: schwartz_smith_model, schwartz_smith_pair, schwartz_smith_pair_result
    use qf_futures_market, only: futures_option_market, futures_option_terms
    use qf_futures_spread, only: futures_spread_market, quadrature_spread_result, quadrature_futures_spread
    implicit none
    private
    public :: fit_schwartz_smith, ss_outright_vol, ss_spread_price

    type, public :: ss_outright_quote
        integer :: today, expiry, delivery
        real(dp) :: volatility, scale
    end type ss_outright_quote

    type, public :: ss_spread_quote
        type(futures_spread_market) :: market
        integer :: side
        real(dp) :: strike, price, scale
    end type ss_spread_quote

    type, public :: ss_fit_result
        type(schwartz_smith_model) :: model
        real(dp) :: rms, max_residual
        integer :: status, local_rank
        logical :: at_bound
    end type ss_fit_result

    ! Log coordinates for positive parameters; correlation is linear.
    real(dp), parameter :: lo(4) = [log(0.001_dp), log(0.0001_dp), log(0.0001_dp), -0.999_dp]
    real(dp), parameter :: hi(4) = [log(30.0_dp), log(3.0_dp), log(3.0_dp), 0.999_dp]
contains
    pure elemental function ss_outright_vol(model, quote) result(vol)
        type(schwartz_smith_model), intent(in) :: model
        type(ss_outright_quote), intent(in) :: quote
        type(schwartz_smith_pair_result) :: pair
        real(dp) :: vol, t, d

        vol = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. valid_day(quote%today) .or. .not. valid_day(quote%expiry) .or. .not. valid_day(quote%delivery)) return
        if (quote%today >= quote%expiry .or. quote%expiry > quote%delivery) return
        t = actual_365_fixed(quote%today, quote%expiry)
        d = actual_365_fixed(quote%today, quote%delivery)
        pair = schwartz_smith_pair(model, t, d, d)
        if (pair%status == qf_ok) vol = pair%first_stddev/sqrt(t)
    end function ss_outright_vol

    pure elemental function ss_spread_price(model, quote) result(price)
        type(schwartz_smith_model), intent(in) :: model
        type(ss_spread_quote), intent(in) :: quote
        type(futures_option_market) :: leg
        type(schwartz_smith_pair_result) :: pair
        type(quadrature_spread_result) :: ref
        real(dp) :: price, t, df
        integer :: status

        price = ieee_value(0.0_dp, ieee_quiet_nan)
        if (quote%side /= qf_call .and. quote%side /= qf_put) return
        if (.not. all(ieee_is_finite([quote%market%first_price, quote%market%second_price, quote%strike]))) return
        if (min(quote%market%first_price, quote%market%second_price) <= 0.0_dp) return
        if (.not. valid_day(quote%market%second_maturity_day)) return
        leg = futures_option_market(quote%market%valuation_day, quote%market%option_expiry_day, &
            quote%market%first_maturity_day, quote%market%margining, quote%market%first_price, quote%market%expiry_discount)
        call futures_option_terms(leg,t,df,status)
        if (status /= qf_ok) return
        pair = schwartz_smith_pair(model,t,actual_365_fixed(leg%valuation_day,leg%futures_maturity_day), &
            actual_365_fixed(leg%valuation_day,quote%market%second_maturity_day))
        if (pair%status /= qf_ok) return
        if (quote%strike == 0.0_dp) then
            price = black_price(quote%side,leg%futures_price,quote%market%second_price,df,pair%exchange_stddev)
        else
            ref = quadrature_futures_spread(quote%market,pair%first_stddev/sqrt(t),pair%second_stddev/sqrt(t), &
                pair%log_correlation,quote%side,quote%strike)
            if (ref%status == qf_ok) price = ref%price
        end if
    end function ss_spread_price

    pure function decode(x) result(model)
        real(dp), intent(in) :: x(4)
        type(schwartz_smith_model) :: model
        model = schwartz_smith_model(exp(x(1)), exp(x(2)), exp(x(3)), x(4))
    end function decode

    pure subroutine residual(x, outright, spread, r, ok)
        real(dp), intent(in) :: x(4)
        type(ss_outright_quote), intent(in) :: outright(:)
        type(ss_spread_quote), intent(in) :: spread(:)
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        type(schwartz_smith_model) :: model
        real(dp) :: a(size(outright)), b(size(spread))

        model = decode(x)
        a = ss_outright_vol(model,outright)
        b = ss_spread_price(model,spread)
        ok = all(ieee_is_finite(a)) .and. all(ieee_is_finite(b))
        if (.not. ok) return
        r = [(a-outright%volatility)/outright%scale,(b-spread%price)/spread%scale]
    end subroutine residual

    pure subroutine jacobian(x, outright, spread, r, j, ok)
        real(dp), intent(in) :: x(4), r(:)
        type(ss_outright_quote), intent(in) :: outright(:)
        type(ss_spread_quote), intent(in) :: spread(:)
        real(dp), intent(out) :: j(:,:)
        logical, intent(out) :: ok
        real(dp) :: x1(4), x2(4), r1(size(r)), r2(size(r))
        logical :: b1, b2
        integer :: k

        ok = .false.
        do k = 1, 4
            x1 = x
            x2 = x
            x1(k) = min(hi(k),x(k)+1.0e-5_dp)
            x2(k) = max(lo(k),x(k)-1.0e-5_dp)
            call residual(x1,outright,spread,r1,b1)
            call residual(x2,outright,spread,r2,b2)
            if (b1 .and. b2) then
                j(:,k) = (r1-r2)/(x1(k)-x2(k))
            else if (b1 .and. x1(k) > x(k)) then
                j(:,k) = (r1-r)/(x1(k)-x(k))
            else if (b2 .and. x2(k) < x(k)) then
                j(:,k) = (r-r2)/(x(k)-x2(k))
            else
                return
            end if
        end do
        ok = .true.
    end subroutine jacobian

    pure function rank4(j) result(rank)
        real(dp), intent(in) :: j(:,:)
        real(dp) :: a(size(j,1),4), norms(4), ref, u(size(j,1))
        integer :: rank, i, k

        a = j
        norms = norm2(a,dim=1)
        ref = maxval(norms)
        rank = 0
        do i = 1, 4
            k = maxloc(norms,dim=1)
            if (norms(k) <= 1.0e-6_dp*ref) exit
            rank = rank+1
            u = a(:,k)/norms(k)
            a(:,k) = 0
            a = a-spread(u,2,4)*spread(matmul(u,a),1,size(a,1))
            norms = norm2(a,dim=1)
        end do
    end function rank4

    pure function solve4(a, b) result(x)
        real(dp), intent(in) :: a(4,4), b(4)
        real(dp) :: x(4), w(4,5), row(5)
        integer :: i, j, k

        w(:,1:4) = a
        w(:,5) = b
        do i = 1, 4
            k = i-1+maxloc(abs(w(i:4,i)),dim=1)
            row = w(k,:)
            w(k,:) = w(i,:)
            w(i,:) = row
            do j = i+1, 4
                w(j,i+1:5) = w(j,i+1:5)-w(j,i)/w(i,i)*w(i,i+1:5)
            end do
        end do
        do i = 4, 1, -1
            x(i) = (w(i,5)-dot_product(w(i,i+1:4),x(i+1:4)))/w(i,i)
        end do
    end function solve4

    pure function fit_schwartz_smith(outright, spread) result(out)
        type(ss_outright_quote), intent(in) :: outright(:)
        type(ss_spread_quote), intent(in) :: spread(:)
        type(ss_fit_result) :: out
        integer :: n, s, it, k
        real(dp) :: x(4), y(4), a(4,4), h(4,4), g(4), step(4), projected(4)
        real(dp) :: cost, candidate, best, damping, base, nan, unit
        real(dp), allocatable :: r(:), trial(:), j(:,:)
        logical :: ok, converged
        real(dp), parameter :: starts(3) = [0.15_dp,1.4_dp,6.0_dp]

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = ss_fit_result(schwartz_smith_model(nan,nan,nan,nan),nan,nan,qf_invalid,0,.false.)
        if (size(outright) == 0 .or. size(spread) == 0) return
        if (.not. all(ieee_is_finite(outright%volatility)) .or. .not. all(ieee_is_finite(outright%scale))) return
        if (.not. all(ieee_is_finite(spread%price)) .or. .not. all(ieee_is_finite(spread%scale))) return
        if (any(outright%volatility < 0) .or. any(outright%volatility > 100) .or. &
            any(spread%price < 0) .or. any(spread%price > 1.0e12_dp)) return
        if (any(outright%scale < 1.0e-12_dp) .or. any(spread%scale < 1.0e-12_dp)) return
        if (.not. all(ieee_is_finite(spread%market%first_price)) .or. &
            .not. all(ieee_is_finite(spread%market%second_price)) .or. .not. all(ieee_is_finite(spread%strike))) return
        if (any(abs(spread%market%first_price) > 1.0e12_dp) .or. &
            any(abs(spread%market%second_price) > 1.0e12_dp) .or. any(abs(spread%strike) > 1.0e12_dp)) return
        n = size(outright)+size(spread)
        allocate(r(n),trial(n),j(n,4))
        best = huge(1.0_dp)
        base = max(0.01_dp,min(1.0_dp,sum(outright%volatility)/size(outright)))
        do s = 1, 6
            x = [log(starts(1+mod(s-1,3))),log(base),log(0.65_dp*base),merge(-0.45_dp,0.45_dp,s<=3)]
            call residual(x,outright,spread,r,ok)
            if (.not. ok) cycle
            cost = dot_product(r,r)/n
            damping = 0.01_dp
            converged = .false.
            do it = 1, 160
                if (cost <= 1.0e-18_dp) then
                    converged = .true.
                    exit
                end if
                call jacobian(x,outright,spread,r,j,ok)
                if (.not. ok) exit
                a = matmul(transpose(j),j)/n
                g = matmul(r,j)/n
                unit = max(1.0_dp,maxval(abs(a)))
                projected = x-max(lo,min(hi,x-g/unit))
                if (maxval(abs(projected)) < 1.0e-11_dp) then
                    converged = .true.
                    exit
                end if
                h = a/unit
                do k = 1, 4
                    h(k,k) = h(k,k)+damping
                end do
                step = solve4(h,-g/unit)
                step = step/max(1.0_dp,maxval(abs(step)))
                y = max(lo,min(hi,x+step))
                call residual(y,outright,spread,trial,ok)
                if (ok) then
                    candidate = dot_product(trial,trial)/n
                    if (candidate < cost) then
                        x = y
                        r = trial
                        cost = candidate
                        damping = max(1.0e-12_dp,damping*0.25_dp)
                        cycle
                    end if
                end if
                damping = damping*8
                if (damping > 1.0e10_dp) then
                    ! At a noisy least-squares minimum, roundoff can hide any further decrease.
                    converged = maxval(abs(projected)) < 1.0e-8_dp
                    exit
                end if
            end do
            if (cost > best) then
                if (.not. converged .or. out%status == qf_ok .or. cost-best > 1.0e-12_dp*best) cycle
            else if (.not. converged .and. out%status == qf_ok) then
                if (best-cost <= 1.0e-12_dp*cost) cycle
            end if
            best = cost
            out%model = decode(x)
            out%rms = sqrt(cost)
            out%max_residual = maxval(abs(r))
            out%status = merge(qf_ok,qf_no_convergence,converged)
            out%at_bound = any(x-lo<1.0e-6_dp .or. hi-x<1.0e-6_dp)
            call jacobian(x,outright,spread,r,j,ok)
            out%local_rank = 0
            if (ok) out%local_rank = rank4(j)
            if (cost <= 1.0e-18_dp .and. out%local_rank == 4) exit
        end do
        if (best == huge(1.0_dp)) out%status = qf_no_convergence
    end function fit_schwartz_smith
end module qf_schwartz_smith_fit

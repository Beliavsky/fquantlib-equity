! Kirk approximation adapted from QuantLib 1.44 KirkEngine.
! Copyright (C) 2010 Klaus Spanderen; see licenses/quantlib-kirk.txt.
! Bjerksund--Stensland adapted from QuantLib 1.44 BjerksundStenslandSpreadEngine.
! Copyright (C) 2024 Klaus Spanderen; see licenses/quantlib-bjerksund-spread.txt.
module qf_futures_spread
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use qf_equity, only: dp, black_price, qf_call, qf_put, qf_ok, qf_invalid, qf_expired, qf_no_convergence
    use qf_futures_market, only: futures_option_market, futures_option_terms, &
        futures_premium_style, futures_daily_margin
    implicit none
    private
    public :: futures_premium_style, futures_daily_margin, kirk_futures_spread, kirk_futures_spread_strip
    public :: bjerksund_stensland_futures_spread, bjerksund_stensland_futures_spread_strip
    type, public :: futures_spread_market
        integer :: valuation_day, option_expiry_day, first_maturity_day, second_maturity_day, margining
        real(dp) :: first_price, second_price, expiry_discount
    end type futures_spread_market
    type, public :: kirk_spread_result
        real(dp) :: price, effective_stddev
        integer :: status
    end type kirk_spread_result
    type, public :: bjerksund_spread_result
        real(dp) :: price, raw_price, effective_stddev
        logical :: used_intrinsic_floor
        integer :: status
    end type bjerksund_spread_result
    public :: quadrature_futures_spread, quadrature_futures_spread_strip
    ! Pricers on total standard deviations w1, w2 (vol times sqrt(expiry)) for
    ! callers that compute them from a factor model (qf_commodity_options).
    public :: kirk_price, quadrature_spread_value
    type, public :: quadrature_spread_result
        real(dp) :: price, quadrature_error, omitted_tail_bound
        integer :: evaluations, status
    end type quadrature_spread_result
    type :: spread_integrand
        real(dp) :: f1, f2, strike, a, b, residual
        integer :: side
    end type spread_integrand
    real(dp), parameter :: iq_root2 = 1.0_dp/sqrt(2.0_dp), iq_phi0 = 1.0_dp/sqrt(2*acos(-1.0_dp))
contains
    pure elemental subroutine spread_terms(market, vol1, vol2, correlation, df, w1, w2, status)
        type(futures_spread_market), intent(in) :: market
        real(dp), intent(in) :: vol1, vol2, correlation
        real(dp), intent(out) :: df, w1, w2
        integer, intent(out) :: status
        type(futures_option_market) :: leg
        real(dp) :: t

        df = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        status = qf_invalid
        if (.not. all(ieee_is_finite([market%first_price, market%second_price, vol1, vol2, correlation]))) return
        if (min(market%first_price, market%second_price) < 1.0e-75_dp) return
        if (max(market%first_price, market%second_price) > 1.0e75_dp) return
        if (min(vol1, vol2) < 0.0_dp .or. max(vol1, vol2) > 1.0e75_dp .or. abs(correlation) > 1.0_dp) return
        if (market%option_expiry_day > market%second_maturity_day) return
        leg = futures_option_market(market%valuation_day, market%option_expiry_day, market%first_maturity_day, &
            market%margining, market%first_price, market%expiry_discount)
        call futures_option_terms(leg, t, df, status)
        if (status == qf_invalid) return
        ! Validate the second date with the same day-range checks as the first.
        leg%futures_maturity_day = market%second_maturity_day
        call futures_option_terms(leg, t, df, status)
        if (status == qf_invalid) return
        if (t < 0.0_dp) then
            df = 0.0_dp
            return
        end if
        w1 = vol1*sqrt(t)
        w2 = vol2*sqrt(t)
        if (max(w1, w2) > 32.0_dp) status = qf_invalid
    end subroutine spread_terms

    pure elemental function kirk_price(first, second, df, w1, w2, correlation, side, strike, status) result(out)
        real(dp), intent(in) :: first, second, df, w1, w2, correlation, strike
        integer, intent(in) :: side, status
        type(kirk_spread_result) :: out
        real(dp) :: adjusted, weighted, width, nan

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = kirk_spread_result(nan, nan, qf_invalid)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. ieee_is_finite(strike)) return
        if (abs(strike) > 1.0e75_dp .or. status == qf_invalid) return
        out%status = status
        if (df == 0.0_dp) return
        if (w1 == 0.0_dp .and. w2 == 0.0_dp) then
            out%price = df*max(0.0_dp, side*((first-second)-strike))
            out%effective_stddev = 0.0_dp
            return
        end if
        out%status = qf_invalid
        adjusted = second + strike
        if (adjusted < 1.0e-100_dp) return
        weighted = (second/adjusted)*w2
        ! Norm form avoids subtraction of nearly equal variances at positive correlation.
        width = hypot(w1-weighted, sqrt(2.0_dp*(1.0_dp-correlation))*sqrt(w1)*sqrt(weighted))
        if (width > 32.0_dp) return
        ! Homogeneity removes the ratio in the QuantLib Black valuation.
        out%price = black_price(side, first, adjusted, df, width)
        if (.not. ieee_is_finite(out%price)) return
        out%effective_stddev = width
        out%status = status
    end function kirk_price

    pure elemental function kirk_futures_spread(market, vol1, vol2, correlation, side, strike) result(out)
        type(futures_spread_market), intent(in) :: market
        real(dp), intent(in) :: vol1, vol2, correlation, strike
        integer, intent(in) :: side
        type(kirk_spread_result) :: out
        real(dp) :: df, w1, w2
        integer :: status

        call spread_terms(market, vol1, vol2, correlation, df, w1, w2, status)
        out = kirk_price(market%first_price, market%second_price, df, w1, w2, correlation, side, strike, status)
    end function kirk_futures_spread

    pure subroutine kirk_futures_spread_strip(market, vol1, vol2, correlation, side, strike, out)
        type(futures_spread_market), intent(in) :: market
        real(dp), intent(in) :: vol1, vol2, correlation, strike(:)
        integer, intent(in) :: side(:)
        type(kirk_spread_result), intent(out) :: out(:)
        real(dp) :: df, w1, w2, nan
        integer :: status

        if (size(side) /= size(strike) .or. size(out) /= size(strike)) then
            nan = ieee_value(0.0_dp, ieee_quiet_nan)
            out = kirk_spread_result(nan, nan, qf_invalid)
            return
        end if
        call spread_terms(market, vol1, vol2, correlation, df, w1, w2, status)
        out = kirk_price(market%first_price, market%second_price, df, w1, w2, correlation, side, strike, status)
    end subroutine kirk_futures_spread_strip

    pure elemental function bjerksund_value(first, second, df, w1, w2, correlation, side, strike, status) result(out)
        real(dp), intent(in) :: first, second, df, w1, w2, correlation, strike
        integer, intent(in) :: side, status
        type(bjerksund_spread_result) :: out
        real(dp), parameter :: invroot2 = 1.0_dp/sqrt(2.0_dp)
        real(dp) :: adjusted, weighted, width, nan, intrinsic, gap, q, a, b, residual
        real(dp) :: m, z, d1, d2, d3, cdf1, cdf2, cdf3, premium, p
        integer :: otm

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = bjerksund_spread_result(nan, nan, nan, .false., qf_invalid)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. ieee_is_finite(strike)) return
        if (abs(strike) > 1.0e75_dp .or. status == qf_invalid) return
        out%status = status
        if (df == 0.0_dp) return
        gap = (first-second)-strike
        intrinsic = max(0.0_dp, side*gap)
        if (w1 == 0.0_dp .and. w2 == 0.0_dp) then
            out = bjerksund_spread_result(df*intrinsic, df*intrinsic, 0.0_dp, .false., status)
            return
        end if
        out%status = qf_invalid
        adjusted = second+strike
        if (adjusted < 1.0e-100_dp) return
        weighted = (second/adjusted)*w2

        ! Orthogonal coordinates for the Gaussian log exercise proxy.
        ! Keep one minus rho explicit when the variance is small.
        q = 1.0_dp-correlation
        residual = sqrt(q*(1.0_dp+correlation))
        a = w1-weighted+q*weighted
        b = -weighted*residual
        width = hypot(a,b)
        if (width > 32.0_dp) return
        if (width == 0.0_dp) then
            ! Deterministic proxy: exercise everyone or no one. At nonzero
            ! strike the true spread can still have time value.
            out = bjerksund_spread_result(df*intrinsic, df*intrinsic, 0.0_dp, .false., status)
            return
        end if
        if (strike == 0.0_dp .or. w2 == 0.0_dp) then
            p = black_price(side, first, adjusted, df, width)
            out = bjerksund_spread_result(p, p, width, .false., status)
            return
        end if

        a = a/width
        b = b/width
        p = (first-adjusted)/max(first,adjusted)
        if (abs(p) < 1.0e-4_dp) then
            m = p*(1+abs(p)*(0.5_dp+abs(p)*(1.0_dp/3+abs(p)*0.25_dp)))
        else
            m = log(first/adjusted)
        end if
        if (abs(m) > 128.0_dp*width) then
            out = bjerksund_spread_result(df*intrinsic, df*intrinsic, width, .false., status)
            return
        end if
        z = m/width
        d1 = z+0.5_dp*width
        ! Changing Gaussian measure to each futures numeraire shifts the
        ! standardized proxy by the projection of that leg's log loading.
        d3 = d1-w1*a
        d2 = d3+w2*(correlation*a+residual*b)
        otm = qf_call
        if (gap > 0.0_dp) otm = qf_put
        cdf1 = 0.5_dp*erfc(-otm*d1*invroot2)
        cdf2 = 0.5_dp*erfc(-otm*d2*invroot2)
        cdf3 = 0.5_dp*erfc(-otm*d3*invroot2)
        premium = otm*(first*cdf1-second*cdf2-strike*cdf3)

        ! The raw formula is a proxy-exercise payoff, which can be worse
        ! than exercising always (ITM) or never (OTM). Expose both results.
        out = bjerksund_spread_result(df*(intrinsic+max(0.0_dp,premium)), df*(intrinsic+premium), &
            width, premium < 0.0_dp, status)
    end function bjerksund_value

    pure elemental function bjerksund_stensland_futures_spread(market, vol1, vol2, correlation, side, strike) result(out)
        type(futures_spread_market), intent(in) :: market
        real(dp), intent(in) :: vol1, vol2, correlation, strike
        integer, intent(in) :: side
        type(bjerksund_spread_result) :: out
        real(dp) :: df, w1, w2
        integer :: status

        call spread_terms(market, vol1, vol2, correlation, df, w1, w2, status)
        out = bjerksund_value(market%first_price, market%second_price, df, w1, w2, correlation, side, strike, status)
    end function bjerksund_stensland_futures_spread

    pure subroutine bjerksund_stensland_futures_spread_strip(market, vol1, vol2, correlation, side, strike, out)
        type(futures_spread_market), intent(in) :: market
        real(dp), intent(in) :: vol1, vol2, correlation, strike(:)
        integer, intent(in) :: side(:)
        type(bjerksund_spread_result), intent(out) :: out(:)
        real(dp) :: df, w1, w2, nan
        integer :: status

        if (size(side) /= size(strike) .or. size(out) /= size(strike)) then
            nan = ieee_value(0.0_dp, ieee_quiet_nan)
            out = bjerksund_spread_result(nan, nan, nan, .false., qf_invalid)
            return
        end if
        call spread_terms(market, vol1, vol2, correlation, df, w1, w2, status)
        out = bjerksund_value(market%first_price, market%second_price, df, w1, w2, correlation, side, strike, status)
    end subroutine bjerksund_stensland_futures_spread_strip

    pure elemental function gaussian_cdf(z) result(p)
        real(dp), intent(in) :: z
        real(dp) :: p
        p = 0.5_dp*erfc(-z*iq_root2)
    end function gaussian_cdf

    pure elemental subroutine conditional_forwards(c, z, f, k)
        type(spread_integrand), intent(in) :: c
        real(dp), intent(in) :: z
        real(dp), intent(out) :: f, k
        f = c%f1*exp(c%a*(z-0.5_dp*c%a))
        k = c%f2*exp(c%b*(z-0.5_dp*c%b))+c%strike
    end subroutine conditional_forwards

    pure elemental function conditional_log_ratio(c, z) result(x)
        type(spread_integrand), intent(in) :: c
        real(dp), intent(in) :: z
        real(dp) :: x, f, k, d
        call conditional_forwards(c,z,f,k)
        d = (f-k)/max(f,k)
        if (abs(d) < 1.0e-4_dp) then
            x = d*(1+abs(d)*(0.5_dp+abs(d)*(1.0_dp/3+abs(d)*0.25_dp)))
        else
            x = log(f/k)
        end if
    end function conditional_log_ratio

    pure elemental function evaluate_spread(c, z) result(y)
        type(spread_integrand), intent(in) :: c
        real(dp), intent(in) :: z
        real(dp) :: y, f, k, s, g
        call conditional_forwards(c,z,f,k)
        s = max(f,k)
        if (c%residual == 0.0_dp .or. min(f,k)/s < 1.0e-100_dp) then
            ! The latter case is beyond 35 standard deviations even at the
            ! six-standard-deviation domain cap for the conditional width.
            g = max(0.0_dp,c%side*(f-k))
        else
            g = s*black_price(c%side,f/s,k/s,1.0_dp,c%residual)
        end if
        y = iq_phi0*exp(-0.5_dp*z*z)*g
    end function evaluate_spread

    pure subroutine spread_panel(c, lo, hi, val, err)
        type(spread_integrand), intent(in) :: c
        real(dp), intent(in) :: lo, hi
        real(dp), intent(out) :: val, err
        real(dp), parameter :: x(7) = [0.991455371120812639_dp,0.949107912342758525_dp, &
            0.864864423359769073_dp,0.741531185599394440_dp,0.586087235467691130_dp, &
            0.405845151377397167_dp,0.207784955007898468_dp]
        real(dp), parameter :: wk(8) = [0.022935322010529225_dp,0.063092092629978553_dp, &
            0.104790010322250184_dp,0.140653259715525919_dp,0.169004726639267903_dp, &
            0.190350578064785410_dp,0.204432940075298893_dp,0.209482141084727828_dp]
        real(dp), parameter :: wg(4) = [0.129484966168869693_dp,0.279705391489276668_dp, &
            0.381830050505118945_dp,0.417959183673469388_dp]
        real(dp) :: center, half, v0, pair, k, g
        integer :: i
        half = (hi-lo)/2
        center = lo+half
        v0 = evaluate_spread(c,center)
        k = wk(8)*v0
        g = wg(4)*v0
        do i = 1,7
            pair = evaluate_spread(c,center-half*x(i))+evaluate_spread(c,center+half*x(i))
            k = k+wk(i)*pair
            if (mod(i,2) == 0) g = g+wg(i/2)*pair
        end do
        val = half*k
        err = max(half*abs(k-g), 8*epsilon(1.0_dp)*val)
    end subroutine spread_panel

    pure recursive subroutine adaptive_spread(c, lo, hi, tol, depth, val, err, n)
        type(spread_integrand), intent(in) :: c
        real(dp), intent(in) :: lo, hi, tol
        integer, intent(in) :: depth
        real(dp), intent(out) :: val, err
        integer, intent(out) :: n
        real(dp) :: a, b, ea, eb, midpoint
        integer :: na, nb

        call spread_panel(c,lo,hi,val,err)
        n = 15
        ! At the attainable roundoff floor there is no useful subdivision.
        if (err <= max(tol,16*epsilon(1.0_dp)*val) .or. depth == 0) return
        midpoint = lo+(hi-lo)/2
        call adaptive_spread(c,lo,midpoint,tol/2,depth-1,a,ea,na)
        call adaptive_spread(c,midpoint,hi,tol/2,depth-1,b,eb,nb)
        val = a+b
        err = ea+eb
        n = n+na+nb
    end subroutine adaptive_spread

    pure function log_ratio_crossing(c, lo, hi, level) result(z)
        type(spread_integrand), intent(in) :: c
        real(dp), intent(in) :: lo, hi, level
        real(dp) :: z, l, r, fleft, fmid
        integer :: i
        l = lo
        r = hi
        fleft = conditional_log_ratio(c,l)-level
        do i = 1,55
            z = l+(r-l)/2
            fmid = conditional_log_ratio(c,z)-level
            if (fmid == 0.0_dp .or. z == l .or. z == r) return
            if ((fmid > 0.0_dp) .eqv. (fleft > 0.0_dp)) then
                l = z
            else
                r = z
            end if
        end do
        z = l+(r-l)/2
    end function log_ratio_crossing

    pure subroutine spread_breakpoints(c, limit, nodes, n)
        type(spread_integrand), intent(in) :: c
        real(dp), intent(in) :: limit
        real(dp), intent(out) :: nodes(64)
        integer, intent(out) :: n
        real(dp) :: anchor(3), z, a, b, fa, fb, step, level
        integer :: na, j, k, i, ngrid

        ! For K>0 the conditional log ratio is concave. Its derivative
        ! decreases from a to a-b; a stationary point splits the two roots.
        na = 2
        anchor(1:2) = [-limit,limit]
        if (c%strike > 0.0_dp .and. c%a > 0.0_dp .and. c%a < c%b) then
            z = log(c%strike)-log(c%f2)+0.5_dp*c%b*c%b+log(c%a)-log(c%b-c%a)
            if (abs(z) < limit*c%b) then
                z = z/c%b
                na = 3
                anchor(2:3) = [z,limit]
            end if
        end if
        ngrid = ceiling(2*limit)
        step = 2*limit/ngrid
        n = ngrid+1
        nodes(1:n) = [(min(limit,-limit+j*step),j=0,ngrid)]
        nodes(n) = limit
        if (na == 3) then
            n = n+1
            nodes(n) = anchor(2)
        end if
        do j = 1,na-1
            a = anchor(j)
            b = anchor(j+1)
            fa = conditional_log_ratio(c,a)
            fb = conditional_log_ratio(c,b)
            do k = -1,1
                if (c%residual == 0.0_dp .and. k /= 0) cycle
                level = k*8*c%residual
                if (min(fa,fb) < level .and. max(fa,fb) > level) then
                    n = n+1
                    nodes(n) = log_ratio_crossing(c,a,b,level)
                end if
            end do
        end do
        do i = 2,n
            z = nodes(i)
            j = i-1
            do while (j >= 1)
                if (nodes(j) <= z) exit
                nodes(j+1) = nodes(j)
                j = j-1
            end do
            nodes(j+1) = z
        end do
    end subroutine spread_breakpoints

    pure elemental function quadrature_spread_value(first, second, df, w1, w2, rho, side, strike, status, &
        absolute_tolerance) result(out)
        real(dp), intent(in) :: first, second, df, w1, w2, rho, strike
        integer, intent(in) :: side, status
        real(dp), intent(in), optional :: absolute_tolerance
        type(quadrature_spread_result) :: out
        type(spread_integrand) :: c
        real(dp) :: nan, gap, size_scale, scale, tol, limit, interior, tail, v, e, width, k, p
        real(dp) :: nodes(64)
        integer :: n, i, n_i, call_put

        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out = quadrature_spread_result(nan,nan,nan,0,qf_invalid)
        if (status == qf_invalid .or. (side /= qf_call .and. side /= qf_put)) return
        if (.not. ieee_is_finite(strike)) return
        if (abs(strike) > 1.0e75_dp) return
        if (present(absolute_tolerance)) then
            if (.not. ieee_is_finite(absolute_tolerance)) return
            if (absolute_tolerance <= 0.0_dp) return
        end if
        out%status = status
        if (df == 0.0_dp) return
        gap = (first-second)-strike
        if (w1 == 0.0_dp .and. w2 == 0.0_dp) then
            out = quadrature_spread_result(df*max(0.0_dp,side*gap),0.0_dp,0.0_dp,0,status)
            return
        end if
        if (strike == 0.0_dp .or. w1 == 0.0_dp .or. w2 == 0.0_dp) then
            if (strike == 0.0_dp) then
                width = hypot(w1-w2,sqrt(2.0_dp*(1-rho))*sqrt(w1)*sqrt(w2))
                p = black_price(side,first,second,df,width)
            else if (w1 == 0.0_dp) then
                k = first-strike
                p = df*max(0.0_dp,side*gap)
                if (k > 0.0_dp) p = black_price(-side,second,k,df,w2)
            else
                k = second+strike
                p = df*max(0.0_dp,side*gap)
                if (k > 0.0_dp) p = black_price(side,first,k,df,w1)
            end if
            out = quadrature_spread_result(p,0.0_dp,0.0_dp,0,status)
            if (.not. ieee_is_finite(p)) out%status = qf_invalid
            return
        end if
        out%status = qf_invalid
        if (max(w1,w2) > 6.0_dp) return
        size_scale = max(first,second,abs(strike))
        scale = df*size_scale
        tol = 1.0e-12_dp
        if (present(absolute_tolerance)) then
            ! Avoid overflow when expressing tolerance in dimensionless units.
            tol = min(1.0_dp,min(absolute_tolerance,scale)/scale)
        end if
        call_put = qf_call
        if (gap > 0.0_dp) call_put = qf_put
        if (strike >= 0.0_dp) then
            c = spread_integrand(first/size_scale,second/size_scale,strike/size_scale,rho*w1,w2, &
                w1*sqrt((1-rho)*(1+rho)),call_put)
        else
            ! Pointwise identity: exchange the legs and call/put for K < 0.
            c = spread_integrand(second/size_scale,first/size_scale,-strike/size_scale,rho*w2,w1, &
                w2*sqrt((1-rho)*(1+rho)),-call_put)
        end if
        limit = max(abs(c%a),c%b)+14.0_dp
        if (c%side == qf_call) then
            tail = c%f1*(gaussian_cdf(-limit-c%a)+gaussian_cdf(c%a-limit))
        else
            tail = c%f2*(gaussian_cdf(-limit-c%b)+gaussian_cdf(c%b-limit)) + 2*c%strike*gaussian_cdf(-limit)
        end if
        call spread_breakpoints(c,limit,nodes,n)
        p = 0.0_dp
        interior = 0.0_dp
        do i = 2,n
            if (nodes(i) <= nodes(i-1)) cycle
            call adaptive_spread(c,nodes(i-1),nodes(i),max(tol-tail,1.0e-16_dp)/(n-1),12,v,e,n_i)
            p = p+v
            interior = interior+e
            out%evaluations = out%evaluations+n_i
        end do
        out%price = scale*p+df*max(0.0_dp,side*gap)
        out%quadrature_error = scale*interior
        out%omitted_tail_bound = scale*tail
        out%status = qf_ok
        if (interior+tail > tol) out%status = qf_no_convergence
    end function quadrature_spread_value

    pure elemental function quadrature_futures_spread(market, vol1, vol2, correlation, side, strike, &
        absolute_tolerance) result(out)
        type(futures_spread_market), intent(in) :: market
        real(dp), intent(in) :: vol1, vol2, correlation, strike
        integer, intent(in) :: side
        real(dp), intent(in), optional :: absolute_tolerance
        type(quadrature_spread_result) :: out
        real(dp) :: df, w1, w2
        integer :: status
        call spread_terms(market,vol1,vol2,correlation,df,w1,w2,status)
        out = quadrature_spread_value(market%first_price,market%second_price,df,w1,w2,correlation,side,strike, &
            status,absolute_tolerance)
    end function quadrature_futures_spread

    pure subroutine quadrature_futures_spread_strip(market, vol1, vol2, correlation, side, strike, out, absolute_tolerance)
        type(futures_spread_market), intent(in) :: market
        real(dp), intent(in) :: vol1, vol2, correlation, strike(:)
        integer, intent(in) :: side(:)
        type(quadrature_spread_result), intent(out) :: out(:)
        real(dp), intent(in), optional :: absolute_tolerance
        real(dp) :: df, w1, w2, nan
        integer :: status
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) then
            nan = ieee_value(0.0_dp,ieee_quiet_nan)
            out = quadrature_spread_result(nan,nan,nan,0,qf_invalid)
            return
        end if
        call spread_terms(market,vol1,vol2,correlation,df,w1,w2,status)
        out = quadrature_spread_value(market%first_price,market%second_price,df,w1,w2,correlation,side,strike, &
            status,absolute_tolerance)
    end subroutine quadrature_futures_spread_strip
end module qf_futures_spread

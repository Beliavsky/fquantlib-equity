! Options on a VIX futures ETN such as VXX, priced in the same model as VIX
! futures and options (qf_vix_two_factor).
!
! The index. VXX tracks the S&P 500 VIX Short-Term Futures Index Total
! Return less an investor fee. The index holds the first and second monthly
! VIX futures in contract proportions (w, 1 - w): a roll period runs from
! the business day before one monthly expiry, B_a, to the business day
! before the next, B_{a+1}; at the close of day d in [B_a, B_{a+1}) the
! weights are
!   w = dr/dt,  dt = business days in (B_a, B_{a+1}],  dr = business days in (d, B_{a+1}],
! on the contracts expiring after B_a and after B_{a+1} (so the contract
! about to expire is never held). The daily excess return is
!   ER_{d+1}/ER_d = (w F1_{d+1} + (1 - w) F2_{d+1}) / (w F1_d + (1 - w) F2_d),
! the total return adds Treasury-bill interest, and the ETN loses its fee:
!   VXX_d = VXX_0 * ER_d/ER_0 * exp((r - q) t_d),
! where q is the fee plus the cost of borrowing the ETN (the yield the
! option market's put-call parity implies). Under the pricing measure each
! future is a martingale, so ER is one too and the VXX forward is
! VXX_0 exp((r - q) T): the steady decay of VXX in contango is a real-world
! risk premium, and enters option prices only through today's curve.
!
! Pricing. Paths of the two factors on the business-day grid (NIG
! increments drawn as normal mixtures with inverse Gaussian variances,
! Michael-Schucany-Haas), the futures in closed form on each day, VXX by the
! index recursion. European options use ER_T, whose mean is 1, as a control
! variate; American options use Longstaff-Schwartz with exercise at each
! close, continuation regressed on (1, S, S^2, y1, y2) on separate training
! paths, then applied to fresh paths (a low-biased estimate, floored at the
! European value on the same paths).
module qf_vxx
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_call, qf_put
    use qf_mc_random, only: counter_normal, counter_uniform
    use qf_vix_two_factor
    implicit none
    private

    ! Weights held from the close of grid day k to the next close.
    type, public :: vxx_schedule
        integer, allocatable :: first(:), second(:)      ! future indices, 0:n-1
        real(dp), allocatable :: weight(:)               ! contract proportion of the first, 0:n-1
        integer :: last = -1                             ! last grid index the schedule covers
        integer :: status = qf_invalid
    end type vxx_schedule

    ! Simulated paths at grid days 0..steps.
    type, public :: vxx_paths
        real(dp), allocatable :: vxx(:, :)               ! (0:steps, paths)
        real(dp), allocatable :: er(:, :)                ! excess-return index, ER_0 = 1
        real(dp), allocatable :: y1(:, :), y2(:, :)
        integer :: steps = 0, status = qf_invalid
    end type vxx_paths

    type, public :: vxx_option_result
        real(dp) :: price = 0, standard_error = 0        ! discounted
        real(dp) :: european = 0, european_se = 0        ! the European value on the same pricing paths
        integer :: status = qf_invalid
    end type vxx_option_result

    public :: vxx_standard_schedule, vxx_simulate, vxx_european, vxx_american, vxx_black_vol
contains
    ! The index schedule on the market's grid, as far as the listed futures allow.
    function vxx_standard_schedule(mk) result(s)
        type(vix2_market), intent(in) :: mk
        type(vxx_schedule) :: s
        integer, allocatable :: bnd(:)
        integer :: k, a, d, dt, dr

        s%status = qf_invalid
        if (mk%status /= qf_ok .or. mk%n < 1) return
        allocate(s%first(0:mk%n-1), s%second(0:mk%n-1), s%weight(0:mk%n-1))
        ! roll boundaries: B_0 for the previous expiry, B_a for future a
        allocate(bnd(0:mk%m))
        bnd(0) = vx_previous_business_day(mk%previous_expiry, mk%holidays)
        do a = 1, mk%m
            bnd(a) = vx_previous_business_day(mk%day(mk%expiry(a)), mk%holidays)
        end do
        s%last = -1
        do k = 0, mk%n - 1
            d = mk%day(k)
            a = -1
            do dt = 0, mk%m - 1
                if (bnd(dt) <= d .and. d < bnd(dt+1)) then
                    a = dt
                    exit
                end if
            end do
            if (a < 0 .or. a + 2 > mk%m) exit
            dt = vx_business_days_between(bnd(a), bnd(a+1), mk%holidays)
            dr = vx_business_days_between(d, bnd(a+1), mk%holidays)
            s%first(k) = a + 1
            s%second(k) = a + 2
            s%weight(k) = real(dr, dp)/dt
            s%last = k + 1
        end do
        if (s%last < 1) return
        s%status = qf_ok
    end function vxx_standard_schedule

    ! Paths to grid day steps (<= schedule%last). Driver increments over a
    ! step of D years: Brownian sigma sqrt(D) Z, or NIG(alpha, beta, delta D, m D).
    function vxx_simulate(p, mk, tb, sch, vxx0, rate, carry, steps, paths, seed) result(out)
        type(vix2_model), intent(in) :: p
        type(vix2_market), intent(in) :: mk
        type(vix2_tables), intent(in) :: tb
        type(vxx_schedule), intent(in) :: sch
        real(dp), intent(in) :: vxx0, rate, carry
        integer, intent(in) :: steps, paths
        integer(int64), intent(in) :: seed
        type(vxx_paths) :: out
        real(dp) :: y1, y2, d, l1, l2, f1, f2, g1, g2, w, er
        integer :: i, k
        integer(int64) :: idx

        out%status = qf_invalid
        if (tb%status /= qf_ok .or. sch%status /= qf_ok) return
        if (steps < 1 .or. steps > sch%last .or. paths < 2 .or. .not. (vxx0 > 0)) return
        out%steps = steps
        allocate(out%vxx(0:steps, paths), out%er(0:steps, paths), out%y1(0:steps, paths), out%y2(0:steps, paths))
        do i = 1, paths
            y1 = 0
            y2 = 0
            er = 1
            out%vxx(0, i) = vxx0
            out%er(0, i) = 1
            out%y1(0, i) = 0
            out%y2(0, i) = 0
            do k = 0, steps - 1
                w = sch%weight(k)
                f1 = vix2_future(p, mk, tb, sch%first(k), k, y1, y2)
                f2 = vix2_future(p, mk, tb, sch%second(k), k, y1, y2)
                d = mk%t(k+1) - mk%t(k)
                idx = 6_int64*(int(i - 1, int64)*steps + k)
                l1 = draw(p%alpha1, p%beta1, p%sigma1, d, idx, seed)
                l2 = draw(p%alpha2, p%beta2, p%sigma2, d, idx + 3, seed)
                y1 = exp(-p%kappa1*d)*y1 + exp(-0.5_dp*p%kappa1*d)*l1
                y2 = exp(-p%kappa2*d)*y2 + exp(-0.5_dp*p%kappa2*d)*(p%lambda*l1 + l2)
                g1 = vix2_future(p, mk, tb, sch%first(k), k + 1, y1, y2)
                g2 = vix2_future(p, mk, tb, sch%second(k), k + 1, y1, y2)
                er = er*(w*g1 + (1 - w)*g2)/(w*f1 + (1 - w)*f2)
                out%er(k+1, i) = er
                out%vxx(k+1, i) = vxx0*er*exp((rate - carry)*mk%t(k+1))
                out%y1(k+1, i) = y1
                out%y2(k+1, i) = y2
            end do
        end do
        out%status = qf_ok
    end function vxx_simulate

    ! One driver increment over d years, from three counters at idx.
    real(dp) function draw(al, be, sg, d, idx, seed) result(x)
        real(dp), intent(in) :: al, be, sg, d
        integer(int64), intent(in) :: idx, seed
        real(dp) :: gam, delta, mig, lig, z, y, xi, u, v

        if (sg <= 0) then
            x = 0
            return
        end if
        if (al <= 0) then
            x = sg*sqrt(d)*counter_normal(idx, 61_int64, seed)
            return
        end if
        gam = sqrt(al*al - be*be)
        delta = sg*sg*gam**3/(al*al)
        mig = delta*d/gam
        lig = (delta*d)**2
        z = counter_normal(idx, 61_int64, seed)
        y = z*z
        xi = mig + mig*mig*y/(2*lig) - mig/(2*lig)*sqrt(4*mig*lig*y + (mig*y)**2)
        u = counter_uniform(idx + 1, 61_int64, seed)
        v = merge(xi, mig*mig/xi, u <= mig/(mig + xi))
        x = -delta*be/gam*d + be*v + sqrt(v)*counter_normal(idx + 2, 61_int64, seed)
    end function draw

    ! European option expiring at grid day k: discounted price with the
    ! control variate ER_k (mean 1).
    function vxx_european(ps, mk, kind, strike, k, rate) result(out)
        type(vxx_paths), intent(in) :: ps
        type(vix2_market), intent(in) :: mk
        integer, intent(in) :: kind, k
        real(dp), intent(in) :: strike, rate
        type(vxx_option_result) :: out
        real(dp), allocatable :: pay(:), ctl(:)
        real(dp) :: b, mp, mc, n

        out%status = qf_invalid
        if (ps%status /= qf_ok .or. k < 1 .or. k > ps%steps) return
        if (kind == qf_call) then
            pay = max(ps%vxx(k, :) - strike, 0.0_dp)
        else if (kind == qf_put) then
            pay = max(strike - ps%vxx(k, :), 0.0_dp)
        else
            return
        end if
        ctl = ps%er(k, :)
        n = size(pay)
        mp = sum(pay)/n
        mc = sum(ctl)/n
        b = 0
        if (sum((ctl - mc)**2) > 0) b = sum((pay - mp)*(ctl - mc))/sum((ctl - mc)**2)
        pay = pay - b*(ctl - 1)
        mp = sum(pay)/n
        out%price = exp(-rate*mk%t(k))*mp
        out%standard_error = exp(-rate*mk%t(k))*sqrt(sum((pay - mp)**2)/(n - 1)/n)
        out%european = out%price
        out%european_se = out%standard_error
        out%status = qf_ok
    end function vxx_european

    ! American option exercisable at each close up to grid day k: exercise
    ! rule from train, value on price (independent paths).
    function vxx_american(train, price, mk, kind, strike, k, rate) result(out)
        type(vxx_paths), intent(in) :: train, price
        type(vix2_market), intent(in) :: mk
        integer, intent(in) :: kind, k
        real(dp), intent(in) :: strike, rate
        type(vxx_option_result) :: out
        real(dp), allocatable :: coef(:, :), cash(:), when(:), v(:)
        type(vxx_option_result) :: eu
        integer :: np, j, i

        out%status = qf_invalid
        if (train%status /= qf_ok .or. price%status /= qf_ok) return
        if (k < 1 .or. k > min(train%steps, price%steps)) return
        if (kind /= qf_call .and. kind /= qf_put) return
        allocate(coef(5, k-1))
        coef = 0
        ! backward induction on the training paths
        np = size(train%vxx, 2)
        cash = intrinsic(train%vxx(k, :))
        when = spread(mk%t(k), 1, np)
        do j = k - 1, 1, -1
            call regress(train, j, cash*exp(-rate*(when - mk%t(j))), coef(:, j))
            do i = 1, np
                if (intrinsic1(train%vxx(j, i)) > 0) then
                    if (intrinsic1(train%vxx(j, i)) >= continuation(coef(:, j), train, j, i)) then
                        cash(i) = intrinsic1(train%vxx(j, i))
                        when(i) = mk%t(j)
                    end if
                end if
            end do
        end do
        ! forward on the pricing paths
        np = size(price%vxx, 2)
        allocate(v(np))
        do i = 1, np
            v(i) = exp(-rate*mk%t(k))*intrinsic1(price%vxx(k, i))
            do j = 1, k - 1
                if (intrinsic1(price%vxx(j, i)) > 0) then
                    if (intrinsic1(price%vxx(j, i)) >= continuation(coef(:, j), price, j, i)) then
                        v(i) = exp(-rate*mk%t(j))*intrinsic1(price%vxx(j, i))
                        exit
                    end if
                end if
            end do
        end do
        ! exercise at time 0 if worth more
        out%price = max(sum(v)/np, intrinsic1(price%vxx(0, 1)))
        out%standard_error = sqrt(sum((v - sum(v)/np)**2)/(np - 1)/np)
        eu = vxx_european(price, mk, kind, strike, k, rate)
        out%european = eu%price
        out%european_se = eu%standard_error
        ! the exercise rule is suboptimal, so the estimate is low-biased; the
        ! European value is a lower bound
        if (eu%price > out%price) then
            out%price = eu%price
            out%standard_error = eu%standard_error
        end if
        out%status = qf_ok
    contains
        pure elemental real(dp) function intrinsic1(s)
            real(dp), intent(in) :: s

            if (kind == qf_call) then
                intrinsic1 = max(s - strike, 0.0_dp)
            else
                intrinsic1 = max(strike - s, 0.0_dp)
            end if
        end function intrinsic1

        pure function intrinsic(s) result(x)
            real(dp), intent(in) :: s(:)
            real(dp) :: x(size(s))

            x = intrinsic1(s)
        end function intrinsic

        pure real(dp) function continuation(c, ps, j, i)
            real(dp), intent(in) :: c(5)
            type(vxx_paths), intent(in) :: ps
            integer, intent(in) :: j, i
            real(dp) :: s

            s = ps%vxx(j, i)/strike
            continuation = strike*(c(1) + c(2)*s + c(3)*s*s + c(4)*ps%y1(j, i) + c(5)*ps%y2(j, i))
        end function continuation

        ! Least squares of y/strike on (1, S/K, (S/K)^2, y1, y2) over in-the-money paths.
        subroutine regress(ps, j, y, c)
            type(vxx_paths), intent(in) :: ps
            integer, intent(in) :: j
            real(dp), intent(in) :: y(:)
            real(dp), intent(out) :: c(5)
            real(dp) :: a(5, 5), b(5), x(5), w(5, 6), t(6), s
            integer :: q, r, piv

            a = 0
            b = 0
            do q = 1, size(y)
                if (intrinsic1(ps%vxx(j, q)) <= 0) cycle
                s = ps%vxx(j, q)/strike
                x = [1.0_dp, s, s*s, ps%y1(j, q), ps%y2(j, q)]
                do r = 1, 5
                    a(:, r) = a(:, r) + x*x(r)
                end do
                b = b + x*y(q)/strike
            end do
            c = 0
            if (a(1, 1) < 10) return
            do r = 1, 5
                a(r, r) = a(r, r)*(1 + 1.0e-10_dp) + 1.0e-12_dp
            end do
            w(:, 1:5) = a
            w(:, 6) = b
            do r = 1, 5
                piv = maxloc(abs(w(r:, r)), 1) + r - 1
                t = w(r, :)
                w(r, :) = w(piv, :)
                w(piv, :) = t
                if (abs(w(r, r)) < 1.0e-300_dp) return
                do q = r + 1, 5
                    w(q, :) = w(q, :) - w(q, r)/w(r, r)*w(r, :)
                end do
            end do
            do r = 5, 1, -1
                c(r) = (w(r, 6) - sum(w(r, r+1:5)*c(r+1:5)))/w(r, r)
            end do
        end subroutine regress
    end function vxx_american

    ! Black-Scholes implied volatility of a discounted VXX option price with
    ! spot s, rate r, yield q, years tau; NaN outside the bounds.
    pure real(dp) function vxx_black_vol(kind, price, s, strike, rate, q, tau) result(vol)
        integer, intent(in) :: kind
        real(dp), intent(in) :: price, s, strike, rate, q, tau
        real(dp) :: f, c, lo, hi, mid, df
        integer :: it

        vol = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. (tau > 0 .and. s > 0 .and. strike > 0)) return
        df = exp(-rate*tau)
        f = s*exp((rate - q)*tau)
        c = price/df
        if (kind == qf_put) c = c + f - strike
        if (.not. (c > max(f - strike, 0.0_dp) .and. c < f)) return
        lo = 0
        hi = 1
        do while (black(hi) < c)
            hi = 2*hi
            if (hi > 1.0e3_dp) return
        end do
        do it = 1, 200
            mid = 0.5_dp*(lo + hi)
            if (black(mid) < c) then
                lo = mid
            else
                hi = mid
            end if
            if (hi - lo < 1.0e-12_dp*hi) exit
        end do
        vol = 0.5_dp*(lo + hi)/sqrt(tau)
    contains
        pure real(dp) function black(sd)
            real(dp), intent(in) :: sd
            real(dp) :: d1

            if (sd <= 0) then
                black = max(f - strike, 0.0_dp)
            else
                d1 = (log(f/strike) + 0.5_dp*sd*sd)/sd
                black = f*0.5_dp*erfc(-d1/sqrt(2.0_dp)) - strike*0.5_dp*erfc(-(d1 - sd)/sqrt(2.0_dp))
            end if
        end function black
    end function vxx_black_vol
end module qf_vxx

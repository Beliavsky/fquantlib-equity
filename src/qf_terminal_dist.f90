! European options when the terminal price, or its logarithm, has a fixed
! distribution: normal, Student t, logistic, hyperbolic secant or generalized
! error (GED) on the price, and the same shapes on the log price (lognormal,
! log-logistic, log hyperbolic secant, log GED). Each family can be made
! skewed by Fernandez-Steel two-piece scaling with skew gamma > 0 (gamma = 1
! symmetric, gamma > 1 a longer right tail).
!
! The terminal price is S = max(X, 0) with X = loc + scale*Z on the price
! (mass below zero sits at zero, as in vivek-v-rao/Non-lognormal-option-pricing),
! or S = exp(loc + scale*Z) on the log price, Z standard in the scipy sense:
!   normal; Student t with nu = shape; logistic, G(z) = 1/(1 + exp(-z));
!   hyperbolic secant, G(z) = (2/pi) atan(exp(z)); GED with power p = shape,
!   density p/(2 Gamma(1/p)) exp(-|z|^p).
! Calls and puts are closed forms in the stop-loss transform
! H(z) = E[(Z - z)+] (price families) and the tilted tail
! T(s, k) = E[exp(sZ); Z > k] (log families), through erfc, the incomplete
! beta and gamma ratios and the inverse tangent integral Ti2; only the log GED,
! and a log-logistic or log hyperbolic secant tilt below -1 (strong left skew),
! use adaptive Gauss-Kronrod quadrature. td_fit fits one expiry's quotes with
! the mean held at the forward.
!
! log_t_ged joins two kernels at the mode of the log price: a Student t (nu =
! shape) on the left and a GED (p = shape2) on the right, continuous at 0,
!   f(z) = k exp(lt(gamma z) - lt(0)), z < 0;  k exp(lG(z/gamma) - lG(0)), z >= 0,
! so the right tail of the log price decays as exp(-|z/gamma|^p): p > 1, or
! p = 1 with scale*gamma < 1 (a power tail of the price), keeps the mean finite
! without truncation, and p -> infinity approaches a hard cap.
module qf_terminal_dist
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, iv_result, bsm_implied_vol
    use qf_gamma_probability, only: gamma_pair
    use qf_brent, only: brent
    implicit none
    private
    integer, parameter, public :: td_normal = 1, td_student = 2, td_logistic = 3, td_sech = 4, td_ged = 5, &
        td_lognormal = 6, td_loglogistic = 7, td_logsech = 8, td_logged = 9, td_logstudent = 10, &
        td_logtged = 11, td_families = 11
    ! upper: right truncation of Z (log families only), Z conditioned on Z <= upper;
    ! huge (the default) for none. The log Student t needs it. shape2: the
    ! right-tail GED power of log_t_ged (unused otherwise).
    type, public :: terminal_dist
        integer :: family = td_normal
        real(dp) :: loc = 0, scale = 1, shape = 0, skew = 1, upper = huge(1.0_dp), shape2 = 0
    end type terminal_dist
    ! the standard two-piece Z: kernel bl (shape shl) left of 0 with weight wl,
    ! kernel br (shape shr) right of 0 with weight wr; density
    ! wl g_bl(g z) for z < 0 and wr g_br(z/g) for z >= 0
    type :: zspec
        integer :: bl = 1, br = 1
        real(dp) :: shl = 0, shr = 0, g = 1, wl = 1, wr = 1
    end type zspec
    type, public :: td_slice
        real(dp) :: maturity = 0, rate = 0, forward = 0
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)
    end type td_slice
    type, public :: td_fit_result
        type(terminal_dist) :: dist
        real(dp) :: rmse_vol = huge(1.0_dp), rmse_price = huge(1.0_dp)
        integer :: evaluations = 0, status = 1
    end type td_fit_result
    public :: td_name, td_family, td_is_log, td_has_shape, td_valid
    public :: td_mean, td_call, td_put, td_price, td_prob_above, td_cdf, td_pdf, td_quantile
    public :: td_with_mean, td_from_moments, td_moments, td_std_moments, td_fit, td_ti2
    real(dp), parameter :: pi = acos(-1.0_dp), catalan = 0.915965594177219015054603514932_dp
    real(dp), parameter :: big = 1.0e300_dp
contains
    pure function td_name(family) result(name)
        integer, intent(in) :: family
        character(len=:), allocatable :: name

        select case (family)
        case (td_normal); name = 'normal'
        case (td_student); name = 'student_t'
        case (td_logistic); name = 'logistic'
        case (td_sech); name = 'hyperbolic_secant'
        case (td_ged); name = 'ged'
        case (td_lognormal); name = 'lognormal'
        case (td_loglogistic); name = 'log_logistic'
        case (td_logsech); name = 'log_hyperbolic_secant'
        case (td_logged); name = 'log_ged'
        case (td_logstudent); name = 'log_student_t'
        case (td_logtged); name = 'log_t_ged'
        case default; name = 'unknown'
        end select
    end function td_name

    ! Family code from its name (td_name), 0 if unknown.
    pure integer function td_family(name) result(family)
        character(*), intent(in) :: name

        do family = 1, td_families
            if (td_name(family) == trim(adjustl(name))) return
        end do
        family = 0
    end function td_family

    pure logical function td_is_log(family)
        integer, intent(in) :: family
        td_is_log = family >= td_lognormal
    end function td_is_log

    pure logical function td_has_shape(family)
        integer, intent(in) :: family
        td_has_shape = any(family == [td_student, td_ged, td_logged, td_logstudent, td_logtged])
    end function td_has_shape

    pure integer function base_of(family)
        integer, intent(in) :: family
        integer, parameter :: map(td_families) = [1, 2, 3, 4, 5, 1, 3, 4, 5, 2, 2]
        base_of = map(family)
    end function base_of

    ! Parameters admissible and the mean finite: Student t nu > 1; GED p > 0;
    ! untruncated: log GED p > 1, log-logistic and log hyperbolic secant
    ! scale*skew < 1, no log Student t, log_t_ged p >= 1 (p = 1 with
    ! scale*skew < 1); truncated (log families): nu, p > 0.
    pure logical function td_valid(d)
        type(terminal_dist), intent(in) :: d

        td_valid = .false.
        if (d%family < 1 .or. d%family > td_families) return
        if (.not. all(ieee_is_finite([d%loc, d%scale, d%shape, d%skew, d%shape2]))) return
        if (d%scale <= 0 .or. d%skew <= 0 .or. ieee_is_nan_(d%upper)) return
        if (d%upper < big .and. .not. td_is_log(d%family)) return
        if (truncated(d)) then
            if (td_has_shape(d%family) .and. d%shape <= 0) return
            if (d%family == td_logtged .and. d%shape2 <= 0) return
        else
            select case (d%family)
            case (td_student); if (d%shape <= 1) return
            case (td_ged); if (d%shape <= 0) return
            case (td_logged); if (d%shape <= 1) return
            case (td_loglogistic, td_logsech); if (d%scale*d%skew >= 1) return
            case (td_logstudent); return
            case (td_logtged)
                if (d%shape <= 0 .or. d%shape2 < 1) return
                if (d%shape2 == 1 .and. d%scale*d%skew >= 1) return
            end select
        end if
        td_valid = .true.
    end function td_valid

    pure logical function truncated(d)
        type(terminal_dist), intent(in) :: d
        truncated = d%upper < big
    end function truncated

    pure logical function ieee_is_nan_(x)
        real(dp), intent(in) :: x
        ieee_is_nan_ = x /= x
    end function ieee_is_nan_

    ! ---------------------------------------------------------------- symmetric standard Z

    ! log density of the symmetric standard Z
    pure elemental real(dp) function zlpdf(b, sh, z) result(f)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, z
        real(dp) :: a

        a = abs(z)
        select case (b)
        case (1); f = -0.5_dp*z*z - 0.5_dp*log(2*pi)
        case (2); f = log_gamma(0.5_dp*(sh + 1)) - log_gamma(0.5_dp*sh) - 0.5_dp*log(sh*pi) &
                      - 0.5_dp*(sh + 1)*lg1p(z*z/sh)
        case (3); f = -a - 2*lg1p(exp(-a))
        case (4); f = -log(pi) - a - lg1p(exp(-2*a)) + log(2.0_dp)
        case default; f = log(sh/2) - log_gamma(1/sh) - a**sh
        end select
    end function zlpdf

    ! P(Z > z)
    pure elemental real(dp) function zq(b, sh, z) result(q)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, z
        real(dp) :: t, p, g

        select case (b)
        case (1); q = 0.5_dp*erfc(z/sqrt(2.0_dp))
        case (2)
            t = 0.5_dp*betai(0.5_dp*sh, 0.5_dp, sh/(sh + z*z))
            q = merge(t, 1 - t, z >= 0)
        case (3)
            if (z > 0) then
                q = exp(-z)/(1 + exp(-z))
            else
                q = 1/(1 + exp(z))
            end if
        case (4); q = 2/pi*atan(exp(-z))
        case default
            call gamma_pair(1/sh, abs(z)**sh, p, g)
            q = merge(0.5_dp*g, 1 - 0.5_dp*g, z >= 0)
        end select
    end function zq

    ! stop-loss transform H(z) = E[(Z - z)+]; H(z) = H(-z) - z by symmetry
    pure elemental real(dp) function zh(b, sh, z) result(h)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, z
        real(dp) :: a, p1, q1, p2, q2

        a = abs(z)
        select case (b)
        case (1); h = exp(zlpdf(1, sh, a)) - a*zq(1, sh, a)
        case (2); h = (sh + a*a)/(sh - 1)*exp(zlpdf(2, sh, a)) - a*zq(2, sh, a)
        case (3); h = lg1p(exp(-a))
        case (4); h = 2/pi*td_ti2(exp(-a))
        case default
            call gamma_pair(1/sh, a**sh, p1, q1)
            call gamma_pair(2/sh, a**sh, p2, q2)
            h = exp(log_gamma(2/sh) - log_gamma(1/sh))*0.5_dp*q2 - a*0.5_dp*q1
        end select
        h = max(h, 0.0_dp)
        if (z < 0) h = h - z
    end function zh

    ! E[Z^2] of the symmetric standard Z (huge if infinite)
    pure real(dp) function zm2(b, sh)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh

        select case (b)
        case (1); zm2 = 1
        case (2); zm2 = merge(sh/(sh - 2), huge(1.0_dp), sh > 2)
        case (3); zm2 = pi**2/3
        case (4); zm2 = pi**2/4
        case default; zm2 = exp(log_gamma(3/sh) - log_gamma(1/sh))
        end select
    end function zm2

    ! tilted tail T(s, k) = E[exp(sZ); Z > k], k <= -big for the whole line;
    ! huge when infinite
    pure real(dp) function zt(b, sh, s, k) result(t)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, s, k
        real(dp) :: x, c

        t = huge(1.0_dp)
        select case (b)
        case (1)
            if (k <= -big) then
                t = exp(0.5_dp*s*s)
            else
                t = exp(0.5_dp*s*s)*zq(1, sh, k - s)
            end if
        case (3, 4)
            if (s >= 1) return
            if (s <= -1) then
                t = tilt_quad(b, sh, s, k)
                return
            end if
            if (b == 3) then
                if (k <= -big) then
                    x = 1
                else
                    x = zq(3, sh, k)
                end if
                c = 1
                if (s /= 0) c = pi*s/sin(pi*s)
                t = c*betai(1 - s, 1 + s, x)
            else
                if (k <= -big) then
                    x = 1
                else if (k > 0) then
                    x = exp(-2*k)/(1 + exp(-2*k))
                else
                    x = 1/(1 + exp(2*k))
                end if
                t = betai(0.5_dp*(1 - s), 0.5_dp*(1 + s), x)/cos(0.5_dp*pi*s)
            end if
        case (2)
            if (s > 0) return
            if (s == 0) then
                t = 1
                if (k > -big) t = zq(2, sh, k)
            else
                t = tilt_quad(b, sh, s, k)
            end if
        case (5)
            if (sh < 1 .and. s > 0) return
            if (sh == 1 .and. s >= 1) return
            t = tilt_quad(b, sh, s, k)
        case default
            return
        end select
    end function zt

    ! ---------------------------------------------------------------- two-piece skewed Z

    ! Fernandez-Steel: one kernel, weights 2/(g + 1/g)
    pure function spec_fs(b, sh, g) result(z)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, g
        type(zspec) :: z

        z = zspec(b, b, sh, sh, g, 2/(g + 1/g), 2/(g + 1/g))
    end function spec_fs

    ! the standard Z of a family; log_t_ged is continuous at 0
    pure function spec(d) result(z)
        type(terminal_dist), intent(in) :: d
        type(zspec) :: z
        real(dp) :: hl, hr, k

        if (d%family == td_logtged) then
            hl = exp(zlpdf(2, d%shape, 0.0_dp))
            hr = exp(zlpdf(5, d%shape2, 0.0_dp))
            k = 1/(0.5_dp/(d%skew*hl) + 0.5_dp*d%skew/hr)
            z = zspec(2, 5, d%shape, d%shape2, d%skew, k/hl, k/hr)
        else
            z = spec_fs(base_of(d%family), d%shape, d%skew)
        end if
    end function spec

    ! the spec of -Z
    pure function mirror(z) result(m)
        type(zspec), intent(in) :: z
        type(zspec) :: m

        m = zspec(z%br, z%bl, z%shr, z%shl, 1/z%g, z%wr, z%wl)
    end function mirror

    ! P(Z > z)
    pure real(dp) function qg(p, z)
        type(zspec), intent(in) :: p
        real(dp), intent(in) :: z

        if (z >= 0) then
            qg = p%wr*p%g*zq(p%br, p%shr, z/p%g)
        else
            qg = 1 - p%wl/p%g*zq(p%bl, p%shl, -p%g*z)
        end if
    end function qg

    pure real(dp) function lpdfg(p, z)
        type(zspec), intent(in) :: p
        real(dp), intent(in) :: z

        if (z >= 0) then
            lpdfg = log(p%wr) + zlpdf(p%br, p%shr, z/p%g)
        else
            lpdfg = log(p%wl) + zlpdf(p%bl, p%shl, p%g*z)
        end if
    end function lpdfg

    ! E[Zg], Fernandez-Steel
    pure real(dp) function meang(b, sh, g)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, g

        meang = 2/(g + 1/g)*zh(b, sh, 0.0_dp)*(g*g - 1/(g*g))
    end function meang

    ! E[(Zg - z)+], Fernandez-Steel (price families)
    pure real(dp) function hg(b, sh, g, z)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, g, z
        real(dp) :: c

        c = 2/(g + 1/g)
        if (z >= 0) then
            hg = c*g*g*zh(b, sh, z/g)
        else
            hg = meang(b, sh, g) - z + c/(g*g)*zh(b, sh, -g*z)
        end if
    end function hg

    ! E[exp(s Z)]
    pure real(dp) function mg(p, s)
        type(zspec), intent(in) :: p
        real(dp), intent(in) :: s
        real(dp) :: u, l

        mg = huge(1.0_dp)
        u = zt(p%br, p%shr, s*p%g, 0.0_dp)
        l = zt(p%bl, p%shl, -s/p%g, 0.0_dp)
        if (u >= huge(1.0_dp) .or. l >= huge(1.0_dp)) return
        mg = p%wr*p%g*u + p%wl/p%g*l
    end function mg

    ! E[exp(s Z); Z > k]
    pure real(dp) function tg(p, s, k)
        type(zspec), intent(in) :: p
        real(dp), intent(in) :: s, k
        real(dp) :: m, l

        tg = huge(1.0_dp)
        if (k >= 0) then
            m = zt(p%br, p%shr, s*p%g, k/p%g)
            if (m < huge(1.0_dp)) tg = p%wr*p%g*m
        else
            m = mg(p, s)
            l = zt(p%bl, p%shl, -s/p%g, -p%g*k)
            if (m < huge(1.0_dp) .and. l < huge(1.0_dp)) tg = max(m - p%wl/p%g*l, 0.0_dp)
        end if
    end function tg

    ! J(s, a, c) = E[exp(sZ); a < Z <= c] for the symmetric Z, a <= -big and
    ! c >= big for open ends; huge when infinite
    pure real(dp) function zj(b, sh, s, a, c) result(r)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, s, a, c
        real(dp) :: ta, tc, par(4)

        r = 0
        if (c <= a) return
        if (c >= big) then
            r = zt(b, sh, s, a)
            return
        end if
        par = [real(b, dp), sh, s, 0.0_dp]
        if (a <= -big) then  ! E[exp(sZ); Z <= c] = T(-s, -c) by symmetry
            r = zt(b, sh, -s, -c)
            return
        end if
        if (b /= 2) then
            ta = zt(b, sh, s, a)
            tc = zt(b, sh, s, c)
            if (ta < huge(1.0_dp) .and. tc < huge(1.0_dp) .and. b /= 5) then
                r = max(ta - tc, 0.0_dp)
                return
            end if
        end if
        r = gk_finite(1, par, a, c)
    end function zj

    ! E[exp(s Z); k < Z <= u] for the two-piece Z
    pure real(dp) function jg(p, s, k, u) result(r)
        type(zspec), intent(in) :: p
        real(dp), intent(in) :: s, k, u
        real(dp) :: g, lo, hi, part

        g = p%g
        r = 0
        if (u <= k) return
        if (u > 0) then
            lo = max(k, 0.0_dp)
            part = zj(p%br, p%shr, s*g, merge(lo/g, lo, lo > -big), merge(u/g, u, u < big))
            if (part >= huge(1.0_dp)) then
                r = part
                return
            end if
            r = p%wr*g*part
        end if
        if (k < 0) then
            hi = min(u, 0.0_dp)
            lo = -g*hi
            if (k <= -big) then
                part = zj(p%bl, p%shl, -s/g, lo, big)
            else
                part = zj(p%bl, p%shl, -s/g, lo, -g*k)
            end if
            if (part >= huge(1.0_dp)) then
                r = part
                return
            end if
            r = r + p%wl/g*part
        end if
    end function jg

    ! ---------------------------------------------------------------- distribution level

    ! E[exp(s Z)] of a log family's Z, truncated at d%upper if set
    pure real(dp) function lmom(d, s) result(m)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: s
        type(zspec) :: p

        p = spec(d)
        if (truncated(d)) then
            m = jg(p, s, -big, d%upper)
            if (m < huge(1.0_dp)) m = m/(1 - qg(p, d%upper))
        else
            m = mg(p, s)
        end if
    end function lmom

    ! P(Z <= z) of the (possibly truncated) two-piece Z
    pure real(dp) function zcdf(d, z) result(p)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: z
        type(zspec) :: s
        real(dp) :: qu

        s = spec(d)
        if (truncated(d)) then
            p = 1
            if (z >= d%upper) return
            qu = qg(s, d%upper)
            p = 1 - (qg(s, z) - qu)/(1 - qu)
        else
            p = 1 - qg(s, z)
        end if
    end function zcdf

    ! E[S]
    pure real(dp) function td_mean(d) result(m)
        type(terminal_dist), intent(in) :: d
        integer :: b

        m = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. td_valid(d)) return
        b = base_of(d%family)
        if (td_is_log(d%family)) then
            m = lmom(d, d%scale)
            if (m < huge(1.0_dp)) m = exp(d%loc)*m
        else
            m = d%scale*hg(b, d%shape, d%skew, -d%loc/d%scale)
        end if
    end function td_mean

    ! E[(S - K)+], undiscounted
    pure elemental real(dp) function td_call(d, strike) result(c)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: strike
        integer :: b
        real(dp) :: k, t, fu
        type(zspec) :: p

        c = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. td_valid(d) .or. .not. ieee_is_finite(strike)) return
        if (strike <= 0) then
            c = td_mean(d) - strike
            return
        end if
        b = base_of(d%family)
        p = spec(d)
        if (truncated(d)) then
            k = (log(strike) - d%loc)/d%scale
            c = 0
            if (k >= d%upper) return
            t = jg(p, d%scale, k, d%upper)
            fu = qg(p, d%upper)
            c = max((exp(d%loc)*t - strike*(qg(p, k) - fu))/(1 - fu), 0.0_dp)
        else if (td_is_log(d%family)) then
            k = (log(strike) - d%loc)/d%scale
            t = tg(p, d%scale, k)
            if (t >= huge(1.0_dp)) return
            c = max(exp(d%loc)*t - strike*qg(p, k), 0.0_dp)
        else
            c = d%scale*hg(b, d%shape, d%skew, (strike - d%loc)/d%scale)
        end if
    end function td_call

    ! E[(K - S)+], undiscounted; -Z is two-piece with the pieces swapped
    pure elemental real(dp) function td_put(d, strike) result(p)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: strike
        integer :: b
        real(dp) :: k, t, gi, fu
        type(zspec) :: s, sm

        p = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. td_valid(d) .or. .not. ieee_is_finite(strike)) return
        if (strike <= 0) then
            p = 0
            return
        end if
        b = base_of(d%family)
        gi = 1/d%skew
        s = spec(d)
        sm = mirror(s)
        if (truncated(d)) then
            k = (log(strike) - d%loc)/d%scale
            if (k >= d%upper) then
                p = strike - td_mean(d)
                return
            end if
            t = jg(s, d%scale, -big, k)
            fu = qg(s, d%upper)
            p = max((strike*(1 - qg(s, k)) - exp(d%loc)*t)/(1 - fu), 0.0_dp)
        else if (td_is_log(d%family)) then
            k = (log(strike) - d%loc)/d%scale
            t = tg(sm, -d%scale, -k)
            if (t >= huge(1.0_dp)) return
            p = max(strike*qg(sm, -k) - exp(d%loc)*t, 0.0_dp)
        else
            p = d%scale*(hg(b, d%shape, gi, -(strike - d%loc)/d%scale) - hg(b, d%shape, gi, d%loc/d%scale))
            p = max(p, 0.0_dp)
        end if
    end function td_put

    ! present value of calls (side 1) and puts (side -1)
    pure elemental real(dp) function td_price(side, d, strike, discount) result(v)
        integer, intent(in) :: side
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: strike, discount

        if (side == qf_call) then
            v = discount*td_call(d, strike)
        else if (side == qf_put) then
            v = discount*td_put(d, strike)
        else
            v = ieee_value(0.0_dp, ieee_quiet_nan)
        end if
    end function td_price

    ! P(S > x)
    pure elemental real(dp) function td_prob_above(d, x) result(q)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: x

        q = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. td_valid(d)) return
        if (x < 0) then
            q = 1
        else if (td_is_log(d%family)) then
            q = 1
            if (x > 0) q = 1 - zcdf(d, (log(x) - d%loc)/d%scale)
        else
            q = qg(spec(d), (x - d%loc)/d%scale)
        end if
    end function td_prob_above

    ! P(S <= x), including the mass at zero of the price families
    pure elemental real(dp) function td_cdf(d, x) result(p)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: x
        p = 1 - td_prob_above(d, x)
    end function td_cdf

    ! density of S at x > 0 (the mass at zero excluded)
    pure elemental real(dp) function td_pdf(d, x) result(f)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: x
        integer :: b
        real(dp) :: z

        f = 0
        if (.not. td_valid(d) .or. x <= 0) return
        b = base_of(d%family)
        if (td_is_log(d%family)) then
            z = (log(x) - d%loc)/d%scale
            if (z > d%upper) return
            f = exp(lpdfg(spec(d), z))/(d%scale*x)
            if (truncated(d)) f = f/(1 - qg(spec(d), d%upper))
        else
            f = exp(lpdfg(spec(d), (x - d%loc)/d%scale))/d%scale
        end if
    end function td_pdf

    ! smallest x with P(S <= x) >= p (0 inside the mass at zero)
    pure elemental real(dp) function td_quantile(d, p) result(x)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(in) :: p
        integer :: b, i
        real(dp) :: lo, hi, z

        x = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. td_valid(d) .or. p <= 0 .or. p >= 1) return
        b = base_of(d%family)
        lo = -1
        hi = 1
        do i = 1, 200
            if (zcdf(d, lo) <= p) exit
            lo = 2*lo
        end do
        do i = 1, 200
            if (zcdf(d, hi) >= p) exit
            hi = 2*hi
        end do
        do i = 1, 200
            z = 0.5_dp*(lo + hi)
            if (zcdf(d, z) < p) then
                lo = z
            else
                hi = z
            end if
            if (hi - lo <= 1.0e-14_dp*max(1.0_dp, abs(z))) exit
        end do
        z = 0.5_dp*(lo + hi)
        if (td_is_log(d%family)) then
            x = exp(d%loc + d%scale*z)
        else
            x = max(d%loc + d%scale*z, 0.0_dp)
        end if
    end function td_quantile

    ! d with loc set so that E[S] = forward; status 0 on success
    pure subroutine td_with_mean(d, forward, status)
        type(terminal_dist), intent(inout) :: d
        real(dp), intent(in) :: forward
        integer, intent(out) :: status
        real(dp) :: m, y0, y1, f0, f1, y, ctx(4)
        integer :: b, i
        logical :: ok

        status = 1
        if (forward <= 0) return
        d%loc = 0
        if (.not. td_valid(d)) return
        b = base_of(d%family)
        if (td_is_log(d%family)) then
            m = lmom(d, d%scale)
            if (m >= huge(1.0_dp) .or. m <= 0) return
            d%loc = log(forward) - log(m)
            status = 0
            return
        end if
        ! solve s*Hg(y) = forward for y = -loc/scale; Hg(y) >= meang - y
        ctx = [real(b, dp), d%shape, d%skew, forward/d%scale]
        y0 = meang(b, d%shape, d%skew) - forward/d%scale
        f0 = mean_gap(y0, ctx)
        if (f0 <= 0) then
            d%loc = -d%scale*y0
            status = 0
            return
        end if
        y1 = y0 + 1
        do i = 1, 200
            f1 = mean_gap(y1, ctx)
            if (f1 < 0) exit
            y1 = y1 + 2.0_dp**i
        end do
        if (f1 >= 0) return
        call brent(mean_gap, ctx, y0, y1, f0, f1, y, ok)
        if (.not. ok) return
        d%loc = -d%scale*y
        status = 0
    end subroutine td_with_mean

    pure function mean_gap(y, ctx) result(f)
        real(dp), intent(in) :: y, ctx(:)
        real(dp) :: f
        f = hg(nint(ctx(1)), ctx(2), ctx(3), y) - ctx(4)
    end function mean_gap

    ! the distribution with the given mean and standard deviation, as in
    ! Non-lognormal-option-pricing: price families take the scale from the
    ! untruncated standard deviation, then re-solve loc for the mean with the
    ! mass at zero; log families solve the scale from E[S^2]/E[S]^2
    pure function td_from_moments(family, mean, std, shape, skew, shape2) result(d)
        integer, intent(in) :: family
        real(dp), intent(in) :: mean, std, shape, skew
        real(dp), intent(in), optional :: shape2
        type(terminal_dist) :: d
        real(dp) :: v, s0, s1, f0, f1, ctx(5), smax
        integer :: b, st, i
        logical :: ok

        d = terminal_dist(family, 0.0_dp, 1.0_dp, shape, skew)
        if (present(shape2)) d%shape2 = shape2
        b = base_of(family)
        if (.not. td_is_log(family)) then
            v = 2/(skew + 1/skew)*zm2(b, shape)*(skew**3 + skew**(-3))/2 - meang(b, shape, skew)**2
            d%scale = std/sqrt(v)
        else
            ctx = [real(family, dp), shape, skew, 1 + (std/mean)**2, d%shape2]
            smax = 10
            if (family == td_loglogistic .or. family == td_logsech) smax = (0.5_dp - 1.0e-9_dp)/max(skew, 1/skew)
            if (family == td_logtged .and. d%shape2 <= 1) smax = (0.5_dp - 1.0e-9_dp)/skew
            s0 = 1.0e-6_dp
            f0 = ratio_gap(s0, ctx)
            s1 = min(0.1_dp, smax)
            do i = 1, 100
                f1 = ratio_gap(s1, ctx)
                if (f1 > 0) exit
                s0 = s1
                f0 = f1
                s1 = min(2*s1, smax)
            end do
            call brent(ratio_gap, ctx, s0, s1, f0, f1, d%scale, ok)
        end if
        call td_with_mean(d, mean, st)
    end function td_from_moments

    pure function ratio_gap(s, ctx) result(f)
        real(dp), intent(in) :: s, ctx(:)
        real(dp) :: f, m1, m2
        type(zspec) :: p

        p = spec(terminal_dist(nint(ctx(1)), 0.0_dp, s, ctx(2), ctx(3), shape2=ctx(5)))
        m1 = mg(p, s)
        m2 = mg(p, 2*s)
        if (m2 >= huge(1.0_dp) .or. m1 >= huge(1.0_dp)) then
            f = 1.0e300_dp
        else
            f = m2/m1**2 - ctx(4)
        end if
    end function ratio_gap

    ! mean, standard deviation, skewness and excess kurtosis of S, by
    ! quadrature (price families) or the moment function (log families);
    ! NaN where a moment is infinite
    pure subroutine td_moments(d, mean, std, skewness, kurtosis)
        type(terminal_dist), intent(in) :: d
        real(dp), intent(out) :: mean, std, skewness, kurtosis
        real(dp) :: r(4), v, nan
        integer :: j, b

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        mean = nan
        std = nan
        skewness = nan
        kurtosis = nan
        if (.not. td_valid(d)) return
        b = base_of(d%family)
        do j = 1, 4
            if (td_is_log(d%family)) then
                r(j) = lmom(d, j*d%scale)
                if (r(j) < huge(1.0_dp)) r(j) = exp(j*d%loc)*r(j)
            else
                r(j) = huge(1.0_dp)
                if (d%family /= td_student .or. d%shape > j) r(j) = price_moment(d, j)
            end if
        end do
        if (r(1) >= huge(1.0_dp)) return
        mean = r(1)
        if (r(2) >= huge(1.0_dp)) return
        v = r(2) - r(1)**2
        std = sqrt(max(v, 0.0_dp))
        if (r(3) < huge(1.0_dp) .and. std > 0) skewness = (r(3) - 3*r(1)*r(2) + 2*r(1)**3)/std**3
        if (r(4) < huge(1.0_dp) .and. std > 0) &
            kurtosis = (r(4) - 4*r(1)*r(3) + 6*r(1)**2*r(2) - 3*r(1)**4)/std**4 - 3
    end subroutine td_moments

    ! mean, standard deviation, skewness and excess kurtosis of the standard
    ! (two-piece) Z of a family, by quadrature; used to report shapes
    pure subroutine td_std_moments(family, shape, skew, mean, std, skewness, kurtosis)
        integer, intent(in) :: family
        real(dp), intent(in) :: shape, skew
        real(dp), intent(out) :: mean, std, skewness, kurtosis
        type(terminal_dist) :: d
        real(dp) :: r(4)
        integer :: j

        d = terminal_dist(base_of(family), 0.0_dp, 1.0_dp, shape, skew)
        do j = 1, 4
            r(j) = huge(1.0_dp)
            if (d%family /= td_student .or. shape > j) r(j) = z_moment(d, j)
        end do
        mean = r(1)
        std = ieee_value(0.0_dp, ieee_quiet_nan)
        skewness = std
        kurtosis = std
        if (r(2) >= huge(1.0_dp)) return
        std = sqrt(r(2) - r(1)**2)
        if (r(3) < huge(1.0_dp)) skewness = (r(3) - 3*r(1)*r(2) + 2*r(1)**3)/std**3
        if (r(4) < huge(1.0_dp)) kurtosis = (r(4) - 4*r(1)*r(3) + 6*r(1)**2*r(2) - 3*r(1)**4)/std**4 - 3
    end subroutine td_std_moments

    ! ---------------------------------------------------------------- calibration

    ! Fit one expiry: loc holds E[S] = forward; the scale is fitted, and the
    ! shape and the skew when fit_shape / fit_skew (otherwise held at shape,
    ! and at skew or 1). With truncate (log families; always for the log
    ! Student t) Z is truncated on the right at upper, which is fitted too.
    ! Minimizes vega-weighted price errors (about implied vol errors) by
    ! Nelder-Mead from the three best of up to 54 starts; reports the RMSE of
    ! Black implied vols on the forward and of prices.
    ! status: 0 fitted, 1 failed, 2 some model vols not invertible, 3 a
    ! parameter at its bound (skew in [exp(-5), exp(5)]; untruncated Student t
    ! nu and log GED p > 1; GED p in [0.1, 20]; nu <= 500; truncated nu in
    ! [0.2, 500], p in [0.1, 20], upper in [0.5, 1e4]; log_t_ged nu in
    ! [0.2, 500] and right power p in (1, 50], never truncated).
    function td_fit(family, slice, fit_shape, fit_skew, shape, skew, max_evaluations, truncate) result(out)
        integer, intent(in) :: family
        type(td_slice), intent(in) :: slice
        logical, intent(in) :: fit_shape, fit_skew
        real(dp), intent(in), optional :: shape, skew
        integer, intent(in), optional :: max_evaluations
        logical, intent(in), optional :: truncate
        type(td_fit_result) :: out
        real(dp), allocatable :: vega(:), mvol(:), x(:), best(:)
        real(dp) :: df, sh0, g0, atm, s0, f, fbest, shapes(3), skews(3), sd, m, sk, ku, scales(3), reach(2)
        real(dp) :: starts(5, 54), fstart(54), powers(2)
        integer :: n, i, j, l, nv, maxev, nev, ish, isk, isc, iup, nsh, nsk, nup, nstart, ishape, iupper, ipow
        logical :: trunc, fsh, tged
        type(iv_result) :: iv
        type(terminal_dist) :: d

        n = size(slice%strike)
        maxev = 4000
        if (present(max_evaluations)) maxev = max_evaluations
        trunc = family == td_logstudent
        if (present(truncate)) trunc = trunc .or. (truncate .and. td_is_log(family))
        tged = family == td_logtged
        if (tged) trunc = .false.
        fsh = fit_shape .and. td_has_shape(family)
        df = exp(-slice%rate*slice%maturity)
        allocate(vega(n), mvol(n))
        do i = 1, n
            iv = bsm_implied_vol(slice%side(i), slice%forward, slice%strike(i), slice%maturity, slice%rate, &
                slice%rate, slice%price(i))
            mvol(i) = iv%vol
            if (iv%status /= 0 .or. .not. ieee_is_finite(iv%vol)) mvol(i) = ieee_value(0.0_dp, ieee_quiet_nan)
        end do
        j = minloc(abs(log(slice%strike/slice%forward)), 1, mask=ieee_is_finite(mvol))
        atm = mvol(j)
        if (.not. ieee_is_finite(atm)) atm = 0.2_dp
        do i = 1, n
            sd = max(merge(mvol(i), atm, ieee_is_finite(mvol(i))), 0.01_dp)*sqrt(slice%maturity)
            m = log(slice%forward/slice%strike(i))/sd + 0.5_dp*sd
            vega(i) = df*slice%forward*exp(-0.5_dp*m*m)/sqrt(2*pi)*sqrt(slice%maturity)
            vega(i) = max(vega(i), 1.0e-4_dp*df*slice%forward*sqrt(slice%maturity))
        end do
        sh0 = 0
        if (family == td_student .or. family == td_logstudent .or. tged) sh0 = 5
        if (family == td_ged .or. family == td_logged) sh0 = 1.5_dp
        if (present(shape)) then
            if (shape > 0) sh0 = shape
        end if
        g0 = 1
        if (present(skew)) g0 = skew
        nv = 1
        ishape = 0
        iupper = 0
        if (fsh) then
            nv = nv + 1
            ishape = nv
        end if
        if (trunc) then
            nv = nv + 1
            iupper = nv
        end if
        ipow = 0
        if (tged) then
            nv = nv + 1
            ipow = nv
        end if
        if (fit_skew) nv = nv + 1
        allocate(x(nv), best(nv))
        shapes = sh0
        nsh = 1
        if (fsh) then
            nsh = 3
            if (family == td_student) shapes = [3.0_dp, 6.0_dp, 20.0_dp]
            if (family == td_ged) shapes = [0.8_dp, 1.3_dp, 2.0_dp]
            if (family == td_logged) shapes = [1.2_dp, 1.6_dp, 2.2_dp]
            if (family == td_logged .and. trunc) shapes = [0.6_dp, 1.0_dp, 1.6_dp]
            if (family == td_logstudent .or. tged) shapes = [1.5_dp, 3.0_dp, 6.0_dp]
        end if
        skews = g0
        nsk = 1
        if (fit_skew) then
            nsk = 3
            skews = [0.8_dp, 1.0_dp, 1.25_dp]
        end if
        ! truncation starts: the price cap exp(scale*upper) times the forward
        ! at about exp(0.5) and exp(1.5)
        nup = merge(2, 1, trunc .or. tged)
        reach = [0.5_dp, 1.5_dp]
        powers = [1.5_dp, 4.0_dp]
        nev = 0
        nstart = 0
        do ish = 1, nsh
            do isk = 1, nsk
                call td_std_moments(merge(td_student, family, family == td_logstudent .or. tged), shapes(ish), skews(isk), &
                    m, sd, sk, ku)
                if (.not. ieee_is_finite(sd) .or. sd > 10) sd = 2
                if (td_is_log(family)) then
                    s0 = atm*sqrt(slice%maturity)/sd
                else
                    s0 = slice%forward*atm*sqrt(slice%maturity)/sd
                end if
                scales = s0*[0.8_dp, 1.0_dp, 1.25_dp]
                do isc = 1, 3
                    do iup = 1, nup
                        x(1) = log(scales(isc))
                        if (fsh) x(ishape) = shape_to_x(shapes(ish))
                        if (trunc) x(iupper) = log(min(max(reach(iup)/scales(isc), 0.6_dp), 9000.0_dp))
                        if (tged) x(ipow) = log(powers(iup) - 1)
                        if (fit_skew) x(nv) = log(skews(isk))
                        nstart = nstart + 1
                        starts(1:nv, nstart) = x
                        fstart(nstart) = objective(x)
                    end do
                end do
            end do
        end do
        ! Nelder-Mead (two passes) from the three best starts
        fbest = huge(1.0_dp)
        best = starts(1:nv, 1)
        do i = 1, min(3, nstart)
            j = minloc(fstart(1:nstart), 1)
            x = starts(1:nv, j)
            fstart(j) = huge(1.0_dp)
            call nelder_mead(x, 0.1_dp, maxev/6)
            call nelder_mead(x, 0.05_dp, maxev/6)
            f = objective(x)
            if (f < fbest) then
                fbest = f
                best = x
            end if
        end do
        x = best
        d = unpack_x(x)
        out%evaluations = nev
        if (.not. td_valid(d)) return
        call td_with_mean(d, slice%forward, i)
        if (i /= 0) return
        out%dist = d
        f = 0
        sd = 0
        j = 0
        do i = 1, n
            m = td_price(slice%side(i), d, slice%strike(i), df)
            sd = sd + (m - slice%price(i))**2
            iv = bsm_implied_vol(slice%side(i), slice%forward, slice%strike(i), slice%maturity, slice%rate, &
                slice%rate, m)
            if (ieee_is_finite(mvol(i)) .and. iv%status == 0 .and. ieee_is_finite(iv%vol)) then
                f = f + (iv%vol - mvol(i))**2
                j = j + 1
            end if
        end do
        out%rmse_price = sqrt(sd/n)
        if (j > 0) out%rmse_vol = sqrt(f/j)
        out%status = 0
        if (j < n) out%status = 2
        if (fit_skew .and. abs(log(d%skew)) > 4.9_dp) out%status = 3
        if (fsh) then
            if ((family == td_student .or. family == td_logstudent) .and. d%shape > 450) out%status = 3
            if ((family == td_ged .or. family == td_logged) .and. (d%shape > 19 .or. d%shape < 0.11_dp)) out%status = 3
            if (.not. trunc .and. (family == td_student .or. family == td_logged) .and. d%shape < 1.001_dp) &
                out%status = 3
            if ((trunc .and. family == td_logstudent .or. tged) .and. d%shape < 0.21_dp) out%status = 3
            if (tged .and. d%shape > 450) out%status = 3
        end if
        if (tged) then
            if (d%shape2 < 1.001_dp .or. d%shape2 > 49) out%status = 3
        end if
        if (trunc) then
            if (d%upper < 0.51_dp .or. d%upper > 9900) out%status = 3
        end if
    contains
        pure real(dp) function shape_to_x(v)
            real(dp), intent(in) :: v
            if (.not. trunc .and. (family == td_student .or. family == td_logged)) then
                shape_to_x = log(v - 1)
            else
                shape_to_x = log(v)
            end if
        end function shape_to_x

        pure function unpack_x(t) result(dd)
            real(dp), intent(in) :: t(:)
            type(terminal_dist) :: dd

            dd = terminal_dist(family, 0.0_dp, exp(t(1)), sh0, g0)
            if (fsh) then
                if (.not. trunc .and. (family == td_student .or. family == td_logged)) then
                    dd%shape = 1 + exp(t(ishape))
                else
                    dd%shape = exp(t(ishape))
                end if
            end if
            if (trunc) dd%upper = exp(t(iupper))
            if (tged) dd%shape2 = 1 + exp(t(ipow))
            if (fit_skew) dd%skew = exp(t(size(t)))
        end function unpack_x

        real(dp) function objective(t) result(e)
            real(dp), intent(in) :: t(:)
            type(terminal_dist) :: dd
            real(dp) :: p
            integer :: q, st

            nev = nev + 1
            e = huge(1.0_dp)
            if (any(abs(t) > 30)) return
            dd = unpack_x(t)
            if ((dd%family == td_student .or. dd%family == td_logstudent .or. tged) .and. &
                (dd%shape > 500 .or. dd%shape < 0.2_dp)) return
            if (tged .and. dd%shape2 > 50) return
            if ((dd%family == td_ged .or. dd%family == td_logged) .and. (dd%shape > 20 .or. dd%shape < 0.1_dp)) return
            if (abs(t(size(t))) > 5 .and. fit_skew) return
            if (trunc) then
                if (dd%upper < 0.5_dp .or. dd%upper > 1.0e4_dp) return
            end if
            if (.not. td_valid(dd)) return
            call td_with_mean(dd, slice%forward, st)
            if (st /= 0) return
            e = 0
            do q = 1, n
                p = td_price(slice%side(q), dd, slice%strike(q), df)
                if (.not. ieee_is_finite(p)) then
                    e = huge(1.0_dp)
                    return
                end if
                e = e + ((p - slice%price(q))/vega(q))**2
            end do
            e = e/n
        end function objective

        subroutine nelder_mead(t, step, maxit)
            real(dp), intent(inout) :: t(:)
            real(dp), intent(in) :: step
            integer, intent(in) :: maxit
            real(dp) :: sx(size(t), size(t)+1), fv(size(t)+1), xc(size(t)), xr(size(t)), xe(size(t)), xk(size(t))
            real(dp) :: fr, fe, fk
            integer :: a, it, o(size(t)+1), dm, start

            dm = size(t)
            start = nev
            sx(:, 1) = t
            do a = 1, dm
                sx(:, a+1) = t
                sx(a, a+1) = t(a) + step
            end do
            do a = 1, dm + 1
                fv(a) = objective(sx(:, a))
            end do
            do it = 1, maxit
                if (nev - start > maxit) exit
                o = order(fv)
                sx = sx(:, o)
                fv = fv(o)
                if (fv(dm+1) - fv(1) <= 1.0e-14_dp + 1.0e-10_dp*fv(1) .and. &
                    maxval(abs(sx(:, dm+1) - sx(:, 1))) < 1.0e-7_dp) exit
                xc = sum(sx(:, 1:dm), dim=2)/dm
                xr = xc + (xc - sx(:, dm+1))
                fr = objective(xr)
                if (fr < fv(1)) then
                    xe = xc + 2*(xc - sx(:, dm+1))
                    fe = objective(xe)
                    if (fe < fr) then
                        sx(:, dm+1) = xe
                        fv(dm+1) = fe
                    else
                        sx(:, dm+1) = xr
                        fv(dm+1) = fr
                    end if
                else if (fr < fv(dm)) then
                    sx(:, dm+1) = xr
                    fv(dm+1) = fr
                else
                    if (fr < fv(dm+1)) then
                        xk = xc + 0.5_dp*(xr - xc)
                    else
                        xk = xc + 0.5_dp*(sx(:, dm+1) - xc)
                    end if
                    fk = objective(xk)
                    if (fk < min(fr, fv(dm+1))) then
                        sx(:, dm+1) = xk
                        fv(dm+1) = fk
                    else
                        do a = 2, dm + 1
                            sx(:, a) = sx(:, 1) + 0.5_dp*(sx(:, a) - sx(:, 1))
                            fv(a) = objective(sx(:, a))
                        end do
                    end if
                end if
            end do
            o = order(fv)
            t = sx(:, o(1))
        end subroutine nelder_mead

        pure function order(v) result(o)
            real(dp), intent(in) :: v(:)
            integer :: o(size(v)), a, c, tt

            o = [(a, a = 1, size(v))]
            do a = 2, size(v)
                tt = o(a)
                c = a - 1
                do while (c >= 1)
                    if (v(o(c)) <= v(tt)) exit
                    o(c+1) = o(c)
                    c = c - 1
                end do
                o(c+1) = tt
            end do
        end function order
    end function td_fit

    ! ---------------------------------------------------------------- special functions

    ! inverse tangent integral Ti2(x) = int_0^x atan(w)/w dw, x >= 0
    pure elemental real(dp) function td_ti2(x) result(t)
        real(dp), intent(in) :: x
        real(dp) :: y, w(20), u(20)
        logical :: inv

        if (x <= 0) then
            t = 0
            return
        end if
        inv = x > 1
        y = merge(1/x, x, inv)
        if (y == 1) then
            t = catalan
        else
            call gauss_legendre(u, w)
            u = 0.5_dp*y*(u + 1)
            t = 0.5_dp*y*sum(w*atan(u)/u)
        end if
        if (inv) t = t + 0.5_dp*pi*log(x)
    end function td_ti2

    pure subroutine gauss_legendre(x, w)
        real(dp), intent(out) :: x(:), w(:)
        integer :: n, i, j, it
        real(dp) :: z, p1, p2, p3, pp

        n = size(x)
        do i = 1, (n + 1)/2
            z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
            do it = 1, 100
                p1 = 1
                p2 = 0
                do j = 1, n
                    p3 = p2
                    p2 = p1
                    p1 = ((2*j - 1)*z*p2 - (j - 1)*p3)/j
                end do
                pp = n*(z*p1 - p2)/(z*z - 1)
                z = z - p1/pp
                if (abs(p1/pp) < 1.0e-15_dp) exit
            end do
            x(i) = -z
            x(n + 1 - i) = z
            w(i) = 2/((1 - z*z)*pp*pp)
            w(n + 1 - i) = w(i)
        end do
    end subroutine gauss_legendre

    ! regularized incomplete beta I_x(a, b), a, b > 0, by Lentz's continued fraction
    pure elemental real(dp) function betai(a, b, x) result(r)
        real(dp), intent(in) :: a, b, x
        real(dp) :: lb

        if (x <= 0) then
            r = 0
        else if (x >= 1) then
            r = 1
        else
            lb = log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a*log(x) + b*lg1p(-x)
            if (x < (a + 1)/(a + b + 2)) then
                r = exp(lb)*betacf(a, b, x)/a
            else
                r = 1 - exp(lb)*betacf(b, a, 1 - x)/b
            end if
        end if
    end function betai

    pure real(dp) function betacf(a, b, x) result(h)
        real(dp), intent(in) :: a, b, x
        real(dp), parameter :: tiny = 1.0e-300_dp, eps = 1.0e-16_dp
        real(dp) :: c, d, an, del, qab, qap, qam
        integer :: m, m2

        qab = a + b
        qap = a + 1
        qam = a - 1
        c = 1
        d = 1 - qab*x/qap
        if (abs(d) < tiny) d = tiny
        d = 1/d
        h = d
        do m = 1, 10000
            m2 = 2*m
            an = m*(b - m)*x/((qam + m2)*(a + m2))
            d = 1 + an*d
            if (abs(d) < tiny) d = tiny
            c = 1 + an/c
            if (abs(c) < tiny) c = tiny
            d = 1/d
            h = h*d*c
            an = -(a + m)*(qab + m)*x/((a + m2)*(qap + m2))
            d = 1 + an*d
            if (abs(d) < tiny) d = tiny
            c = 1 + an/c
            if (abs(c) < tiny) c = tiny
            d = 1/d
            del = d*c
            h = h*del
            if (abs(del - 1) < eps) exit
        end do
    end function betacf

    ! log(1 + x) accurate for small x
    pure elemental real(dp) function lg1p(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: u

        u = 1 + x
        if (u == 1) then
            y = x
        else
            y = log(u)*x/(u - 1)
        end if
    end function lg1p

    ! ---------------------------------------------------------------- quadrature

    ! T(s, k) = int_k^inf exp(s u) g(u) du by adaptive Gauss-Kronrod; the
    ! change of variable is scaled to the distance of the peak of exp(s u) g(u)
    pure real(dp) function tilt_quad(b, sh, s, k) result(t)
        integer, intent(in) :: b
        real(dp), intent(in) :: sh, s, k
        real(dp) :: par(4), peak

        par = [real(b, dp), sh, s, 0.0_dp]
        peak = 0
        if (b == 1) peak = s
        if (b == 5 .and. sh > 1) peak = sign((abs(s)/sh)**(1/(sh - 1)), s)
        if (k <= -big) then
            t = gk_infinite(1, par, 0.0_dp, -1, max(1.0_dp, -peak)) + gk_infinite(1, par, 0.0_dp, 1, max(1.0_dp, peak))
        else
            t = gk_infinite(1, par, k, 1, max(1.0_dp, peak - k))
        end if
    end function tilt_quad

    ! where |z|^j g(z) peaks, at least 1: the length scale of moment integrands
    pure real(dp) function moment_reach(b, sh, j) result(w)
        integer, intent(in) :: b, j
        real(dp), intent(in) :: sh

        select case (b)
        case (1); w = sqrt(real(max(j, 1), dp))
        case (5); w = (max(j, 1)/sh)**(1/sh)
        case default; w = max(j, 1)
        end select
        w = max(w, 1.0_dp)
    end function moment_reach

    ! E[Z^j] of the two-piece standard Z, d%family a base family
    pure real(dp) function z_moment(d, j) result(r)
        type(terminal_dist), intent(in) :: d
        integer, intent(in) :: j
        real(dp) :: par(4), w

        par = [real(d%family, dp), d%shape, d%skew, real(j, dp)]
        w = moment_reach(d%family, d%shape, j)
        r = gk_infinite(2, par, 0.0_dp, -1, w/d%skew) + gk_infinite(2, par, 0.0_dp, 1, w*d%skew)
    end function z_moment

    ! E[max(X, 0)^j] for a price family (the integrand vanishes below -loc/scale)
    pure real(dp) function price_moment(d, j) result(r)
        type(terminal_dist), intent(in) :: d
        integer, intent(in) :: j
        real(dp) :: par(6), a, w

        par = [real(base_of(d%family), dp), d%shape, d%skew, real(j, dp), d%loc, d%scale]
        a = -d%loc/d%scale
        w = moment_reach(base_of(d%family), d%shape, j)
        if (a < 0) then
            r = gk_infinite(3, par, 0.0_dp, -1, min(w/d%skew, -a)) + gk_infinite(3, par, 0.0_dp, 1, w*d%skew)
        else
            r = gk_infinite(3, par, a, 1, max(w*d%skew, 1.0_dp))
        end if
    end function price_moment

    pure real(dp) function integrand(code, par, u) result(f)
        integer, intent(in) :: code
        real(dp), intent(in) :: par(:), u
        integer :: b
        real(dp) :: e

        b = nint(par(1))
        select case (code)
        case (1)  ! exp(s u) g(u)
            e = par(3)*u + zlpdf(b, par(2), u)
        case (2)  ! u^j two-piece density
            f = 0
            if (u == 0) return
            e = par(4)*log(abs(u)) + lpdfg(spec_fs(b, par(2), par(3)), u)
            f = merge(-1.0_dp, 1.0_dp, u < 0 .and. mod(nint(par(4)), 2) == 1)*exp(min(e, 700.0_dp))
            return
        case default  ! (loc + scale u)^j two-piece density, u > -loc/scale
            f = 0
            if (par(5) + par(6)*u <= 0) return
            e = par(4)*log(par(5) + par(6)*u) + lpdfg(spec_fs(b, par(2), par(3)), u)
        end select
        f = exp(min(e, 700.0_dp))
    end function integrand

    ! int_a^{dir*inf} integrand, dir = 1 or -1, through u = a + dir*c*t/(1 - t)
    pure real(dp) function gk_infinite(code, par, a, dir, c) result(r)
        integer, intent(in) :: code, dir
        real(dp), intent(in) :: par(:), a, c
        integer, parameter :: maxint = 400
        real(dp) :: lo(maxint), hi(maxint), val(maxint), err(maxint), tot, etot, m, v1, e1, v2, e2
        integer :: n, i, worst

        n = 1
        lo(1) = 0
        hi(1) = 1
        call gk15(lo(1), hi(1), val(1), err(1))
        do
            tot = sum(val(1:n))
            etot = sum(err(1:n))
            if (etot <= max(1.0e-15_dp, 1.0e-13_dp*abs(tot)) .or. n >= maxint) exit
            worst = maxloc(err(1:n), 1)
            m = 0.5_dp*(lo(worst) + hi(worst))
            call gk15(lo(worst), m, v1, e1)
            call gk15(m, hi(worst), v2, e2)
            n = n + 1
            lo(n) = m
            hi(n) = hi(worst)
            val(n) = v2
            err(n) = e2
            hi(worst) = m
            val(worst) = v1
            err(worst) = e1
        end do
        r = sum(val(1:n))
    contains
        pure subroutine gk15(x0, x1, v, e)
            real(dp), intent(in) :: x0, x1
            real(dp), intent(out) :: v, e
            real(dp), parameter :: xk(8) = [0.991455371120812639206854697526329_dp, &
                0.949107912342758524526189684047851_dp, 0.864864423359769072789712788640926_dp, &
                0.741531185599394439863864773280788_dp, 0.586087235467691130294144845693013_dp, &
                0.405845151377397166906606412076961_dp, 0.207784955007898467600689403773245_dp, 0.0_dp]
            real(dp), parameter :: wk(8) = [0.022935322010529224963732008058970_dp, &
                0.063092092629978553290700663189204_dp, 0.104790010322250183839876322541518_dp, &
                0.140653259715525918745189590510238_dp, 0.169004726639267902826583426598550_dp, &
                0.190350578064785409913256402421014_dp, 0.204432940075298892414161999234649_dp, &
                0.209482141084727828012999174891714_dp]
            real(dp), parameter :: wg(4) = [0.129484966168869693270611432679082_dp, &
                0.279705391489276667901467771423780_dp, 0.381830050505118944950369775488975_dp, &
                0.417959183673469387755102040816327_dp]
            real(dp) :: cm, h, fk(15), vg
            integer :: q

            cm = 0.5_dp*(x0 + x1)
            h = 0.5_dp*(x1 - x0)
            do q = 1, 7
                fk(q) = g(cm - h*xk(q))
                fk(16 - q) = g(cm + h*xk(q))
            end do
            fk(8) = g(cm)
            v = h*(sum(wk(1:7)*(fk(1:7) + fk(15:9:-1))) + wk(8)*fk(8))
            vg = h*(wg(1)*(fk(2) + fk(14)) + wg(2)*(fk(4) + fk(12)) + wg(3)*(fk(6) + fk(10)) + wg(4)*fk(8))
            e = abs(v - vg)
        end subroutine gk15

        pure real(dp) function g(t)
            real(dp), intent(in) :: t
            real(dp) :: u

            g = 0
            if (t >= 1) return
            u = a + dir*c*t/(1 - t)
            g = c*integrand(code, par, u)/(1 - t)**2
        end function g
    end function gk_infinite

    ! int_a^c integrand by adaptive Gauss-Kronrod (a < c finite)
    pure real(dp) function gk_finite(code, par, a, c) result(r)
        integer, intent(in) :: code
        real(dp), intent(in) :: par(:), a, c
        integer, parameter :: maxint = 400
        real(dp) :: lo(maxint), hi(maxint), val(maxint), err(maxint), tot, etot, m, v1, e1, v2, e2
        integer :: n, worst

        n = 1
        lo(1) = a
        hi(1) = c
        call gk15f(code, par, lo(1), hi(1), val(1), err(1))
        do
            tot = sum(val(1:n))
            etot = sum(err(1:n))
            if (etot <= max(1.0e-300_dp, 1.0e-13_dp*abs(tot)) .or. n >= maxint) exit
            worst = maxloc(err(1:n), 1)
            m = 0.5_dp*(lo(worst) + hi(worst))
            call gk15f(code, par, lo(worst), m, v1, e1)
            call gk15f(code, par, m, hi(worst), v2, e2)
            n = n + 1
            lo(n) = m
            hi(n) = hi(worst)
            val(n) = v2
            err(n) = e2
            hi(worst) = m
            val(worst) = v1
            err(worst) = e1
        end do
        r = sum(val(1:n))
    end function gk_finite

    pure subroutine gk15f(code, par, x0, x1, v, e)
        integer, intent(in) :: code
        real(dp), intent(in) :: par(:), x0, x1
        real(dp), intent(out) :: v, e
        real(dp), parameter :: xk(7) = [0.991455371120812639206854697526329_dp, &
            0.949107912342758524526189684047851_dp, 0.864864423359769072789712788640926_dp, &
            0.741531185599394439863864773280788_dp, 0.586087235467691130294144845693013_dp, &
            0.405845151377397166906606412076961_dp, 0.207784955007898467600689403773245_dp]
        real(dp), parameter :: wk(8) = [0.022935322010529224963732008058970_dp, &
            0.063092092629978553290700663189204_dp, 0.104790010322250183839876322541518_dp, &
            0.140653259715525918745189590510238_dp, 0.169004726639267902826583426598550_dp, &
            0.190350578064785409913256402421014_dp, 0.204432940075298892414161999234649_dp, &
            0.209482141084727828012999174891714_dp]
        real(dp), parameter :: wg(4) = [0.129484966168869693270611432679082_dp, &
            0.279705391489276667901467771423780_dp, 0.381830050505118944950369775488975_dp, &
            0.417959183673469387755102040816327_dp]
        real(dp) :: cm, h, fk(15), vg
        integer :: q

        cm = 0.5_dp*(x0 + x1)
        h = 0.5_dp*(x1 - x0)
        do q = 1, 7
            fk(q) = integrand(code, par, cm - h*xk(q))
            fk(16 - q) = integrand(code, par, cm + h*xk(q))
        end do
        fk(8) = integrand(code, par, cm)
        v = h*(sum(wk(1:7)*(fk(1:7) + fk(15:9:-1))) + wk(8)*fk(8))
        vg = h*(wg(1)*(fk(2) + fk(14)) + wg(2)*(fk(4) + fk(12)) + wg(3)*(fk(6) + fk(10)) + wg(4)*fk(8))
        e = abs(v - vg)
    end subroutine gk15f
end module qf_terminal_dist

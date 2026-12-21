! Checks of qf_terminal_dist: closed-form calls and puts against scipy
! quadrature (vivek-v-rao/Non-lognormal-option-pricing parametrization for the
! symmetric families, explicit two-piece densities for the skewed ones),
! moment matching, parity, the inverse tangent integral against mpmath, and
! recovery of fitted parameters from model prices.
program test_terminal_dist
    use qf_equity, only: dp, qf_call, qf_put
    use qf_terminal_dist
    implicit none
    integer, parameter :: nref = 24
    real(dp), parameter :: ref(16, nref) = reshape([ &
        2.0_dp, 5.0_dp, 1.0_dp, 7.745966692414834_dp, 99.99936578271645_dp, &
        30.05321770894244_dp, 10.80107945159801_dp, 3.6752088706929236_dp, 0.8015531040947262_dp, 0.0538444901481977_dp, &
        0.05321770894242275_dp, 0.8010794515979885_dp, 3.675208870692901_dp, 10.801553104094703_dp, 30.05384449014817_dp, 0.0_dp, &
        1.0_dp, 0.0_dp, 1.0_dp, 10.0_dp, 100.0_dp, &
        30.003821543170485_dp, 10.833154705876861_dp, 3.9894228040143274_dp, 0.8331547058768631_dp, 0.003821543170477238_dp, &
        0.003821543170477234_dp, 0.8331547058768631_dp, 3.9894228040143265_dp, 10.833154705876865_dp, 30.00382154317048_dp, 0.0_dp, &
        3.0_dp, 0.0_dp, 1.0_dp, 5.51328895421792_dp, 99.99999992685574_dp, &
        30.023839709926968_dp, 10.832681383884644_dp, 3.8215206576563086_dp, 0.8326814365222448_dp, 0.02383978244003607_dp, &
        0.02383970992697806_dp, 0.8326813838846543_dp, 3.82152065765632_dp, 10.832681436522254_dp, 30.023839782440046_dp, 0.0_dp, &
        4.0_dp, 0.0_dp, 1.0_dp, 6.366197723675814_dp, 99.99999938922883_dp, &
        30.036406973446148_dp, 10.838519915984978_dp, 3.712268421722148_dp, 0.838520367366996_dp, 0.03640757723157451_dp, &
        0.036406973446159716_dp, 0.838519915984989_dp, 3.71226842172216_dp, 10.83852036736701_dp, 30.036407577231586_dp, 0.0_dp, &
        5.0_dp, 1.5_dp, 1.0_dp, 11.636657335448184_dp, 99.99999999999635_dp, &
        30.01473160144374_dp, 10.8489998214878_dp, 3.836924495699397_dp, 0.8489998214903972_dp, 0.014731601447375679_dp, &
        0.014731601443719405_dp, 0.8489998214877692_dp, 3.836924495699366_dp, 10.848999821490338_dp, 30.0147316014473_dp, 0.0_dp, &
        6.0_dp, 0.0_dp, 1.0_dp, 0.09975134511959267_dp, 4.600195020561507_dp, &
        30.00035991913881_dp, 10.706992811471148_dp, 3.977853634524775_dp, 0.9473569726003382_dp, 0.015101945387261784_dp, &
        0.0003599191387917907_dp, 0.7069928114711312_dp, 3.9778536345247586_dp, 10.947356972600325_dp, 30.015101945387244_dp, 0.0_dp, &
        7.0_dp, 0.0_dp, 1.0_dp, 0.05480499398977677_dp, 4.6002245914876045_dp, &
        30.00593133574886_dp, 10.692873661343251_dp, 3.8004345427001236_dp, 0.9515394130818142_dp, 0.05719794844141907_dp, &
        0.005931335748842081_dp, 0.6928736613432384_dp, 3.8004345427001116_dp, 10.951539413081804_dp, 30.057197948441413_dp, 0.0_dp, &
        8.0_dp, 0.0_dp, 1.0_dp, 0.063138205372431_dp, 4.600244037766582_dp, &
        30.010073609710147_dp, 10.690127639607764_dp, 3.6855704451352054_dp, 0.9605296991307749_dp, 0.0808873127113404_dp, &
        0.01007360971017041_dp, 0.6901276396077975_dp, 3.6855704451352294_dp, 10.960529699130804_dp, 30.080887312711358_dp, 0.0_dp, &
        9.0_dp, 1.5_dp, 1.0_dp, 0.11582223901926605_dp, 4.600213737567436_dp, &
        30.002739039432623_dp, 10.711272308912413_dp, 3.8203005413384723_dp, 0.9693726708007533_dp, 0.040809450482102674_dp, &
        0.0027390401667446575_dp, 0.7112723096464868_dp, 3.8203005420725384_dp, 10.969372671534758_dp, 30.040809451216195_dp, 0.0_dp, &
        2.0_dp, 4.0_dp, 0.7_dp, 9.0_dp, 100.0_dp, &
        24.211324075527262_dp, 7.206199301971514_dp, 2.0718120805369127_dp, 0.37861500374564466_dp, 0.032566195726429575_dp, &
        0.7340713046020175_dp, 3.728946531046273_dp, 8.594559309611661_dp, 16.90136223282044_dp, 36.55531342480118_dp, 0.0_dp, &
        3.0_dp, 0.0_dp, 1.3_dp, 9.0_dp, 100.0_dp, &
        36.68933346580148_dp, 17.712314839316615_dp, 10.19003658082662_dp, 5.210954286175941_dp, 1.090359389115746_dp, &
        0.06710919644281285_dp, 1.090090569957933_dp, 3.5678123114678995_dp, 8.588730016817125_dp, 24.46813511975703_dp, 0.0_dp, &
        4.0_dp, 0.0_dp, 0.8_dp, 9.0_dp, 100.0_dp, &
        25.88326466299008_dp, 8.803765281602692_dp, 3.2768601116439346_dp, 0.8860266330112706_dp, 0.05546343991281736_dp, &
        0.6053467622680374_dp, 3.5258473808806703_dp, 7.998942210921997_dp, 15.608108732289553_dp, 34.77754553919089_dp, 0.0_dp, &
        5.0_dp, 1.2_dp, 1.4_dp, 9.0_dp, 100.0_dp, &
        34.9370039783229_dp, 15.140332351908723_dp, 6.672493009062612_dp, 2.3361508811398743_dp, 0.2260864686525322_dp, &
        0.001415646753630389_dp, 0.20474402033949385_dp, 1.7369046774933752_dp, 7.400562549570634_dp, 25.29049813707708_dp, 0.0_dp, &
        6.0_dp, 0.0_dp, 0.75_dp, 0.1_dp, 4.605170185988092_dp, &
        25.99527342335118_dp, 7.746165418761043_dp, 2.2597246690029027_dp, 0.29691395870492215_dp, 0.00042104345916125184_dp, &
        0.013230050990283583_dp, 1.764122046400181_dp, 6.2776812966421405_dp, 14.314870586344192_dp, 34.01837767109842_dp, 0.0_dp, &
        7.0_dp, 0.0_dp, 0.8_dp, 0.1_dp, 4.605170185988092_dp, &
        26.12001967220165_dp, 9.90767086780537_dp, 4.778100308746448_dp, 1.9918007581309614_dp, 0.32629194374192966_dp, &
        0.5307357322919618_dp, 4.318386927895704_dp, 9.188816368836804_dp, 16.402516818221386_dp, 34.7370080038325_dp, 0.0_dp, &
        8.0_dp, 0.0_dp, 1.25_dp, 0.1_dp, 4.605170185988092_dp, &
        36.909717962361995_dp, 17.760159811238577_dp, 10.23599605724735_dp, 5.5744797320922785_dp, 1.7648412027504738_dp, &
        0.02983521755757316_dp, 0.8802770664341504_dp, 3.3561133124428615_dp, 8.694596987287785_dp, 24.88495845794599_dp, 0.0_dp, &
        9.0_dp, 1.6_dp, 0.7_dp, 0.1_dp, 4.605170185988092_dp, &
        25.88870344146531_dp, 7.200046951366094_dp, 1.509875968946745_dp, 0.10122337769929149_dp, 6.134182483400938e-05_dp, &
        0.01016074441373223_dp, 1.3215042543145346_dp, 5.63133327189518_dp, 14.222680680647716_dp, 34.12151864477315_dp, 0.0_dp, &
        1.0_dp, 0.0_dp, 0.6_dp, 9.0_dp, 100.0_dp, &
        22.52760312695784_dp, 5.673829844771983_dp, 1.1405055780888016_dp, 0.03577936233454626_dp, 6.719623760312209e-09_dp, &
        0.1872949106238266_dp, 3.333521628437958_dp, 8.800197361754778_dp, 17.69547114600059_dp, 37.65969179038559_dp, 0.0_dp, &
        10.0_dp, 3.0_dp, 1.0_dp, 0.1_dp, 4.605170185988092_dp, &
        30.356772518597907_dp, 11.78971341619148_dp, 5.124889846231492_dp, 1.8438841897652456_dp, 0.188572293190166_dp, &
        0.20829821102786422_dp, 1.6412391086214388_dp, 4.976415538661453_dp, 11.695409882195202_dp, 30.040097985620125_dp, 4.0_dp, &
        10.0_dp, 1.5_dp, 0.7_dp, 0.08_dp, 4.605170185988092_dp, &
        24.251247355017135_dp, 7.6983900306784685_dp, 2.580949365467511_dp, 0.8606092031688907_dp, 0.1606056341799452_dp, &
        1.781371410400944_dp, 5.228514086062279_dp, 10.111073420851325_dp, 18.390733258552697_dp, 37.690729689563746_dp, 6.0_dp, &
        9.0_dp, 0.7_dp, 0.75_dp, 0.05_dp, 4.605170185988092_dp, &
        25.896925771570285_dp, 8.495977479283974_dp, 2.640687942986517_dp, 0.8239473887236978_dp, 0.08379382648240193_dp, &
        0.5911734474940153_dp, 3.1902251552076932_dp, 7.334935618910236_dp, 15.518195064647411_dp, 34.77804150240612_dp, 8.0_dp, &
        7.0_dp, 0.0_dp, 1.3_dp, 0.15_dp, 4.605170185988092_dp, &
        36.736151157251406_dp, 19.07647034500626_dp, 12.36069661169201_dp, 7.426247790728859_dp, 1.889307577907954_dp, &
        0.2696608691072282_dp, 2.609980056862087_dp, 5.894206323547839_dp, 10.959757502584678_dp, 25.422817289763774_dp, 3.0_dp, &
        8.0_dp, 0.0_dp, 1.4_dp, 0.9_dp, 4.605170185988092_dp, &
        105.39148941594307_dp, 91.98372384016831_dp, 85.98227284325627_dp, 80.39826529711988_dp, 70.33215664026524_dp, &
        8.06595459738771_dp, 14.658189021612962_dp, 18.65673802470091_dp, 23.072730478564534_dp, 33.006621821709885_dp, 2.0_dp, &
        6.0_dp, 0.0_dp, 0.6_dp, 0.1_dp, 4.605170185988092_dp, &
        22.48445905434119_dp, 5.652781668665944_dp, 1.259847959244855_dp, 0.05771124868390971_dp, 0.0_dp, &
        0.09444272883103996_dp, 3.262765343155808_dp, 8.86983163373472_dp, 17.667694923173777_dp, 37.60998367448986_dp, 1.5_dp], [16, nref])
    ! log_t_ged: nu, p, gamma, scale, loc, calls and puts at 0.7, 0.9, 1, 1.1,
    ! 1.3 times the mean, by scipy quadrature of the piecewise density
    integer, parameter :: ntg = 5
    real(dp), parameter :: tgmean(ntg) = [100.0_dp, 7000.0_dp, 50.0_dp, 20.0_dp, 100.0_dp]
    real(dp), parameter :: tgref(15, ntg) = reshape([ &
        3.0_dp, 2.0_dp, 1.0_dp, 0.1_dp, 4.641981340852396_dp, &
        30.205226371455353_dp, 11.40749113186071_dp, 4.195404773265203_dp, 0.7272727729783419_dp, 0.0014208298841606182_dp, &
        0.20522637145535327_dp, 1.4074911318607093_dp, 4.195404773265203_dp, 10.727272772978356_dp, 30.00142082988416_dp, &
        2.5_dp, 1.5_dp, 0.7_dp, 0.06_dp, 8.91781060559503_dp, &
        2118.3008795055466_dp, 790.8897122424214_dp, 252.4278892191278_dp, 14.67088021689267_dp, 0.00031668959144515174_dp, &
        18.300879505546618_dp, 90.88971224242141_dp, 252.4278892191278_dp, 714.6708802168936_dp, 2100.0003166895913_dp, &
        1.2_dp, 3.5_dp, 1.3_dp, 0.15_dp, 3.9471395324449534_dp, &
        15.962474536560585_dp, 7.202187955880063_dp, 3.664122051847194_dp, 1.3537163820911324_dp, 0.02426624770634167_dp, &
        0.9624745365605847_dp, 2.2021879558800634_dp, 3.664122051847194_dp, 6.3537163820911395_dp, 15.024266247706342_dp, &
        4.0_dp, 1.0_dp, 1.8_dp, 0.2_dp, 2.681441358638037_dp, &
        6.274775387146745_dp, 4.014755259511757_dp, 3.3289895037500106_dp, 2.8101236500721543_dp, 2.088076790828281_dp, &
        0.2747753871467449_dp, 2.014755259511757_dp, 3.3289895037500106_dp, 4.810123650072154_dp, 8.088076790828282_dp, &
        0.8_dp, 8.0_dp, 0.6_dp, 0.05_dp, 4.773968918806822_dp, &
        34.424471122095255_dp, 17.438306809666358_dp, 9.765182579433997_dp, 3.3696496993332516_dp, 0.0_dp, &
        4.424471122095255_dp, 7.438306809666358_dp, 9.765182579433997_dp, 13.369649699333266_dp, 30.0_dp], [15, ntg])
    real(dp), parameter :: strikes(5) = [70.0_dp, 90.0_dp, 100.0_dp, 110.0_dp, 130.0_dp]
    real(dp), parameter :: ti2x(5) = [0.1_dp, 0.5_dp, 0.9_dp, 2.0_dp, 10.0_dp]
    real(dp), parameter :: ti2v(5) = [0.099889286860336189581_dp, 0.48722235829452235711_dp, &
        0.83598828572550505034_dp, 1.5760154034463234224_dp, 3.7167814930680685903_dp]
    integer :: failures

    failures = 0
    call special_functions()
    call against_scipy()
    call moment_matching()
    call parity_and_mean()
    call quantiles()
    call log_t_ged()
    call recovery()
    if (failures > 0) then
        write(*, '(i0,a)') failures, ' failure(s)'
        error stop 1
    end if
    write(*, '(a)') 'all terminal distribution checks passed'
contains
    ! ref(:, i) = family, shape, skew, scale, loc, calls, puts, upper (0: none)
    function ref_dist(i) result(d)
        integer, intent(in) :: i
        type(terminal_dist) :: d

        d = terminal_dist(nint(ref(1, i)), ref(5, i), ref(4, i), ref(2, i), ref(3, i))
        if (ref(16, i) > 0) d%upper = ref(16, i)
    end function ref_dist

    subroutine check(ok, label, value)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        real(dp), intent(in) :: value

        write(*, '(a,a,es11.3)') merge('pass ', 'FAIL ', ok), label, value
        if (.not. ok) failures = failures + 1
    end subroutine check

    subroutine special_functions()
        real(dp) :: e

        e = maxval(abs(td_ti2(ti2x) - ti2v))
        call check(e <= 1.0e-14_dp, 'Ti2 against mpmath', e)
    end subroutine special_functions

    subroutine against_scipy()
        type(terminal_dist) :: d
        real(dp) :: e, emax, c(5), p(5)
        integer :: i

        emax = 0
        do i = 1, nref
            d = ref_dist(i)
            c = td_call(d, strikes)
            p = td_put(d, strikes)
            e = max(maxval(abs(c - ref(6:10, i))), maxval(abs(p - ref(11:15, i))))
            write(*, '(a,a24,a,f5.2,a,es9.2,a,es10.2)') '  ', td_name(d%family), ' skew', d%skew, ' upper', &
                merge(d%upper, 0.0_dp, d%upper < 1.0e300_dp), ' max error', e
            emax = max(emax, e)
        end do
        call check(emax <= 2.0e-8_dp, 'calls and puts against scipy quadrature', emax)
    end subroutine against_scipy

    subroutine log_t_ged()
        type(terminal_dist) :: d
        real(dp) :: e, em, k(5), c(5), p(5)
        integer :: i

        e = 0
        em = 0
        do i = 1, ntg
            d = terminal_dist(td_logtged, tgref(5, i), tgref(4, i), tgref(1, i), tgref(3, i), shape2=tgref(2, i))
            k = tgmean(i)*[0.7_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.3_dp]
            c = td_call(d, k)
            p = td_put(d, k)
            e = max(e, maxval(abs(c - tgref(6:10, i))/tgmean(i)), maxval(abs(p - tgref(11:15, i))/tgmean(i)))
            em = max(em, abs(td_mean(d)/tgmean(i) - 1))
            write(*, '(a,4f6.2,a,es9.2)') '  log_t_ged nu p gamma scale', tgref(1:4, i), ' max error', &
                max(maxval(abs(c - tgref(6:10, i))), maxval(abs(p - tgref(11:15, i))))/tgmean(i)
        end do
        call check(e <= 1.0e-10_dp, 'log_t_ged calls and puts against scipy (relative to the mean)', e)
        call check(em <= 1.0e-12_dp, 'log_t_ged mean', em)
    end subroutine log_t_ged

    ! the first nine references are the Python repo's mean 100, std 10 cases
    subroutine moment_matching()
        type(terminal_dist) :: d
        real(dp) :: es, el, m, s, sk, ku, em, e
        integer :: i

        es = 0
        el = 0
        em = 0
        do i = 1, 9
            d = td_from_moments(nint(ref(1, i)), 100.0_dp, 10.0_dp, ref(2, i), 1.0_dp)
            ! the Python repo's log GED scale comes from scipy gennorm.expect at its
            ! default tolerance (5e-9 relative); compare with a tight solve instead
            if (d%family == td_logged) then
                e = abs(d%scale/0.11582223957178672_dp - 1)
            else
                e = abs(d%scale/ref(4, i) - 1)
            end if
            write(*, '(a,a24,a,es10.2)') '  ', td_name(d%family), ' scale relative error', e
            es = max(es, e)
            el = max(el, abs(d%loc - ref(5, i)))
            call td_moments(d, m, s, sk, ku)
            em = max(em, abs(m - 100))
            if (td_is_log(d%family)) em = max(em, abs(s - 10))
        end do
        call check(es <= 1.0e-11_dp, 'scale from mean and std (relative)', es)
        call check(el <= 1.0e-8_dp, 'loc from mean and std', el)
        call check(em <= 1.0e-8_dp, 'moments of the matched distributions', em)
    end subroutine moment_matching

    subroutine parity_and_mean()
        type(terminal_dist) :: d
        real(dp) :: e, em, k(41)
        integer :: i, j, st

        k = [(40 + 3.0_dp*j, j = 0, 40)]
        e = 0
        em = 0
        do i = 1, nref
            d = ref_dist(i)
            call td_with_mean(d, 100.0_dp, st)
            em = max(em, abs(td_mean(d) - 100), real(st, dp))
            e = max(e, maxval(abs(td_call(d, k) - td_put(d, k) - (100 - k))))
        end do
        call check(em <= 1.0e-10_dp, 'loc solved for the mean', em)
        call check(e <= 1.0e-10_dp, 'put-call parity', e)
    end subroutine parity_and_mean

    subroutine quantiles()
        type(terminal_dist) :: d
        real(dp) :: e, x
        integer :: i, j
        real(dp), parameter :: pr(4) = [0.001_dp, 0.2_dp, 0.7_dp, 0.999_dp]

        e = 0
        do i = 1, nref
            d = ref_dist(i)
            do j = 1, 4
                x = td_quantile(d, pr(j))
                e = max(e, abs(td_cdf(d, x) - pr(j)))
            end do
        end do
        call check(e <= 1.0e-12_dp, 'cdf at quantiles', e)
    end subroutine quantiles

    ! prices of a known distribution, fitted back with shape and skew free
    subroutine recovery()
        integer, parameter :: nc = 7
        integer, parameter :: fams(nc) = [td_student, td_logged, td_sech, td_loglogistic, td_logstudent, td_logged, &
            td_logtged]
        real(dp), parameter :: shp(nc) = [4.0_dp, 1.6_dp, 0.0_dp, 0.0_dp, 2.5_dp, 0.8_dp, 3.0_dp]
        real(dp), parameter :: skw(nc) = [0.75_dp, 0.8_dp, 0.85_dp, 0.8_dp, 0.7_dp, 0.8_dp, 0.75_dp]
        real(dp), parameter :: scl(nc) = [6.0_dp, 0.12_dp, 5.0_dp, 0.07_dp, 0.06_dp, 0.04_dp, 0.05_dp]
        real(dp), parameter :: upp(nc) = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 8.0_dp, 12.0_dp, 0.0_dp]
        real(dp), parameter :: pw(nc) = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 2.5_dp]
        logical :: tr
        type(td_slice) :: sl
        type(terminal_dist) :: d
        type(td_fit_result) :: fit
        real(dp) :: e, ep, df
        integer :: i, j, st

        sl%maturity = 0.25_dp
        sl%rate = 0.04_dp
        sl%forward = 100
        df = exp(-sl%rate*sl%maturity)
        sl%strike = [(70 + 5.0_dp*j, j = 0, 12)]
        sl%side = merge(qf_put, qf_call, sl%strike < 100)
        e = 0
        ep = 0
        do i = 1, nc
            d = terminal_dist(fams(i), 0.0_dp, scl(i), shp(i), skw(i), shape2=pw(i))
            tr = upp(i) > 0
            if (tr) d%upper = upp(i)
            call td_with_mean(d, sl%forward, st)
            sl%price = td_price(sl%side, d, sl%strike, df)
            fit = td_fit(fams(i), sl, .true., .true., truncate=tr)
            write(*, '(a,a24,a,4es12.4,a,es9.2,a,i0)') '  ', td_name(fams(i)), ' scale shape skew upper', &
                fit%dist%scale, fit%dist%shape, fit%dist%skew, merge(fit%dist%upper, 0.0_dp, tr), ' vol rmse', &
                fit%rmse_vol, ' evaluations ', fit%evaluations
            e = max(e, fit%rmse_vol)
            ep = max(ep, abs(fit%dist%scale/scl(i) - 1), abs(fit%dist%skew - skw(i)))
            if (td_has_shape(fams(i))) ep = max(ep, abs(fit%dist%shape - shp(i)))
            if (tr) ep = max(ep, abs(fit%dist%upper/upp(i) - 1))
            if (pw(i) > 0) ep = max(ep, abs(fit%dist%shape2 - pw(i)))
        end do
        call check(e <= 1.0e-7_dp, 'fit recovery: implied vol rmse', e)
        call check(ep <= 1.0e-4_dp, 'fit recovery: parameters', ep)
    end subroutine recovery
end program test_terminal_dist

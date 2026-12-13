# qf-equity 0.208.0

This root FPM package builds independently. Treasury bond pricing, curve construction, and z-spreads now live in the optional `qf-fixedincome` package in the combined release. The dependency is one-way: fixed income uses equity, not the reverse.
[Futures average-price options](docs/FUTURES_AVERAGE.md) add a targeted QuantLib Monte Carlo port with seasoned fixings and shared put/call strips.
[Schwartz–Smith calibration](docs/SCHWARTZ_SMITH_CALIBRATION.md) fits outright volatilities and spread premiums, then prices held-out delivery pairs.
[Conditional futures spread quadrature](docs/FUTURES_SPREAD_QUADRATURE.md) adds an explicit reference pricer beside the fast approximations.

[Bjerksund–Stensland futures spread pricing](docs/BJERKSUND_FUTURES_SPREAD.md) adds a second fast European engine beside Kirk.

[Two-factor commodity futures curve](docs/SCHWARTZ_SMITH_FUTURES.md) prices outright and calendar-spread options with a shared Schwartz–Smith covariance model.

[European futures spread options](docs/FUTURES_SPREAD.md) port QuantLib’s Kirk approximation for mixed put/call strips.

[Choi basket quadrature](docs/CHOI_BASKET.md) ports QuantLib conditional integration for small long-only European baskets.


[Correlated European basket strips](docs/EUROPEAN_BASKET.md) add shared scrambled-Sobol or Philox terminal draws with paired correlation comparisons.

[Scheduled Bachelier futures options](docs/FUTURES_NORMAL_BERMUDAN.md) add shared Gaussian rollback on signed futures prices.

[Explicit futures option exercise dates](docs/FUTURES_BERMUDAN.md) allow valuation of Bermudan strips and direct schedule comparisons.

[Premium-style American futures options](docs/FUTURES_AMERICAN.md) use a zero-carry finite-difference strip under flat funding, with analytic European comparison.

[European Bachelier futures options](docs/FUTURES_BACHELIER.md) add signed futures and strikes to the dated strip interface.

[European Black–76 futures options](docs/FUTURES_BLACK76.md) support mixed strike strips, distinct contract dates, and separate premium-style and daily-margined quotes.

[Variance-swap replication](docs/VARIANCE_SWAP.md) ports QuantLib’s log-contract option weights and compares strike spacing, wing coverage, and deterministic carry.

[Square-root collocating local volatility](docs/SQRT_CLV.md) adds the QuantLib mapping, European repricing, and a matched Normal CLV comparison.

[Smile-implied terminal distributions](docs/SMILE_RND.md) adds QuantLib-derived quantile tables and explicit wing-coverage diagnostics.

[Kahale smile interpolation](docs/KAHALE.md) adds European smile interpolation and wing checks alongside convex bid/ask repair.

[One-dimensional ZABR local volatility](docs/ZABR_LV.md) adds a shared-strike approximation alongside the short formula and two-factor PDE.

[Normal collocating local volatility](docs/NORMAL_CLV.md) adds QuantLib-compatible mapping, European repricing, and diagnostics for problematic fits.

[Full finite-difference ZABR](docs/ZABR_FD.md) adds an optional two-factor European pricer alongside the short-maturity approximation.

[Angled-contour Heston](docs/HESTON_ANGLED.md) adds an opt-in European strip solver and QuantLib’s automatic control-variate selector.

[Multi-point concentrating mesh](docs/FD_MULTI_MESH.md) adds optional strike anchors for the shared finite-difference strip and compares gamma at matched node counts.

[TR-BDF2 time stepping](docs/TRBDF2.md) adds an optional shared-grid scheme for European and American Black–Scholes cash-dividend strips.

[Merton jump-diffusion](docs/MERTON.md) adds the direct Poisson strip engine and analytic European Greeks.

[Scrambled Sobol Heston Monte Carlo](docs/HESTON_SOBOL.md) adds a native Burley scramble and Brownian bridge with whole-strip benchmarks.

[ZABR short-maturity European smile](docs/ZABR.md) adds the QuantLib approximation for positive forwards, with normal and lognormal pricing.

[BRM strike holdout replay](docs/BRM_STRIKE_REPLAY.md) separates calibration strikes from held-out options and checks training-volatility uncertainty.

[Brent calendar-spread options](docs/BRENT_SPREAD.md) adds Bachelier prices, normal implied volatility, and bid–ask calibration for signed spreads.

[FFT Variance Gamma](docs/VG_FFT.md) adds optional European strike-strip pricing with a moment check and quadrature fallback.

[Tian binomial pricing and shared strips](docs/TIAN_TREE.md) add an opt-in QuantLib tree plus batched Tian/CRR pricing.

[Joshi4 binomial pricing](docs/JOSHI4.md) adds a second opt-in QuantLib strike-centered tree.

[Leisen–Reimer binomial pricing](docs/LEISEN_REIMER.md) adds an opt-in QuantLib tree for European and American options.

A native Fortran starting point for the vanilla-equity portion of QuantLib.
[Choi European cash-dividend pricing](docs/CASH_DIVIDEND_CHOI.md) includes signed spot, escrow, and an opt-in absorbing stock floor with a reusable correction across strike and expiry strips.
[Broadie–Kaya exact Heston transitions](docs/HESTON_EXACT.md) provide a slow reference for Heston Monte Carlo time-step bias.
[eSSVI versus SABR on archived SPXW wings](docs/ESSVI_SABR_WINGS_ARCHIVE.md) compares held-out bid–ask coverage across 24 trading days.
[SPXW SABR wing replay](docs/NOARB_SABR_SPXW.md) compares held-out Cboe bid–ask coverage for the Doust and Hagan fits.
[No-arbitrage SABR calibration](docs/NOARB_SABR_CALIBRATION.md) fits a fixed-beta smile and compares held-out wing premiums against Hagan.
[No-arbitrage SABR](docs/NOARB_SABR.md) adds a normalized European strike smile with digitals, density and absorption at zero.
[Black–Scholes with Vasicek rates](docs/BSM_VASICEK.md) prices European strips using the Vasicek discount bond and exact Gaussian variance.
[Exponentially fitted Heston integration](docs/HESTON_EFGL.md) adds an opt-in European vanilla engine and benchmarks it against COS, Fourier and asymptotic-tail integration.
[Rough Heston](docs/ROUGH_HESTON.md) ports QuantLib 1.44's fractional Adams European engine with shared strike strips.
[Lifted Rough Heston](docs/ROUGH_HESTON_LIFTED.md) adds the factor-count and time-grid controls from QuantLib 1.44.
[Ju–Zhong American approximation](docs/JU_ZHONG.md) shares the boundary across a strike strip and benchmarks implied-volatility accuracy.
[Fixed-point American IV](docs/QDFP_IMPLIED_VOL.md) uses Ju–Zhong to propose an IV, then verifies it with native QdFp prices.
[Synchronized SPY chain replay](docs/SPY_CHAIN_QDFP_REPLAY.md) compares FD and QdFp against actual bid–ask quotes and an independent analytic call control.
[Three-factor Greeks](docs/HESTON_HW_FD_GREEKS.md) compute delta, gamma and initial-volatility vega on the same solved grid.
[Dated carry on the three-factor grid](docs/HESTON_HW_FD_CURVES.md) fits the rate and yield curves and preserves dated exercise and cash events.
[Fixed cash in three-factor Heston–Hull–White](docs/HESTON_HW_FD_CASH.md) supports the spot drop and both exercise conventions.
[Three-factor Heston–Hull–White finite differences](docs/HESTON_HW_FD.md) price vanilla options with a stochastic short rate.
[Rough Heston Padé](docs/ROUGH_HESTON_PADE.md) adds an opt-in fast solver and benchmarks it against Adams.
[American-to-European smile conversion](docs/AMERICAN_EUROPEAN_SMILE.md) compares call and put bid–ask bands under two cash-dividend models.
[Deterministic Bates jump intensity](docs/BATES_DET_JUMP.md) prices European strips with front- or back-loaded jumps.
[Double-exponential Bates](docs/BATES_DOUBLE_EXP.md) prices European strikes with asymmetric upside and downside jumps.
[American quote input sensitivity](docs/AMERICAN_INPUT_SENSITIVITY.md) repeats the full conversion under tested spots and financing rates.
This is a numerical package, not an API-compatible port of the C++ library.
[Equity with CIR rates](docs/CIR_EQUITY.md) adapts QuantLib’s FdCIRVanillaEngine and supports equity yield/volatility term inputs and theta.
[Same-curve CIR versus Hull–White](docs/CIR_HW_COMPARE.md) compares European strikes with explicit volatility-matching choices.
[Signed-correlation CIR benchmarks](docs/CIR_SIGNED_CORRELATION.md) independently verify the native European grid.
[Same-curve Bermudan CIR versus Hull–White](docs/CIR_HW_BERMUDAN_COMPARE.md) compares exercise premiums with one rate-volatility match at expiry and explicit cash-dividend timing.
No Python, C++, BLAS, or network access is needed to build or run it.
[LiRS implied volatility](docs/LIRS_IV.md) is an optional fast path with Brent fallback.
[LiRS versus Brent on archived SPXW](docs/LIRS_SPXW_ARCHIVE.md) separates solver gains from CSV overhead.
For scheduled exercise see [Longstaff–Schwartz Monte Carlo](docs/LONGSTAFF_SCHWARTZ.md), a targeted QuantLib port.
Its Monte Carlo engine also handles fixed cash dividends and pre- or post-drop exercise.

[European CEV](docs/CEV.md) includes a targeted QuantLib driftless port and an equity spot-with-carry extension.
[European GJR-GARCH strike strips](docs/GJR_GARCH.md) port QuantLib’s Edgeworth approximation and benchmark its limits against simulation.
[Discrete GJR-GARCH Monte Carlo](docs/GJR_GARCH_MC.md) provides a shared-path European strip fallback with paired error bars.
[One-date Bermudan GJR-GARCH](docs/GJR_GARCH_BERMUDAN.md) uses spot and conditional variance in the early-exercise decision.
[Forward SABR vanilla pricing](docs/SABR.md) adds stochastic volatility with the absorbing CEV limit and scheduled exercise.
[Fixed-beta SABR smile calibration](docs/SABR_SMILE.md) separates the Hagan quote approximation from SABR diffusion prices.
[CEV exercise strips](docs/CEV_EXERCISE.md) add European, Bermudan and American grids for both state conventions.
[Fixed cash dividends on the spot CEV grid](docs/CEV_CASH.md) support both ex-date exercise conventions.
European Heston pricing is available in [the Heston guide](docs/HESTON.md).
[Fourier-cosine Heston pricing](docs/HESTON_COS.md) is an optional strip pricer with a checked Fourier fallback.
[Heston asymptotic tail correction](docs/HESTON_TAIL.md) is an opt-in faster route for selected difficult Fourier strips.
[Heston stochastic local volatility](docs/HESTON_SLV.md) adds supplied-leverage European and Bermudan pricing.
[Particle leverage calibration](docs/HESTON_SLV_CALIBRATION.md) checks synthetic local-volatility targets at held-out strikes.
[Deterministic leverage calibration](docs/HESTON_SLV_FDM.md) adds a forward-density alternative to particle fitting.
[Matched-European early-exercise comparison](docs/SLV_EXERCISE_COMPARE.md) checks local volatility against calibrated Heston SLV.
[Correlation sweep](docs/SLV_CORRELATION.md) refits Heston SLV at three correlations and compares the resulting Bermudan exercise premiums.
[Heston terminal probabilities and quantiles](docs/HESTON_TERMINAL.md) complement the quote-only tail bounds.
[Andreasen–Huge calibration](docs/ANDREASEN_HUGE.md) provides a piecewise-constant alternative to the eSSVI workflow.
[SPXW archive holdouts](docs/ANDREASEN_HUGE_ARCHIVE.md) compare Andreasen–Huge and eSSVI across 127 sessions.
[Linear AH expiry interpolation](docs/ANDREASEN_HUGE_LINEAR.md) tests a price-only alternative without changing the calibrated slices.
[AH vs. eSSVI Bermudan benchmark](docs/AH_BERMUDAN_COMPARE.md) uses both surfaces in the same early-exercise solver.
[Piecewise time-dependent Heston](docs/HESTON_PTD.md) prices European strike strips with scheduled parameter changes.
[Variance Gamma](docs/VARIANCE_GAMMA.md) prices European call and put strips under asymmetric jump dynamics.
[Bermudan Variance Gamma](docs/VG_BERMUDAN.md) prices mixed strike strips on scheduled exercise dates.
[Dated Bermudan VG curves](docs/VG_BERMUDAN_DATED.md) use rate and yield discount factors between exercise dates.
[Bermudan VG cash dividends](docs/VG_BERMUDAN_CASH.md) support decisions before or after a fixed ex-date drop.
[European VG calibration](docs/VG_CALIBRATION.md) fits several expiries with an explicit held-out expiry test.
[Risk-neutral tail bounds](docs/TAIL_BOUNDS.md) extract one-expiry probability ranges directly from European bid–ask quotes.
[Escrowed cash dividends](docs/ESCROWED_DIVIDENDS.md) add QuantLib’s alternative to the default spot-jump model.
[Black–Scholes/Hull–White](docs/BSM_HULL_WHITE.md) prices European options with stochastic short rates.
[Bermudan equity/Hull–White](docs/BSM_HW_BERMUDAN.md) adds two-state early exercise with exact Gaussian steps.
[Heston/Hull–White](docs/HESTON_HULL_WHITE.md) prices European strike strips with stochastic variance and independent stochastic rates.
[Black–Scholes equity with CIR rates](docs/CIR_EQUITY.md) adds an alternative positive-rate model for vanilla pricing and exercise.
[H1-HW](docs/H1_HW.md) adds positive stock–rate correlation through QuantLib’s approximation.
[Signed-correlation Heston/Hull–White](docs/HESTON_HW_SIGNED_MC.md) prices European strikes using shared variance paths.
[Three-factor hybrid paths](docs/HYBRID_HW_PATH.md) adds a targeted QuantLib process port with explicit exercise-date-ready states.
[Three-factor Bermudan strips](docs/HYBRID_HW_BERMUDAN.md) learn exercise policies with spot, variance and the short rate.
[Cash dividends in three-factor strips](docs/HYBRID_HW_CASH.md) supports exercise before or after an ex-dividend drop.
[Dated hybrid carry](docs/HYBRID_HW_CURVES.md) adds nonflat rate and dividend-yield curves to three-factor Bermudan pricing.
[Hybrid Bermudan scenario P&L](docs/HYBRID_HW_SCENARIOS.md) reprices signed portfolios under rate, yield and cash-dividend shocks.
[Hybrid calendar portfolios](docs/HYBRID_HW_CALENDARS.md) use shared paths for scenario P&L across different expiries.
[Hybrid scenario CSV](docs/HYBRID_HW_SCENARIO_CSV.md) prices mixed-expiry portfolios from editable files.
[Hybrid portfolio Greeks](docs/HYBRID_HW_PORTFOLIO_GREEKS.md) reports paired delta and initial-volatility vega with bump-size checks.
Analytic European CSV benchmarks: [Black–Scholes/Hull–White](docs/HYBRID_HW_BSM_BENCHMARK.md) and [independent-rate Heston–Hull–White](docs/HYBRID_HW_HESTON_BENCHMARK.md).
Mixed portfolios: [analytic and Monte Carlo routing](docs/HYBRID_HW_MIXED_CSV.md) in one CSV run.
[European control variates](docs/HYBRID_HW_EUROPEAN_CV.md) reduce Monte Carlo noise with deterministic or eligible stochastic Hull–White rates.
[Exercise-time controls](docs/HYBRID_HW_STOPPING_CV.md) can reduce paired P&L noise further on Bermudan positions.
[Heston Monte Carlo](docs/HESTON_MC.md) adds a QE-martingale path engine for European options.
[Heston Bermudan Monte Carlo](docs/HESTON_BERMUDAN_MC.md) adds a two-state exercise policy and fixed cash dividends.
European and American [Heston finite differences](docs/HESTON_FD.md) are also available.
The Heston grid also accepts [discrete cash dividend schedules](docs/HESTON_CASH_DIVIDENDS.md).
Both stochastic-volatility grids support [scheduled exercise](docs/STOCHASTIC_VOL_EXERCISE.md).
Both grids also accept [weekend diffusion clocks](docs/STOCHASTIC_VOL_CLOCK.md).
Both grids return [spot delta and gamma](docs/STOCHASTIC_VOL_GREEKS.md) from the same solve.
They also return [initial-volatility vega](docs/STOCHASTIC_VOL_INITIAL_VEGA.md) from that solve.
Both grids accept [dated rate and dividend-yield curves](docs/STOCHASTIC_VOL_CURVES.md).
Both grids offer [shared-grid pricing across strikes](docs/STOCHASTIC_VOL_STRIPS.md) with and without fixed cash dividends.
European normal-jump Bates pricing is available in [the Bates guide](docs/BATES.md).
[Bates Monte Carlo](docs/BATES_MC.md) ports the compensated jump step and samples the European jump at expiry.
[Bates Bermudan Monte Carlo](docs/BATES_BERMUDAN_MC.md) adds scheduled exercise and fixed cash dividends to those paths.
[Dated Monte Carlo curves](docs/STOCHASTIC_VOL_MC_CURVES.md) share the grid pricers' rate and yield inputs.
[Bermudan stock control variate](docs/STOCHASTIC_VOL_STOCK_CONTROL.md) reduces sampling error without changing the exercise policy.
[Bermudan Monte Carlo strikes in one run](docs/STOCHASTIC_VOL_MC_STRIPS.md) share paths across calls and puts.
[Signed Monte Carlo positions](docs/STOCHASTIC_VOL_MC_POSITIONS.md) report paired sampling errors for the whole position.
[European calendar spreads](docs/STOCHASTIC_VOL_MC_CALENDAR.md) share paths across expiries.
[Bermudan calendar spreads](docs/STOCHASTIC_VOL_MC_BERMUDAN_CALENDAR.md) allow a different exercise schedule per leg and fixed cash dividends.
The [Bates grid pricer](docs/BATES_FD.md) adds American exercise and supports cash dividends.
See [Bates calibration and the SPXW pilot](docs/BATES_CALIBRATION.md) for synthetic and market holdouts.
Shared Heston strips and joint fits are covered in [the calibration guide](docs/HESTON_CALIBRATION.md).
The [SPXW Heston/eSSVI replay](docs/SPXW_HESTON_ESSVI.md) compares held-out strikes on market data.

[Scenario P&L](docs/OPTION_SCENARIO.md) reprices signed European and American books under spot and volatility shocks.

[Local-volatility finite differences](docs/LOCAL_VOL_FD.md) price European and American options with a supplied volatility function.

[Local-volatility cash dividends](docs/LOCAL_VOL_CASH.md) support mixed-right strips and explicit event order.

[European calibration around one cash dividend](docs/ONE_CASH_CALIBRATION.md) fits and reprices a synthetic strip.
[Bid–ask fitting](docs/ONE_CASH_BID_ASK.md) adds conditional volatility bands and flags spreads that cannot all be matched.

[Dupire queries](docs/DUPIRE_QUERY.md) derive local volatility from fitted eSSVI or a supplied European total-variance surface.

[Dupire round-trip](docs/DUPIRE_ROUNDTRIP.md) reprices European calls and puts from a known implied surface.

[Short-end eSSVI completion](docs/ESSVI_SHORT_END.md) tests European recovery and early-exercise sensitivity.

[Fitted eSSVI strike wings](docs/ESSVI_WINGS.md) include a held-out SPXW local-volatility replay.

[Fitted eSSVI exercise strips](docs/ESSVI_EXERCISE.md) compare European, Bermudan and American prices on one smile.

## Build and try it

From the directory containing `fpm.toml`:

```sh
fpm build
fpm test
fpm run option_chain -- fixtures/example_chain.csv
fpm run --profile release --target heston_european < fixtures/heston_inputs.txt
fpm run smile_surface
fpm run american_tree
fpm run american_fd
fpm run cash_dividend
fpm run american_iv
fpm test --profile release
```

The example accepts plain, unquoted CSV with this exact header:

```text
side,spot,strike,years,rate,dividend_yield,price
C,100,100,1,0,0,7.965567455405796
```

Use C/P for call/put, decimal continuous rates and dividend yields, and prices
per share. Output uses the input line number (header is line 1). Malformed
records and unusable quotes are marked individually. The CSV reader is a demo,
not a general spreadsheet-format parser.

## Batch implied volatility with early exercise and cash dividends

```sh
fpm run american_chain -- fixtures/example_american_chain.csv fixtures/example_cash_schedules.csv
```

The chain and schedule files are plain, unquoted CSV. Keep the headers shown
in the examples. The chain uses `A`/`E` for American/European exercise and
`C`/`P` for calls/puts. Rates and continuous dividend yields are decimals;
prices are per share and times are year fractions from the same valuation date.
The `id` and `schedule` fields are case-sensitive and may contain ASCII
letters, digits, periods, underscores and hyphens. Use `-` in the schedule
column for no cash dividends. Pass `-` as the second argument instead of a
schedule file if the whole chain has no scheduled cash events.

The schedule file has header `schedule,years,cash`, with one row per ex-date.
Events can be interleaved across names, but ex-dates must strictly increase
within each schedule. A schedule's dates must all precede the option's
expiration; use separate schedule IDs for expiries with different cash events.
Do not count the same dividend in both cash and continuous yield. A bad
schedule file is fatal and produces no chain output. An unknown schedule or
other bad quote row is reported by line number without skipping subsequent rows.

Inversion uses the bid–ask **midpoint**. `vol_uncertainty` is approximately
half-spread divided by vega (with a small numerical floor for locked quotes),
not a confidence interval or an estimate of grid error. An
`ill_conditioned` result may include a trial implied volatility; a
`flat_at_zero_vol_price` result usually means the quote cannot identify
volatility. Unavailable values are empty fields. Successful results include
a model repricing residual and the number of PDE price evaluations. Volatility
is a decimal, not a percent. See the finite-difference section for limits
of the model, including the volatility cap and cash-dividend spot floor.

The default grid is 320 space steps and 480 time steps. Add both step counts
after the file arguments to check sensitivity (e.g. `640 960`). A small
repricing error only means the quote was matched **on that grid**. Compare
across grids when accuracy matters. The original `option_chain` command
continues to provide fast Black–Scholes inversion for European options
without cash dividends.

### Calendar dates instead of year fractions

```sh
fpm run american_chain -- fixtures/example_dated_chain.csv fixtures/example_dated_cash.csv --valuation-date=2024-02-28
```

Supply one valuation date for the batch. In this mode the two CSV headers are:

```text
id,exercise,side,spot,strike,expiry,rate,dividend_yield,bid,ask,schedule
schedule,ex_date,cash
```

Dates use `YYYY-MM-DD` and Gregorian calendar rules. The CLI converts both
maturities and dividend times using **Actual/365 Fixed**: elapsed calendar
days divided by 365, including across leap days. Rates and continuous
dividend yields remain annualized. Dates are used as supplied, with no
holiday calendars, business-day rolling, or times of day.

A single named schedule can serve several expiries: past events and events
strictly after an option's expiry are ignored for that option. Ex-dates must
still strictly increase within each schedule. An event on the valuation date
or on the option's expiry date rejects the row with
`dividend_on_valuation_date` or `dividend_on_expiry_date`; dates alone
cannot determine the order of valuation, exercise, and a cash jump.
An expiry before valuation is rejected, while expiry on the valuation date
can return `expired` if the quote matches intrinsic and there is no same-day
cash event. Use `-` for no schedule just as in year-fraction mode. The
existing headers, output columns, and other CLI flags are unchanged.

From Fortran, `iso_day` in `qf_dates` parses a date into a Gregorian day
number, returning `invalid_date` on failure. The module also provides
`actual_365_fixed`. Pass day numbers and per-share payments to
`make_dated_cash_dividends` in `qf_dated_cash` to obtain the existing
`cash_dividends` type. The pricing engine still takes year fractions.

### Optional two-grid check

```sh
fpm run american_chain -- fixtures/example_american_chain.csv fixtures/example_cash_schedules.csv --refine
```

Append `--refine` after the paths or after explicit step counts (e.g.
`320 480 --refine`). It keeps the original columns unchanged and adds:

- `grid_status` and `fine_status`: whether the two IV estimates can be
  compared, and the solver's status on the finer grid. `compared` does not
  mean converged; check both solver statuses, particularly if either is
  `ill_conditioned`. At expiry, on a flat plateau, or at a zero-volatility
  endpoint there is no positive IV to compare.
- `fine_implied_vol` and `grid_iv_shift`: the IV with twice as many space
  and time steps, and fine IV minus coarse IV. This shift is in decimal
  volatility and can be compared directly with `vol_uncertainty`.
- `grid_price_shift`: fine price minus coarse price **at the coarse IV**.
  In price per share, this can be compared with `half_spread`. There is no
  need to compare prices at their separately fitted IVs, since each fit
  already targets the same midpoint.
- `fine_evaluations`: fine-grid price evaluations, including the additional
  evaluation at the coarse IV when available. Refined runs take longer.

An empty shift means it could not be evaluated. These two-grid differences
are diagnostics, not error bounds. In particular, the cash-dividend
interpolation and the American exercise boundary may cause differences to
vary nonmonotonically across grids. The maximum base grid with refinement
is 2048 space steps and 8192 time steps.

From Fortran, use the `pure elemental` function `fd_iv_grid_check` in
`qf_fd_refine`. It has the same arguments as `fd_implied_vol` and returns
both full solver results, the signed differences, and a comparison status.
If passing the optional `coarse_fit` to reuse an existing result, it must
come from exactly the same market, midpoint, grid, and solver settings.

The [opt-in fixed-point engine](docs/AMERICAN_CHAIN_QDFP.md) adds `--engine=qdfp` for eligible continuous-yield American quotes, without changing the finite-difference default.

### Optional bid and ask implied volatility

```sh
fpm run american_chain -- fixtures/example_american_chain.csv fixtures/example_cash_schedules.csv --bid-ask
```

The extra columns give `bid_iv` and `ask_iv` from separate inversions of the
quoted prices, with `bid_status` and `ask_status`. This can show asymmetry
that the midpoint's half-spread/vega estimate cannot. An IV at zero is reported
only when the solver identifies an isolated zero-volatility solution, not
when the price is flat at intrinsic through a range of volatilities. If only
one quote can be inverted, the other endpoint is left empty. In particular,
the included `at-intrinsic-bid` example has an ask IV but no unique bid IV.

`iv_band_width` is ask IV minus bid IV, in decimal volatility, and is only
reported when both endpoints are usable, ordered and not ill-conditioned.
A trial IV may still be printed with its endpoint status; an inconsistent
ordering is flagged, not sorted or clipped. This is a model-implied interval,
not a statistical confidence interval. Endpoint solves use the base grid and
the default single-quote conditioning tolerance, not the half-spread. The
`bid_ask_evaluations` count measures extra finite-difference price evaluations
after the midpoint solve. Prices at exactly matching trial volatilities
are reused on the base grid; the solver still computes each IV and status
independently. Locked quotes need no extra price evaluations. Add
`evaluations` and `bid_ask_evaluations` for the total base-grid work.
Both flags can be used together in either order; `--refine` continues to
refine only the midpoint, using separate prices for the finer grid.

From Fortran, the `pure elemental` function `fd_bid_ask_iv` in
`qf_fd_quotes` accepts the same market and grid arguments as
`fd_implied_vol`, with `bid,ask` in place of `quote`. It returns both
full solver results, the width if available, a band status, and the actual
number of endpoint price evaluations.

The `pure elemental` subroutine `fd_quote_iv_triplet` returns the midpoint
and both endpoints, sharing prices across them. For an arbitrary vector of
prices on one fixed contract, use the `pure` subroutine
`fd_implied_vol_batch` in `qf_fd_iv`. The optional `quote_tols` vector
specifies an absolute tolerance per quote. Each result's evaluation count
records only new prices computed while fitting that quote.

### Optional concentrated finite-difference grid

```sh
fpm run american_chain -- fixtures/example_american_chain.csv fixtures/example_cash_schedules.csv --concentrated
fpm run --profile release fd_mesh_benchmark
```

The uniform log-stock grid remains the default. The optional grid puts more
nodes near spot and strike without shrinking the pricing domain. It keeps
spot on a node, uses row-dependent positive transition rates that preserve
the local stock drift, and computes delta and gamma with the actual local
spacing. The American exercise solve and cash-dividend jump conditions
still apply. From Fortran, pass `concentrated=.true.` to
`finite_difference_price` or the finite-difference IV routines. In the CLI,
the flag can be used with `--bid-ask` and `--refine`; all solves for that row
use the selected mesh family.

At 160 space and 240 time steps per solve, this Linux release benchmark
gave the following mean absolute errors (uniform → concentrated):

| Cases | Price per share | Delta | Gamma | IV (decimal) |
|---|---:|---:|---:|---:|
| 18 short European, analytic Black–Scholes | 0.00104 → 0.00033 | 7.10e-5 → 4.81e-5 | 9.35e-5 → 5.45e-5 | 2.20e-4 → 6.63e-5 |
| 12 American with cash dividends, QuantLib reference | 0.00773 → 0.00151 | 6.54e-4 → 7.36e-5 | 3.75e-5 → 1.79e-5 | 2.65e-4 → 5.50e-5 |

The IV average includes only cases both grids could invert with status OK
(18 European and 11 American). The concentrated grid did not win on every
quote. Irregular spacing also makes one timestep a little more expensive;
the benchmark prints CPU time as well as errors. Check refinement for
contracts outside the test set, particularly Greeks near exercise boundaries
and cash events. A two-grid difference is not an error bound.

The source archive includes `python tools/test_american_chain.py`, an optional
standard-library-only CLI test. It compares to the included QuantLib 1.41 cash
fixtures and checks malformed rows. Python is not required to use the CLI.

## European options with a dated discount curve

```sh
fpm run european_curve_chain -- fixtures/example_curve_marks.csv fixtures/example_discount_factors.csv --valuation-date=2024-02-28
```

This separate command prices or inverts **European calls and puts with a
continuous dividend yield**, not American exercise or discrete cash
dividends. It takes one discount curve for the batch. The existing
`option_chain` command is unchanged. For American or cash-dividend
contracts, use the curve-enabled `american_chain` command below.

The curve CSV has header `date,discount`. Supply valuation-date discount
factors to strictly increasing ISO date pillars. The valuation-date factor
is 1 by definition; a first row for that date is optional and, if present,
must give 1. There must be at least one future pillar. The independent
variable is Actual/365 Fixed, and interpolation is linear in the **log of
the discount factor**. Factors greater than 1 are allowed (negative rates).
By default an expiry after the last pillar produces a row status, not an IV.
Opt into a constant terminal forward rate with `--extrapolate`. There is
no extrapolation to dates before valuation.

The quote CSV has header `id,side,spot,strike,expiry,dividend_yield,price`;
its `price` column contains market marks to invert. To price directly,
use a last column named `volatility` instead and pass `--price`:

```sh
fpm run european_curve_chain -- fixtures/example_curve_vols.csv fixtures/example_discount_factors.csv --valuation-date=2024-02-28 --price
```

The last example expiry deliberately lies past the curve; pass
`--extrapolate` to include it. Rates and annualized volatility are decimals.
The output includes price, discount, delta, gamma, vega and `parallel_rho`
(sensitivity per unit increase in the entire continuously compounded
zero-rate curve). It does not report theta, which needs a curve-roll
convention. Unavailable values are blank. The curve and pricing APIs retain
their numerical range checks.

For Fortran, create a `discount_curve` with the pure
`make_discount_curve` subroutine in `qf_discount`, passing day numbers from
`iso_day` and positive discount factors. Use the pure elemental
`discount_at`, `european_curve_price`, and `european_curve_iv` routines for
scalar or array inputs. The option engine uses the maturity's integrated
discount rate. The archive includes 96 cases from QuantLib 1.41's discount curve and
analytic European engine, plus flat-curve and CLI regressions.

### Dated continuous dividend yields

Add a second curve with `--dividend-curve=FILE` to replace the scalar
`dividend_yield` column. Its CSV also uses `date,discount`, but the values
are **dividend factors**, not cash dividends or yield percentages:
`Q(T) = exp(-integral(q(u), u=0..T))`, where time is in ACT/365F years.
For example, `exp(-0.02*T)` gives a constant 2% continuous yield.
Factors above 1 are allowed and imply a negative average yield to that date.
Both curves are anchored at the same valuation date and can have different
pillar dates. Log-linear interpolation gives piecewise constant forward
yields. The optional `--dividend-extrapolate` flag extends the last
forward yield and is independent of the interest curve's `--extrapolate`.
Without it, rows past the last dividend pillar return
`dividend_beyond_curve_last_pillar`.

```sh
fpm run european_curve_chain -- fixtures/example_yield_curve_marks.csv fixtures/example_discount_factors.csv --valuation-date=2024-02-28 --dividend-curve=fixtures/example_dividend_factors.csv --dividend-extrapolate
```

The chain header in two-curve mode is `id,side,spot,strike,expiry,price`
(or replace `price` with `volatility` and use `--price`).
The output `discount` is still the interest discount factor. Two-curve
mode does not model discrete dividend jumps or American exercise.

The Fortran overloads `european_curve_price(side,s,k,expiry,dividend_curve,vol,curve)`
and `european_curve_iv(side,s,k,expiry,dividend_curve,quote,curve[,quote_tol])`
accept a `discount_curve` for the fifth argument instead of a scalar yield.
Construct it with `make_discount_curve` using the dividend factors.
Both overloads are pure elemental and reject curves anchored to different
valuation dates. The payoff uses just the two cumulative factors to expiry,
with put–call parity `call - put = spot*Q(T) - strike*D(T)`.
Tests include flat-yield equivalence, parity and 96 comparisons against
QuantLib 1.41 using two nonflat curves.

## Infer dividend curves from paired European quotes

`european_parity_chain` takes the spot, the dated interest discount curve,
and **paired** call and put bids and asks for the same European contract
terms (underlying, expiry, strike, settlement and deliverable). Its input
header is `expiry,exercise,strike,call_bid,call_ask,put_bid,put_ask`.
Use `E` for European exercise and sort the CSV by expiry, then by ascending
unique strike. Supply nonnegative uncrossed prices from a common snapshot.
American quotes are rejected: exercise premia are not dividend carry.

```sh
fpm build
fpm run european_parity_chain -- fixtures/example_parity_quotes.csv fixtures/example_discount_factors.csv --valuation-date=2024-02-28 --spot=100
```

Each pair constrains the prepaid forward to
`[D*K + call_bid - put_ask, D*K + call_ask - put_bid]`, where `D` is the
interest discount factor to expiry. The fit intersects those intervals
and uses the midpoint of the positive overlap. It reports the forward
and its range (prepaid values divided by `D`), dividend factor
`Q = D*forward/spot`, equivalent continuous zero yield `-log(Q)/years`,
and the strikes that set the limits. The range is not a confidence
interval, and the midpoint is not a liquidity-weighted estimate. Tiny
roundoff differences between locked quotes are treated as a shared point.

If there is no overlap, status is `no_parity_overlap`, the estimate is
blank, and `pv_slack` is half the gap: the smallest symmetric expansion
of each net-premium interval needed for an overlap *before* applying the
positive-forward constraint. Conflicts can reflect stale or mismatched
quotes and do not establish an executable arbitrage. An overlap without a
positive forward is also rejected. Rate extrapolation is opt-in via
`--extrapolate`.

Add `--factors` to write a `date,discount` CSV containing the fitted
dividend factors. This mode fails without writing CSV if any expiry cannot
be fitted; it never silently drops pillars. After building, for example:

```sh
fpm run european_parity_chain -- fixtures/example_parity_quotes.csv fixtures/example_discount_factors.csv --valuation-date=2024-02-28 --spot=100 --factors > fitted_dividends.csv
fpm run european_curve_chain -- fixtures/example_yield_curve_marks.csv fixtures/example_discount_factors.csv --valuation-date=2024-02-28 --dividend-curve=fitted_dividends.csv
```

Fortran clients can use the pure `fit_parity` (year fraction and rate
discount factor) or `fit_dated_parity` (expiry day number and rate curve)
functions in `qf_parity`. The example uses 24 locked pairs derived from
the QuantLib European fixture across six expiries; tests also exercise
unlocked spreads and inconsistent quotes.

## Build and query a European implied-volatility surface

Use the same paired quote CSV and interest curve as the parity fitter:

```sh
fpm run european_parity_chain -- fixtures/example_surface_quotes.csv fixtures/example_surface_rates.csv --valuation-date=2024-02-28 --spot=100 --surface --grid=fixtures/example_surface_grid.csv
```

For each expiry the command fits a single forward from all matched quote
pairs, then selects the put below that forward and the call at or above it.
It inverts bid, midpoint price, and ask separately. Only reliable midpoint
IVs become smile knots; the endpoint IVs are diagnostics, not surfaces or
confidence intervals. An exact lower-bound endpoint is shown as zero with
`at_lower_bound` status. Failed or ill-conditioned inversions are not
substituted with another quote.

Output is a single CSV with four row types:

- `quote`: selected leg, log-forward moneyness `log(K/F)`, each IV status
  and eligible IV, and whether the midpoint was used. Bad midpoints are
  reported even when enough good strikes remain.
- `expiry`: fitted forward, counts used and dropped, and sampled vertical
  spread and butterfly violation counts on the interpolated smile.
  A smile needs two usable, distinct knots; `partial_smile` means some
  strikes were dropped.
- `surface`: calendar violation counts at equal log-forward moneyness,
  with the numbers of tested and nonoverlapping adjacent expiry pairs.
  A parity conflict or unusable expiry blocks surface queries rather than
  silently removing that maturity. `ok` means the surface was built, not
  that the arbitrage counts were zero.
- `grid`: optional evaluation from a CSV with header `date,log_moneyness`.
  For these rows, `mid_iv` is the interpolated surface volatility. The
  command interpolates total variance linearly in log-forward moneyness
  and ACT/365F time. It does not extrapolate dates or unevaluated wings.

These checks diagnose the **midpoint interpolation**; they do not repair
it, establish executable arbitrage, or enforce arbitrage-free
interpolation. `qf_quote_surface` exposes the pure `fit_quote_smile`
function for reuse by Fortran clients. The example is generated using
QuantLib 1.41 Black prices with a known smile and nonflat forward curve.
`python tools/test_quote_surface.py` checks node recovery, interpolation,
unusable quotes, and deliberately introduced parity, butterfly and
calendar violations.

## Fit European call prices inside bid–ask spreads

```sh
fpm run european_parity_chain -- fixtures/example_repair_quotes.csv fixtures/example_repair_rates.csv --valuation-date=2024-02-28 --spot=100 --repair
```

This is a separate output mode from `--surface` and `--factors`.
At each expiry, fit the forward from parity first and hold it fixed.
Convert the put spread to call units using `C-P = D*(F-K)` and intersect
it with the quoted call spread. Use the selected OTM leg's midpoint
(on the same call-price scale) as the target at each strike.

The fit minimizes the unweighted sum of squared price changes while
staying inside both legs' spreads. Subject to floating-point tolerance,
call prices satisfy the intrinsic and prepaid-forward bounds, decrease
convexly with strike, and have slopes between `-D` and 0. The fit also
includes the zero-strike anchor `C(0)=D*F`. The table reports original
call-equivalent bounds, targets, and fitted call and put prices. It does
not change the input or overwrite the midpoint-IV surface.

If these bounds and slopes are incompatible, no prices are emitted.
`min_spread_relaxation` is the smallest **uniform absolute price amount**
to subtract from each bid and add to each ask that would permit a fit
at that fixed forward. The example's wide-spread expiry fits without
relaxation; its locked-spread expiry needs 1.00 per bid and ask. If the
forward itself cannot be fitted, the original parity status and
`parity_pv_slack` are reported instead; this is not a joint optimization
over the forward and the strike fit. `no_convergence` means the feasibility
check passed but the projection did not converge; no approximation is
emitted as a fitted price.

The pure Fortran APIs are `fit_call_prices` in `qf_call_fit`
(normalized strikes `K/F` and prices divided by `D*F`) and
`fit_dated_calls` in `qf_dated_call_fit`. Feasibility uses a slope-bounded
convex minorant; the least-squares fit uses an active-set projection for
small and medium grids and a sparse projection fallback. The normalized
strike spacing must be at least `1e-8 * max(1,K/F)`; inputs outside the
documented numerical scale of the routines return `invalid`.

The constraints apply to the fitted strike knots and their piecewise-linear
price interpolation. There is no claim about strike tails, calendar
constraints, or an IV interpolation built later from these points.
`python tools/test_repair_chain.py` runs the example and failure cases;
`python tools/check_call_fit_scipy.py` optionally verifies the fit and
relaxation against independent constrained least-squares and LP solves.

## Single-expiry forward feasibility

```sh
fpm run european_parity_chain -- fixtures/example_forward_range_quotes.csv fixtures/example_forward_range_rates.csv --valuation-date=2024-02-28 --spot=105 --forward-range
```

This diagnostic emits one row per expiry. It reports the parity-only
interval and midpoint, then the smaller interval of forwards for which
both legs fit their original spreads and call prices meet the same
observed-strike shape constraints as `--repair`. The original midpoint
repair status and minimum symmetric widening appear in separate columns.
In the example, the parity interval is [98,102], the feasible range is
[98,99], and the parity midpoint 100 needs 0.50 added to each ask and
subtracted from each bid. No quote widening or forward selection is
applied by this mode. It does not change `--repair`, `--calendar-repair`,
curve export, or any surface behavior.

With the discount known, both the quote and the shape constraints are
linear in call prices and the prepaid forward `D*F`; puts follow by
parity. A feasibility phase checks for a fit inside the original spreads,
then two linear programs find the minimum and maximum forward. The
program returns `no_feasible_forward` for a shape conflict across the
entire parity interval, distinct from `no_parity_overlap` or a numerical
failure. If zero is the lower endpoint of the closure, `lower_open=true`
means only strictly positive forwards are allowed. Bounds are reported
to numerical tolerance. The diagnostic does not claim positive-forward
feasibility for values too close to machine tolerance to resolve.

The pure `fit_forward_range(discount,pairs)` API in
`qf_forward_range` accepts one expiry with up to 192 sorted strike
pairs. The first discounted strike and adjacent strike differences must
be at least `1e-8` times the maximum of the discounted strikes and asks;
closer or badly scaled inputs return `invalid`. The calculation imposes
neither extrapolated wing behavior nor cross-expiry calendar constraints.
Run `python tools/test_forward_range.py` for the exact example and edge
cases. The optional `tools/check_forward_range_scipy.py` compares independent expiry cases to HiGHS.

### Opt-in repair with a forward adjustment

```sh
fpm run european_parity_chain -- fixtures/example_forward_range_quotes.csv fixtures/example_forward_range_rates.csv --valuation-date=2024-02-28 --spot=105 --repair --adjust-forward
```

This flag first runs the ordinary fixed-midpoint repair. If that succeeds,
it returns the same prices without changing the forward. If the midpoint
is infeasible, it projects the midpoint onto the zero-widening forward
interval and refits the call and put prices at that forward. The endpoint
may move a tiny distance toward the interior (at most 1e-10 relative) if
roundoff prevents a fit exactly at the boundary. A repair is only returned
if the fixed-forward refit succeeds on the original spreads. If no
feasible range or refit can be established, no prices are filled in.

The standard `forward` column is the forward used in the output;
`parity_midpoint` and `forward_shift` show what changed, and
`forward_selection` distinguishes `midpoint`, `adjusted`, and failure
statuses. `midpoint_min_spread_relaxation` is the widening estimate at the
original midpoint. In the example the adjusted forward is 99, fitted
calls are 15, 10, and 5, and fitted puts are 6, 11, and 16. This changes
the implied carry for that expiry, not the rate curve, and does not change
default repair, any joint fit, or the exported dividend curve.

Native callers can set `allow_forward_adjustment=.true.` on
`qf_dated_call_fit%fit_dated_calls` (the default is false).
`python tools/test_adjust_forward.py` verifies both directions of movement,
an unchanged midpoint, and failure handling. The optional HiGHS comparison
now checks 144 expiry cases, including the adjusted forwards and prices.

### Minimum widening with a flexible forward

```sh
fpm run european_parity_chain -- fixtures/example_forward_widening_quotes.csv fixtures/example_forward_range_rates.csv --valuation-date=2024-02-28 --spot=100 --forward-widening
```

This separate, diagnostic-only mode emits one row per expiry.
`minimum_widening` is the smallest common currency amount to subtract
from **each bid** and add to **each ask**, allowing the forward to vary.
It keeps parity, payoff bounds, and the observed-strike shape constraints
exact to numerical tolerance. Two further linear programs bound the
forward at that minimum widening. A zero lower bound with
`lower_open=true` excludes zero itself. If the minimum is feasible only
at zero forward, `zero_forward_infimum` reports the lower bound on
widening and leaves the positive-forward interval blank.

The original parity status and, where defined, the original midpoint
and fixed-midpoint widening are reported separately. The bundled example
has a strike-shape conflict needing 0.50 of widening with forwards in
[99,100], and a disjoint parity interval needing 1.25 with forward 102.5.
An expiry can succeed in this mode even when its original parity intervals
are disjoint. Nothing is widened, no forward is chosen, and no fitted
prices are emitted. The existing diagnostic, repair, and calendar modes
are unchanged.

Native callers can use the pure `fit_forward_widening(discount,pairs)`
function in `qf_forward_range`. It uses the same 192-knot and input-scale
limits as the zero-widening range. Run `python tools/test_forward_widening.py`
for analytic cases and `python tools/check_forward_widening_scipy.py` for
the optional independent HiGHS comparison.

## Joint European strike and calendar repair

```sh
fpm run european_parity_chain -- fixtures/example_calendar_repairable.csv fixtures/example_calendar_repair_rates.csv --valuation-date=2024-02-28 --spot=100 --calendar-repair
```

This separate mode holds each expiry's parity forward fixed. It uses the
same overlapping call and put spreads and strike constraints as
`--repair`, and adds a calendar constraint: normalized call price
`C/(D*F)` cannot decrease with expiry at fixed `K/F`. It minimizes squared
changes from the OTM midpoints in normalized price units, weighting
each quoted strike equally.

For every pair of expiries, the command evaluates the piecewise-linear
prices at the union of both sets of knots within their common **quoted**
moneyness range. This covers the full overlap, including when an
intermediate expiry has no data there. It does not extrapolate either
wing. The per-row diagnostics repeat the panel's `overlap_pairs`,
`uncovered_pairs`, and `calendar_constraints` counts. A disjoint pair is
uncovered, not certified. The check applies to this price-space
interpolation with deterministic interest and continuous dividend carry,
not an IV interpolant or cash-dividend model.

If the bounds are jointly infeasible, fitted prices remain blank and
`min_spread_relaxation` reports the minimum symmetric widening in
original price units (subtract from every bid and add to every ask across
the panel). The forwards remain fixed during this calculation, and the
widening is **not applied**. Try `fixtures/example_calendar_locked.csv`
with the same rates: both expiries fit under `--repair`, but the joint mode
reports approximately 0.9938 per bid and ask. A parity failure blocks
the joint fit instead of dropping that expiry.

The pure `fit_calendar_prices` API in `qf_calendar_fit` takes grouped
normalized strike and price arrays plus the original prepaid-forward
scale by knot. The initial dense solver supports at most 32 expiries and
192 total knots, with at least two strikes per expiry. Limits and
numerical failures are reported separately from infeasibility.
`python tools/test_calendar_repair.py` checks the CLI;
`python tools/check_calendar_fit_scipy.py` optionally compares 100 ragged
panels against independent SciPy linear programs and quadratic objectives.

### Query the repaired surface

```sh
fpm run european_parity_chain -- fixtures/example_calendar_repairable.csv fixtures/example_calendar_repair_rates.csv --valuation-date=2024-02-28 --spot=100 --calendar-repair --grid=fixtures/example_repaired_grid.csv
```

The grid file uses `date,log_moneyness`, with moneyness defined as
`log(K/F)`. With `--grid`, the joint mode emits **one row per query**;
run without it to see the per-quote fit and diagnostics. The raw
`--surface` and its grid output are unchanged.

For each date, the fit interpolates normalized call price linearly in
`K/F`, not in its logarithm. Between dates, it linearly blends the two
adjacent normalized call prices at the same `K/F`, using ACT/365F time.
This carries through the fitted strike slope bounds, convexity, and
calendar order on the covered domain, up to solver tolerance. At an
exact expiry only that expiry's observed strike range is needed; between
expiries both neighbors must cover the query. The endpoint comparison
allows only floating-point roundoff. No date or strike extrapolation is
performed; uncovered queries return `outside_grid` with blank prices.

The supplied rate curve provides `D` and the parity-fitted dividend
factors are interpolated log-linearly to provide `Q`. The output reports
`F = spot*Q/D`, the implied strike, the normalized call, and currency
call and put prices (using parity). IV is inverted from the OTM price
and has a separate `iv_status`; valid prices can be present even without
a usable IV. Failed joint fits leave all price fields blank, and an
infeasible fit still reports the minimum spread widening without
applying it. No failed query falls back to raw midpoints.

For native code, `qf_repaired_surface` provides a pure
`make_repaired_surface` constructor that takes a successful
`fit_calendar_prices` result, the same strike arrays and slice counts,
and the dates, rate curve, spot, and fitted dividend factors.
`evaluate_repaired_surface` is pure elemental. Run
`python tools/test_repaired_surface.py` to verify interpolation, IV
repricing, ragged coverage, and failure results.

### Opt-in convex quadratic interpolation

```sh
fpm run european_parity_chain -- fixtures/example_essvi_quotes.csv fixtures/example_essvi_rates.csv --valuation-date=2024-02-28 --spot=100 --calendar-repair --grid=fixtures/example_essvi_grid.csv --quadratic
```

`--quadratic` changes only off-knot strike interpolation on the jointly
repaired surface. It retains the fitted knots and replaces each chord
with a convex quadratic segment where the neighboring secants support
positive curvature. Endpoint slopes stay between -1 and 0 in
normalized units, meet the zero-strike anchor bound, and cannot step
down at a knot. Slopes can still jump: this is not a continuously
differentiable spline.

For every overlapping expiry pair, the difference on each segment of
the union strike grid is quadratic. The check evaluates both endpoints
and any interior minimum. If strike shape or calendar order cannot be
retained to numerical tolerance, the **whole panel** uses its original
piecewise-linear interpolation. With fewer than three strikes on a slice
or no usable curvature, those intervals are left linear. The extra
`interpolation` column distinguishes quadratic, no-curvature, shape
fallback, and calendar fallback outcomes. Adjacent expiry prices are
still blended linearly in normalized price, and no extrapolation is
performed. The default CLI and library behavior are unchanged.
Native callers can opt in with `quadratic=.true.` on
`qf_repaired_surface%make_repaired_surface`.

The [held-out SPXW results](docs/SPXW_HOLDOUT_BENCHMARK.md#quadratic-interpolation-and-strike-gaps)
compare both interpolation rules on the same training quotes.

### Show the range supported by fixed knots

Add `--bounds` to `--calendar-repair --grid=FILE`, with or without
`--quadratic`. The extra columns give call and put lower and upper
prices and a separate `bounds_status`. The upper call bound is the chord
through the two bracketing knots. The lower bound is the maximum of
intrinsic value and the two limits obtained by extending the neighboring
secant slopes to the query strike. At the first bracket the left limit
uses the secant from the zero-strike anchor; at the last bracket the
right limit uses slope zero. Put bounds follow by parity. Both endpoints
are attainable (to numerical tolerance) by inserting the queried strike
and joining the resulting knots with straight lines on the covered range.
At a fitted knot the interval collapses to its price.

The interval holds all repaired knots and the forward fixed for that
expiry, and imposes **strike constraints only**. The calendar-aware diagnostic below can narrow the range; there is no between-expiry bound or
strike extrapolation. An interpolated point price can still be printed
on a date with `bounds_status=not_exact_expiry`. This option does not
change the chosen price, solver, or default output. Native callers can
use pure elemental `qf_repaired_surface%evaluate_repaired_bounds`.
See the [external replay and gap-width report](docs/CBOE_SPXW_AND_PRICE_BOUNDS.md)
for market results.

### Add calendar constraints to the range

Add `--calendar-bounds` alongside `--calendar-repair --grid=FILE`. Use
`--bounds` as well to see the strike-only range side by side. This adds
`calendar_bounds_status` and four `calendar_*_bound` price columns.
It does not change the fitted prices, including when used with
`--quadratic`. The bounds use a piecewise-linear construction even
when the reported point price uses the quadratic interpolant.

For **one query at a quoted expiry**, hold the original fitted prices
and forwards fixed. Insert the same normalized strike `K/F` in each
expiry whose observed range covers it, unless already a knot. Enforce
calendar order across all overlapping expiry pairs at the union of
original and inserted knots, not just at the queried strike. The
range is sharp for this one-insertion, piecewise-linear family, to
numerical tolerance. It is not a confidence interval, a range over
all possible interpolants, or a bound after refitting within bid/ask
spreads. Different queries are optimized separately; their extrema
need not occur on the same surface. No between-expiry bound or wing
extrapolation is produced.

The native API is pure elemental
`qf_repaired_surface%evaluate_calendar_repaired_bounds`. See the
[calendar-bounds replay](docs/SPXW_CALENDAR_BOUNDS.md) for validation
and the comparison on the wide SPXW gaps.

### Diagnose strike coverage and compare SVI

`--strike-coverage` is a **qf-equity extension**, not a QuantLib port.
Add it to `--calendar-repair --grid=FILE`, optionally with `--quadratic`,
`--bounds`, or `--calendar-bounds`.

```sh
fpm run european_parity_chain -- PAIRED.csv RATES.csv --valuation-date=YYYY-MM-DD --spot=VALUE \
  --calendar-repair --grid=GRID.csv --quadratic --strike-coverage
```

The `earlier_*` and `later_*` columns report the expiry, bracket status,
two input strikes, distances below and above the slice query, total gap
in strike points, and gap divided by that expiry's forward. At a
training expiry only the earlier block is used. At a training knot the
two strikes coincide and the distances and gap are zero. At an
intermediate expiry each neighboring slice brackets **its own**
`F_slice * exp(log_moneyness)`, not the cash strike printed for the
query date. No extrapolated brackets are reported.

The `coverage_svi_*` columns show independently fitted SVI prices and
status. At an intermediate expiry they use the same calendar checks
and normalized-price interpolation as `--svi-calendar --grid`.
A bracket or SVI price can remain available when the joint fit fails.
The signed `svi_minus_repaired_*` differences are blank unless both
prices exist. The flag never changes the fitted price, switches methods,
or applies a gap cutoff. Run `python tools/test_strike_coverage.py`
for synthetic cases and see the [market replay](docs/SPXW_STRIKE_COVERAGE.md)
for the diagnostic's limits.

## Single-expiry SVI smoothing

```sh
fpm run european_parity_chain -- fixtures/example_svi_quotes.csv fixtures/example_svi_rates.csv --valuation-date=2024-02-28 --spot=100 --svi
```

The optional `--svi` mode smooths **each expiry separately**. It starts
from the ordinary fixed-forward `--repair` prices and minimizes squared
call-price errors against those repaired marks. The CSV shows repaired
and SVI call/put prices, annualized model IV, per-knot call error, RMS
price error by expiry, and `spread_excess`. The last field is the maximum
amount by which either of the two SVI leg prices misses its original
spread at that strike, or zero if both are inside to roundoff. Smoothing
is not constrained to stay inside the original spreads.

The model is the raw SVI total-variance smile of
[Gatheral and Jacquier](https://arxiv.org/abs/1204.0646), parameterized
by minimum total variance `theta` instead of the conventional intercept
`a = theta - b*sigma*sqrt(1-rho**2)`. The other CSV parameters are
`b, rho, m, sigma`. A bounded, deterministic multistart least-squares
solver retains its best shape-checked fit. `optimizer_converged=false`
means the best improving iterate passed the shape check but the
optimizer did not establish convergence. Inspect the price errors
rather than treating the parameters as unique. Exact constant-variance
smiles use the canonical `b=0` case.

The check uses the analytic Black density factor and a derivative bound
to subdivide the entire observed log-moneyness interval, not just the
quoted knots. It also checks endpoint slopes and the zero-strike price
anchor. A fit that violates the check or cannot be verified within its
numerical budget is not used. This is a bounded-domain numerical check,
not a claim about wing extrapolation or cross-expiry calendar arbitrage.
Failed repairs or failed SVI fits leave SVI price fields blank.

Add `--grid=fixtures/example_svi_grid.csv` to the command for query-only
output. The input header is `date,log_moneyness`, where moneyness uses
`log(K/F)`. Only exact quoted expiries and strikes within that expiry's
observed range are covered; the benchmark at off-knot strikes is linear
interpolation of the repaired call prices in strike. Existing surface
and repair modes are unchanged.

Native callers can use pure `fit_svi_prices` in `qf_svi` with sorted
log-moneyness and call prices divided by `D*F`, then use pure elemental
`evaluate_svi`. The fitter accepts 5 to 192 knots with at least 0.02
log-moneyness span, minimum spacing 1e-8, and absolute log-moneyness no
greater than 5. It needs an informative Black IV at the knot nearest
the forward to initialize the search. The practical parameter bounds are
`theta` between 1e-10 and 16, `b` up to 3, `abs(rho)` about 0.99 or less,
`abs(m)` no greater than 6, and `sigma` between 1e-4 and 6.
Run `python tools/test_svi.py` for recovery, grid, and spread-miss
checks. A native test also rejects a density violation between endpoints.

### Calendar diagnostics and SVI prices between expiries

```sh
fpm run european_parity_chain -- fixtures/example_svi_calendar_ordered.csv fixtures/example_svi_calendar_rates.csv --valuation-date=2024-02-28 --spot=100 --svi-calendar
```

This separate mode fits the same single-expiry smiles as `--svi` and
reports **every pair of expiries**, including nonadjacent pairs. It checks
that later total variance is at least earlier total variance at the same
`log(K/F)` throughout their common range. The checker evaluates the
variance gap and uses a Taylor lower bound, with bounds on the difference
in curvature, to subdivide any interval that is not yet verified. It
allows tangencies and uses an absolute total-variance tolerance of
`1e-10`. The reported worst sampled gap is a diagnostic or crossing
witness, **not** a claimed exact extremum.

- `ok`: calendar order checked over the common range to numerical tolerance.
- `calendar_crossed`: a sampled variance gap violates calendar ordering.
- `calendar_unverified`: no crossing was found, but the numerical check
  could not establish order within its subdivision budget.
- `no_overlap`, `slice_unavailable`: the pair could not be compared.

Add `--grid=fixtures/example_svi_calendar_grid.csv` for query-only output.
Dates exactly on a fitted expiry use that expiry's SVI smile. Between
expiries the two **adjacent** smiles must pass the calendar check, and
both must cover the requested moneyness. The code blends normalized
Black call prices with a linear ACT/365F time weight at fixed
moneyness, following the price-space approach in
[Gatheral and Jacquier, Lemma 5.1](https://arxiv.org/abs/1204.0646).
The blend preserves the endpoint strike constraints on that range.
It uses the supplied discount curve and log-linear interpolation of
the fitted dividend factors for currency prices, and inverts IV from
the blended OTM leg. IV status is separate from price status.

There is no bridging of a failed intervening expiry or extrapolation in
date or strike. A crossed or inconclusive adjacent pair yields no
between-expiry price, even at a point where that pair happens to be in
order. These are local interpolation checks: inspect the all-pairs
report before treating a panel as calendar-ordered across nonadjacent
expiries. There is no joint recalibration, tail claim, or change to
`--svi` and the nonparametric repaired surface.

Native callers can use the pure elemental `check_svi_calendar` in
`qf_svi` on two fitted slices in expiry order. Run
`python tools/test_svi_calendar.py` for the independently priced grid
and the hidden-crossover example; calendar tangencies and exhausted
numerical budgets are also tested by `fpm test`.

## Joint shared-skew SSVI calibration

```sh
fpm run european_parity_chain -- fixtures/example_ssvi_quotes.csv fixtures/example_svi_calendar_rates.csv --valuation-date=2024-02-28 --spot=100 --ssvi
```

This optional mode calibrates the whole panel to the fixed-forward repaired
call prices, with **equal weight per knot in currency price units**. It uses
the [Gatheral–Jacquier SSVI model](https://arxiv.org/abs/1204.0646) with
shared `rho, eta, gamma` and one ATM variance `theta` per expiry:

```text
phi(theta) = eta / (theta**gamma * (1+theta)**(1-gamma))
z = k * phi(theta)
w(k,theta) = theta/2 * (1 + rho*z + sqrt(1 + 2*rho*z + z*z))
```

The calibration uses nonnegative increments in `theta`, so ATM total
variance cannot fall across expiries. The tempered power law has
`d(theta*phi)/d(theta) / phi = (1-gamma)/(1+theta)`. The bounds
`0 <= gamma <= 0.5`, `abs(rho) <= 0.99` and `0 <= eta <= 1.4142`
satisfy the sufficient calendar and butterfly conditions: `theta*phi`
is at most `eta`, and `theta*phi**2` is at most `eta**2`. The constraints
are built into the search rather than checked only at quoted strikes.
The conservative bound on `eta` can exclude some otherwise admissible
smiles. The bounded multistart least-squares fit reports its price RMS
and whether the selected run established optimizer convergence.

The CSV puts the joint SSVI prices next to the independent SVI prices and
the repaired quotes. Spread excess is the amount by which either fitted
leg misses its original spread, or zero if both fit to numerical
tolerance. `additional_spread_excess` is how much worse that miss is
than for independent SVI (blank if the comparison fit is not available).
A constrained fit may still leave the spreads; this mode neither widens
quotes nor changes forwards. If any repair fails, the joint fit is
blocked instead of silently dropping the expiry.

Native callers can use the pure `fit_ssvi_prices` and pure elemental
`evaluate_ssvi` from `qf_ssvi`. The fit takes 2 to 16 ordered expiries,
3 or more quotes per expiry, and at most 512 total knots. Use normalized
calls `C/(D*F)`, log-forward moneyness `k = log(K/F)`, and one prepaid
forward `D*F` per expiry to recover the currency weights. Each expiry
needs an informative near-forward IV for initialization and at least
0.02 log-moneyness span. The CLI reports the fit at quoted strikes and
expiries only; it does not offer new interpolation or extrapolation
options. Independent SVI and existing surface modes stay unchanged.
`python tools/test_ssvi.py` checks recovery and a panel with conflicting
skews; `python tools/check_ssvi_scipy.py` optionally compares independent
least-squares solutions.

## eSSVI and a held-out comparison

```sh
fpm run european_parity_chain -- fixtures/example_essvi_quotes.csv fixtures/example_essvi_rates.csv --valuation-date=2024-02-28 --spot=100 --essvi --holdout
```

Use `--essvi` to fit all quotes and compare with shared-skew SSVI, or add
`--holdout` to withhold every fourth interior strike at each expiry
(never the first or last). The withheld quotes are not used to infer
the forward, repair prices, initialize a fit, or calibrate either
model. The output has one row per quote and labels it `training` or
`held_out`. OTM errors are relative to the repaired price on the
training set and to the original OTM midpoint on the holdout. Spread
excess checks both original legs. The models use the same training
repairs, fixed forwards, and equal weights per currency price error.

This is a restricted joint eSSVI fit: the skew `rho` varies across
expiries, while the tempered power-law shape parameters `eta, gamma`
are still shared. Let `psi = theta*phi(theta)` and `s = rho*psi`.
Nonnegative ATM-variance increments make `theta` and `psi` nondecreasing,
and declining `phi` plus `abs(delta s) <= delta psi` enforce the
sufficient calendar condition for increasing `theta`; equal
`theta` gives identical slices. These restrictions are built into
every candidate using `delta s = u*delta psi` with `abs(u) <= 0.99`.
See [Pasquazzi's corrected calendar conditions](https://www.boa.unimib.it/handle/10281/457280).
The per-slice butterfly bounds are the same as in the shared-skew
[Gatheral–Jacquier model](https://arxiv.org/abs/1204.0646).

The joint price optimization starts with the nested SSVI fit and
keeps it if the expiry-specific model does not improve training
error. `used_shared_skew` distinguishes that outcome.
`optimizer_converged` refers to the chosen eSSVI or nested fit.
The synthetic changing-skew panel is a recovery check, not a claim of
generalization on live quotes. In the bundled holdout, eSSVI misses
0 of 12 spreads versus 12 of 12 for SSVI. A regression deliberately
changes withheld quotes to verify that fitted prices and parameters
do not change.

Use the pure `fit_essvi_prices` and pure elemental `evaluate_essvi`
in `qf_ssvi` for native callers. The fit returns the nested
`baseline` along with the expiry-specific `theta` and `rho` values.
The same SSVI input limits apply to the training panel. This CLI
comparison uses only the quoted expiries and strikes.
Run `python tools/test_essvi.py` for recovery, holdout, and leakage
checks.

### Query the fitted eSSVI surface

```sh
fpm run european_parity_chain -- fixtures/example_essvi_quotes.csv fixtures/example_essvi_rates.csv --valuation-date=2024-02-28 --spot=100 --essvi --grid=fixtures/example_essvi_grid.csv
```

The grid CSV uses `date,log_moneyness` with moneyness `log(K/F)`.
At a quoted expiry the query uses its fitted eSSVI node and that
expiry's strike range. Between adjacent expiries both must cover the
moneyness. There is no extrapolation in date or strike. This mode fits
all quotes and is separate from the `--holdout` comparison.

Between dates, `theta` is linear in ACT/365F time. Keep the fitted
`psi(theta)` law, and interpolate `s = rho*psi` linearly **in psi**,
not in time or directly in rho. With this construction, intermediate
nodes obey the same sufficient calendar condition as the fitted
nodes (`abs(delta s) <= delta psi` and nonincreasing `phi`).
Equal-variance intervals retain an unchanged smile. Prices use the rate
curve at the query date and log-linear interpolation of the fitted
dividend factors. Annualized IV comes directly from model total
variance. The output includes the bracket expiries, forward, implied
strike, both prices, IV, and the interpolated `theta` and `rho`.

The grid also reports the jointly repaired, piecewise-linear price
benchmark from `--calendar-repair`, with independent status and the
call-price difference where both models price. If joint repair is
infeasible or over its size limit, the benchmark is blank without
suppressing a valid eSSVI result. A computed minimum spread widening
is reported but never applied. The comparison is not a guarantee
that eSSVI stays within bid–ask spreads; use the nodal or holdout
output to see misses against quoted spreads.

For native use, `qf_ssvi%interpolate_essvi_node` is pure elemental
and takes a fitted surface, a left-expiry index, and a time weight in
[0,1]. Price the returned node with `evaluate_ssvi`, using its rho
and the common eta and gamma. Run `python tools/test_essvi_grid.py`
for independent prices and IVs, ragged coverage, and the repaired
benchmark.

## Real-market holdout benchmark

The [SPXW benchmark](docs/SPXW_HOLDOUT_BENCHMARK.md) compares independent
SVI, SSVI, eSSVI and joint price repair on real paired bid–ask quotes.
The archive includes the benchmark runner and aggregate results, not
the underlying market data. The [training-density follow-up](docs/SPXW_TRAINING_DENSITY.md)
replays the same holdouts using 19, 25, and 31 training strikes per expiry.
The [full 127-date replay](docs/SPXW_FULL_ARCHIVE.md) compares SVI and
quadratic repair at 25 and 31 training strikes, including coverage,
date-level wins, and error by strike-gap width. It does not change the
default interpolant.

## American options with piecewise forward rates

```sh
fpm run american_chain -- fixtures/example_american_curve_chain.csv fixtures/example_american_curve_cash.csv --valuation-date=2024-02-28 --curve=fixtures/american_curve_discounts.csv --bid-ask
```

The optional `--curve=FILE` belongs to dated mode and requires
`--valuation-date=YYYY-MM-DD`. The curve CSV uses the same `date,discount`
format as `european_curve_chain`. Drop the per-option `rate` column in
this mode:

```text
id,exercise,side,spot,strike,expiry,dividend_yield,bid,ask,schedule
```

The dated cash schedule format stays the same. One curve is used for all
rows, including European rows handled by the finite-difference solver.
Without `--extrapolate`, dates after the last curve pillar get
`beyond_curve_last_pillar`; the last row of the example demonstrates this.
With `--extrapolate` the final forward rate is held constant. The
`--bid-ask`, `--refine`, and `--concentrated` flags all work on the same
rate path. The flat-rate input schemas and output columns are unchanged.

Fortran callers can pass a dated `discount_curve` to the pure elemental
`curve_fd_price` and `curve_fd_iv` functions in `qf_curve_fd`. They use
American exercise by default; pass `american=.false.` for finite-difference
European valuation. Cash dividends, continuous dividend yield, and
`concentrated=.true.` can be used together. Dates and optional cash
schedules use Actual/365 Fixed. Use `make_dated_cash_dividends` to convert
one dated schedule for the chosen valuation date and expiry. Run
`fpm run --profile release american_curve` for a self-contained Fortran
example.

In contrast to the analytic European engine, the American engine uses
the **whole forward-rate path**, not just the discount to expiry. The
time grid lands exactly on each rate breakpoint or cash jump. When they
coincide the cash jump is applied once. Deterministic boundary values
(and the zero-volatility price) account for the rate path, cash events,
and the best exercise time across all intervals. Flat curves collapse
to one interval and reuse the flat-rate solver. The low-level
`discount_forward_path` export lets Fortran callers inspect the
interval end times and continuously compounded forward rates.

The archive includes 16 benchmarks against QuantLib 1.41's finite-difference
engine, covering American and European exercise, negative forward rates and
cash dividends. On the test grid the maximum absolute differences were
0.00138 per share for price, 4.12e-5 for delta and 4.18e-6 for gamma. A
separate zero-volatility test compares two curves with the same terminal
discount and different optimal exercise times. The example program also
shows a nonzero-volatility price difference and inverts that price back to
its starting volatility.

## Fortran API

```fortran
use qf_equity, only: dp, qf_call, bsm_result, iv_result, &
    bsm_price_greeks, bsm_implied_vol
implicit none
type(bsm_result) :: g
type(iv_result) :: iv

g = bsm_price_greeks(qf_call, 100.0_dp, 100.0_dp, 1.0_dp, &
    0.0_dp, 0.0_dp, 0.20_dp)
iv = bsm_implied_vol(qf_call, 100.0_dp, 100.0_dp, 1.0_dp, &
    0.0_dp, 0.0_dp, g%price)
print *, g%price, g%delta, iv%vol  ! about 7.96556746, 0.53982784, 0.20
```

- `black_price(side,forward,strike,discount,stddev)` uses total standard
  deviation (annual volatility times square root of years), not annual vol.
  It returns NaN on invalid inputs.
- `bsm_price_greeks(side,s,k,t,r,q,vol)` returns price, spot delta and gamma,
  vega, calendar theta (minus maturity derivative), and rho holding dividend
  yield fixed. Vega and rho are per unit change, not per percentage point.
  Theta is per year. At expiry or zero total volatility only price is
  reported; Greeks are NaN. Extremely small total volatility below 1e-100
  also returns price only.
- `bsm_implied_vol(side,s,k,t,r,q,quote[,quote_tol])` returns annualized vol,
  price residual, a status, and a local quote-sensitivity diagnostic
  (`vol_uncertainty = price tolerance / vega`). The tolerance is an absolute
  price perturbation, not a solver tolerance or a confidence interval.
  Default: 1e-12 times the larger discounted leg, with a floating-point
  floor based on the price; pass half the bid–ask spread or a tick-based
  tolerance if appropriate.
- `bsm_chain(side,s,k,t,r,q,quote,iv,g)` is an elemental subroutine accepting
  arrays of the same shape and scalar inputs broadcast over the batch.
  It returns the IV result and Greeks at the recovered volatility for each
  row. Neither a bad record nor a missing value aborts the batch.
- `status_name` converts status constants into the strings used by the demo.

IV statuses: `ok`; `invalid`; `outside_bounds`; `at_lower_bound` (zero
volatility); `at_upper_bound` (no finite volatility); `ill_conditioned`
(the reported number may be too sensitive to price, or unavailable);
`no_convergence`; `expired` (matching payoff but IV is not identifiable).
The diagnostic flags sensitivity above 0.01 absolute annual vol.
Below intrinsic or above the upper bound is rejected strictly; the
library never clips market quotes. For deep in-the-money options, rounding
away the time value in the input quote cannot be undone; supply the
out-of-the-money counterpart when available.

The first release assumes positive spot/forward/strike and discount factor,
flat continuous rates and dividend yield in the spot wrapper, and no
calendar conventions, discrete dividends or American exercise in the pricing kernel.
Numerical input guardrails: spot/forward/strike/discount in [1e-100,1e100],
total standard deviation in [0,32], rates in [-1e6,1e6], maturity zero or
[1e-16,1e6] years, and absolute rate-time and carry-time products at most 100.
Prices so far in the tails that the normalized premium underflows can round
to zero. Tiny- or large-input guardrails are not meant as market limits.

## Volatility smiles and surfaces

The `qf_surface` module supports either absolute strike (`axis_strike`) or
log-forward-moneyness (`axis_log_moneyness`, coordinate `log(K/F)`). All
public scalar numerical evaluations are explicitly `pure elemental` so
the same call handles scalars and arrays. Constructors and calibration with
array inputs are `pure`. Pricing and IV in `qf_equity` are now explicitly
`pure elemental` too; the scalar and CSV interfaces are unchanged.

- `make_smile(time,x,vol,axis,smile,status)` builds an exact interpolating
  smile from supplied annualized IVs. Supply at least two strictly increasing
  coordinates. Within a slice it interpolates **total variance**, not IV.
- `calibrate_smile_bsm(spot,time,rate,yield,side,strike,quote,axis,smile,row_status,status[,quote_tol])`
  recovers one implied vol per quote, then builds the smile. Select one quote
  per strike (prefer the out-of-the-money quote), and supply sorted unique
  strikes for one expiry. Any non-OK quote makes the constructor fail with
  `vol_bad_quotes`; inspect `row_status`, filter/review explicitly, and retry.
  There is no smoothing, parametric fit, or silent arbitrage repair.
- `make_surface(slices,surface,status)` accepts one or more slices in
  strictly increasing maturity order, all with the same coordinate type.
  Slices can have different strike grids. Queries between two expiries
  interpolate their variances at the same coordinate.
- Use `evaluate_smile(smile,x[,flat_wings])`,
  `evaluate_surface(surface,t,x[,flat_wings,flat_long_vol])`, or
  `evaluate_surface_for_strike(surface,t,strike[,forward,flat_wings,flat_long_vol])`.
  The last requires a forward for log-moneyness. These return `vol_point`
  with `variance`, `volatility`, and `status`. By default, a query outside the
  relevant strike range or after the last expiry returns `vol_outside_grid`
  and NaNs. The optional switches extend edge IV in strike and last-expiry IV
  in time, independently. Below the first expiry, the surface interpolates
  variance from zero, so vol is constant there (including the limit at zero).
- `check_smile_butterfly(smile[,forward,subdivisions,tolerance])` samples
  normalized call spreads and butterfly convexity over the quoted region
  (eight subdivisions per strike interval by default). Supply the forward
  in absolute-strike mode. It reports the tested counts and violations.
  `check_surface_calendar(surface[,tolerance])` looks for a decrease in
  total variance at fixed log-forward-moneyness, assuming proportional
  carry. It checks the union of adjacent slices' knots over the overlap and
  counts uncovered expiry pairs. It is deliberately not applied in
  strike-coordinate mode, where fixed strike does not imply fixed
  moneyness with changing forwards. Defaults for butterfly slope and
  calendar variance tolerance are 1e-9 and 1e-12, respectively.
  No algorithm here guarantees an arbitrage-free surface: the butterfly
  report is sampled, diagnostics do not certify all intermediate
  maturities or extrapolated wings, and model assumptions matter.

Run `fpm run smile_surface` for a complete example: generate two synthetic
fpm run american_tree
fpm run american_fd
fpm run cash_dividend
fpm run american_iv
chains, solve their IVs, check the two slices and calendar, and price a call
at an intermediate maturity with the interpolated variance. The surface
tests also compare 72 strike-coordinate variance/vol queries to pinned
QuantLib 1.41 BlackVarianceSurface with constant wings and constant
long-expiry vol. Regenerate via `python tools/generate_surface_quantlib.py`.
Additional analytic tests cover differing strike grids, flagged calendar and
butterfly violations, and direct elemental use of pricing, IV, and surfaces.

## American exercise: binomial tree

`qf_tree` provides a native recombining lattice for calls and puts with flat
rates, continuous dividend yield, and constant volatility. It is a numerical
benchmark for a later finite-difference engine. It does not yet model
discrete cash dividends or compute American Greeks.

- `binomial_price(side,s,k,t,r,q,vol,steps[,american,scheme])` returns
  `tree_result` with `price`, `status`, and `exercise_now`. American exercise
  is the default; set `american=.false.` for European exercise. The American
  rollback takes the maximum of immediate payoff and continuation at each
  tree node. The time-zero exercise flag excludes numerical ties.
- Default `tree_crr` uses the standard martingale-matching CRR probability
  `(exp((r-q)*dt)-exp(-h))/(exp(h)-exp(-h))`, where `h=vol*sqrt(dt)`.
  `tree_ql_crr` uses QuantLib 1.41's log-drift convention for finite-step
  cross-checks; the two schemes need not have the same finite-step price.
- `refine_binomial(...,steps[,american,scheme])` returns the `steps` and
  `2*steps` prices and their absolute difference. Tree prices can oscillate
  with step count; the difference is not an error bound.
- Both entry points are explicitly `pure elemental`. Work is quadratic in
  steps, storage is linear, and `tree_max_steps=8192`. A step whose up/down
  moves fail to bracket the per-step growth returns `tree_bad_probability`
  rather than clipping the probability; try more steps. Extremely small
  jumps, more than 300 log units from root to an extreme tree node, or total
  standard deviation above 32 return `tree_resolution`. General input
  guardrails match the European market ranges, except that no forward input
  is needed. For expiry use intrinsic value. At zero volatility the American
  price is the maximum discounted intrinsic over the full exercise window,
  including a possible interior stationary time.
- Run `fpm run american_tree` to see the refinement of an American put and
fpm run american_fd
fpm run cash_dividend
fpm run american_iv
  the no-dividend American/European call equality.

The tree fixtures reproduce 96 QuantLib 1.41 lattice results and also compare
the default CRR at 4096 steps to 16 QuantLib finite-difference American
prices and 16 analytic European prices. In the included grid the largest
price differences were 0.00210 and 0.00123 respectively; these are
observations on the fixture set, not error guarantees. Independent checks
include one-step prices, forward put–call parity, immediate exercise, option
expiry, the zero-volatility interior optimum, and invalid probability.
Regenerate with `python tools/generate_tree_quantlib.py`. The tree code is
an original implementation, referencing the documented QuantLib conventions
([source](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/lattices/binomialtree.cpp))
for comparison, without redistributing QuantLib code.

## American exercise: Barone–Adesi–Whaley

This is a **direct QuantLib port** of the pricing algorithm in
`BaroneAdesiWhaleyApproximationEngine` from QuantLib 1.41, not a port of
its C++ API. It adds an explicitly selected price-only approximation for
flat nonnegative rates, continuous dividend yields, and constant
volatility. It does not change the finite-difference engine or the
existing American implied-volatility workflow.

```sh
fpm run american_baw -- fixtures/example_american_baw.csv
```

The CSV columns are `id,side,spot,strike,years,rate,dividend_yield,vol`.
Rates and volatility are in decimals; side is `C` or `P`. The output
includes status, price, branch, and the approximate exercise boundary
where the algorithm computes one. No Greeks, implied volatility, dated
curves, or cash-dividend schedule are accepted by this engine. Use
the finite-difference engine for cash dividends or when approximation
error is material. The pure elemental Fortran API is `qf_baw%baw_price`.

See [the BAW port notes](docs/BAW_QUANTLIB_PORT.md) for provenance,
supported limits, the direct QuantLib comparisons, and the separate
speed and accuracy benchmark against finite differences.

## American exercise: Bjerksund–Stensland

This is a **direct QuantLib 1.41 port** of the Bjerksund–Stensland
price calculation, including the put-call transformation and
approximate exercise trigger. Unlike BAW it has no boundary root
iteration. Use the same price-only input CSV as for BAW:

```sh
fpm run american_bjerksund -- fixtures/example_american_baw.csv
```

The pure elemental Fortran API is
`qf_bjerksund%bjerksund_price`. The engine is opt-in and accepts
flat nonnegative risk-free rates, continuous dividend yields, and
constant volatility. No cash-dividend schedules, Greeks, forward
curves, or implied-volatility solves are included in this entry
point. Existing engines and defaults are unchanged.

See [the direct port and comparison](docs/BJERKSUND_QUANTLIB_PORT.md)
for validation against QuantLib 1.41 and side-by-side errors for
both approximations against refined finite differences.

### 50/50 American price benchmark

This **qf-equity validation extension is not a QuantLib port**. It compares
BAW, Bjerksund–Stensland, and the simple average of their prices against
two QuantLib 1.41 fixed-point settings. The blend is benchmark-only;
no production pricing engine or default changed.

```sh
fpm run american_qdfp_benchmark --profile release
```

See [the fixed-point benchmark report](docs/AMERICAN_QDFP_BENCHMARK.md)
for results, exercise checks, and fixture regeneration.

## American exercise: accurate fixed point

The opt-in `american_qdfp` program is a **direct QuantLib 1.41 port**
of the accurate fixed-point American pricing core for flat rates,
continuous dividend yields, and constant volatility:

```sh
fpm run american_qdfp -- fixtures/example_american_baw.csv
```

The `pure elemental` API is `qf_qdfp%qdfp_price`. See
[the fixed-point port notes](docs/QDFP_QUANTLIB_PORT.md) for the original
sources, input limits, and validation. The existing finite-difference
and discrete-cash-dividend pricers are unchanged.

## Optional Bermudan exercise on business days

This **qf-equity extension is not a QuantLib port**. Supply an
`exercise_schedule` to the finite-difference pricer to allow early exercise
only at specified times. The business-day helper excludes weekends and
caller-supplied closures; it is not a built-in exchange calendar. The default
without a schedule remains continuous American exercise.

```sh
fpm run daily_exercise_benchmark --profile release
```

See [the daily exercise benchmark](docs/DAILY_EXERCISE_BENCHMARK.md) for
the API, cash-event ordering, and the effect of the valuation-day cutoff.

### Weekend and holiday variance sensitivity

An optional `variance_clock=` changes when stock variance accrues,
without changing calendar-time interest, carry, dividends, or exercise
dates. The benchmark reports both fixed weekday volatility and fixed
total expiry variance. It is a **qf-equity extension**, not a QuantLib port.

```sh
fpm run weekend_variance_benchmark --profile release
```

See [the variance-clock benchmark](docs/WEEKEND_VARIANCE_BENCHMARK.md)
for assumptions and results. Defaults are unchanged.

### Mixed call/put strips with fixed point

This **qf-equity extension** batches the existing QuantLib pricing port;
it does not translate another engine. Use it when all strikes share
the same spot, expiry, rates, continuous yield, and volatility:

```sh
fpm run american_qdfp_strip -- 100 1 .05 .02 .25 fixtures/example_qdfp_strip.csv
fpm run qdfp_strip_benchmark --profile release
```

See [the strip benchmark](docs/QDFP_STRIP.md) for the `pure` array API,
timings, and exercise-ordering checks.

### Mixed cash-dividend strips with finite differences

This **qf-equity extension** batches the native finite-difference
engine on a shared concentrated mesh. It supports a common cash
dividend schedule, unlike the fixed-point strip.

```sh
fpm run american_fd_cash_strip -- 110 .0767123287671233 .05 0 .25 1024 2048 fixtures/example_fd_strip_cash.csv fixtures/example_qdfp_strip.csv
fpm run fd_cash_strip_benchmark --profile release
```

See [the cash-dividend strip notes](docs/FD_CASH_STRIP.md) for inputs,
numerical differences from the scalar mesh, and Linux timings.

For a different volatility at each strike, pass `row` in place of the
volatility argument and use an `id,side,strike,vol` CSV:

```sh
fpm run american_fd_cash_strip -- 100 .5 .05 0 row 2048 4096 fixtures/example_fd_smile_cash.csv fixtures/example_fd_smile_strikes.csv
```

See [the strike-specific volatility study](docs/FD_SMILE_STRIP.md) for
independent quadrature checks, exercise reversals, and timing.

### Exercise conventions in bid–ask implied volatility

This **qf-equity extension** passes exercise schedules and variance
clocks through the existing finite-difference IV, bid–ask and grid
refinement APIs. Dated `american_chain` inputs can opt into
`--daily-exercise` and `--closed-variance-weight=WEIGHT`. The
defaults and the CSV column formats are unchanged.

See [the IV convention comparison](docs/AMERICAN_IV_CONVENTIONS.md)
for the command, model assumptions, and endpoint diagnostics.

### Real SPY quote replay

The [SPY convention study](docs/SPY_IV_CONVENTION_REPLAY.md) replays
historical option bids and asks under the same five exercise/variance
conventions. It compares two dividend eves with week-after controls
and a Cboe timestamp-matched control. This is a validation extension,
not a QuantLib port. The source ZIP contains the replay tools and
aggregate results, not the market data.

## Finite differences for European and American exercise

`qf_fd` adds a dependency-free, one-dimensional Black–Scholes–Merton solver
for flat rates, continuous dividend yield, and constant volatility.

- `finite_difference_price(side,s,k,t,r,q,vol,space_steps,time_steps[,american,domain_sd])`
  is `pure elemental`. It returns an `fd_result` with price, spot delta,
  spot gamma, a status, and numerical diagnostics. American is the default;
  pass `american=.false.` for European exercise. At expiry or zero vol
  it returns the deterministic price and NaN Greeks.
- The grid is uniform in log spot, centered at the current spot. Choose an
  even number of spatial intervals (16–4096) and 1–16384 time intervals. The
  log-domain half-width includes log-moneyness, drift, and by default
  eight standard deviations; optional `domain_sd` is 4–16. Refine space and
  time together and check the domain when pricing unusual markets.
- Two backward-Euler half steps damp the terminal payoff kink before the
  centered Crank–Nicolson time scheme. If centered drift would produce a
  negative transition weight, the spatial stencil uses one-sided drift.
  The stock-fitted stencil reproduces the drift of the stock itself,
  including in the one-sided fallback, to avoid low-volatility price bias.
  If the time step would give a negative explicit weight, the step uses
  more implicit weighting. These fallbacks are reported as
  `one_sided_drift` and `extra_implicit`, respectively.
- American exercise uses policy iteration to solve the discrete
  complementarity problem, with a native pure tridiagonal solver, not
  a single European solve followed by payoff clipping. The result reports
  the maximum policy iterations at any time step. For European exercise
  this count is zero. Failures return `fd_bad_grid` or `fd_no_convergence`
  rather than a partial price.
- At the grid boundaries the solver uses the discounted deterministic
  payoff consistent with the exercise style. Delta and gamma are extracted
  from local log-grid differences; treat gamma near the exercise boundary
  or expiry as grid-sensitive. Numerical limits include a half-width of
  100 log units and positive total volatility in [1e-12,32]. If a negative
  rate makes `(-r)*dt >= 0.5`, increase the time steps.

Run `fpm run american_fd` for coarse/fine prices and the tree comparison.
fpm run cash_dividend
fpm run american_iv
At 1200 spatial and 1250 time intervals, the largest price differences on
the included grid were 0.00226 versus 16 analytic European prices and
0.00271 versus 16 QuantLib 1.41 finite-difference American prices. The
largest difference versus the 4096-step American tree was 0.00481. These
are fixture observations, not error guarantees. The tests also cover
European delta and gamma, parity, immediate exercise, grid refinement,
fallbacks, and the exercise-row tridiagonal solve.

## Discrete cash dividends

Construct a schedule once with the `pure` subroutine
`make_cash_dividends(times,amounts,schedule,status)` from `qf_fd`, then pass it
as `dividends=schedule` to `finite_difference_price`. The pricer remains
`pure elemental`: a scalar schedule can be shared across an array of
contracts, or each contract can have its own schedule. The continuous
yield argument remains separate. Use zero yield if the explicit cash
payouts fully represent the intended distributions.

```fortran
use qf_equity, only: dp, qf_call, qf_ok
use qf_fd, only: cash_dividends, fd_result, make_cash_dividends, finite_difference_price
implicit none
type(cash_dividends) :: schedule
type(fd_result) :: option
integer :: status

call make_cash_dividends([0.2_dp,0.7_dp], [1.25_dp,1.50_dp], schedule, status)
if (status /= qf_ok) error stop 'invalid cash dividends'
option = finite_difference_price(qf_call,100._dp,100._dp,1._dp,.04_dp,0._dp,.2_dp,600,800,dividends=schedule)
print *, option%price, option%status
```

- Times are year fractions from valuation, in strictly increasing order.
  Ex dates must lie strictly between valuation and expiry. Supply
  nonnegative amounts per share. Combine cash amounts on the same date
  before construction. The schedule accepts at most 256 entries; zero
  amounts do not create jumps. No calendar or same-day ordering is inferred.
- The solver lands on each ex date and evaluates continuation at
  `max(S-D,0)`, with stock-price interpolation and an absorbing-zero
  boundary. An American holder can instead exercise immediately before the
  stock drop. Damping restarts after a jump in the backward solve. The
  deterministic zero-volatility path also accounts for both sides of every
  event and optimizes exercise between events.
- This is a fixed-cash **spot-jump** model, not QuantLib's alternative
  escrowed-dividend model (available as an explicit [FD option](docs/ESCROWED_DIVIDENDS.md)).
  The binomial engine and the analytic BSM IV API
  still use continuous yields only; use the finite-difference IV API below
  to invert cash-dividend prices. The historical finite-difference
  benchmarks above also assume continuous yields only.
- Try `fpm run cash_dividend` for a short-dated call with early exercise
fpm run american_iv
  just before a large dividend. The regression grid compares 24 prices and
  Greeks with [QuantLib 1.41's Spot engine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdblackscholesvanillaengine.hpp),
  including multiple, closely spaced, and near-expiry payouts. Its worst
  absolute differences were about 0.000424 in price, 0.000030 in delta, and
  0.000067 in gamma for the grids tested. These are not accuracy guarantees.
  Regenerate with `python tools/generate_cash_quantlib.py`.

## American options with dated continuous dividend yields

Use `--dividend-curve=FILE` with `--valuation-date` and omit the
`dividend_yield` column from the chain. The dividend curve takes the
same `date,discount` CSV as in the European example, where the factors
are `Q(T) = exp(-integral(q(u), u=0..T))`. You can use it with a scalar
interest rate or an interest curve. When both curves are supplied, the
chain header is `id,exercise,side,spot,strike,expiry,bid,ask,schedule`.
Cash dividends may still be supplied by schedule; avoid counting the same
dividends in both the continuous yield and the cash schedule.

```sh
fpm run american_chain -- fixtures/example_american_yield_curve_chain.csv fixtures/example_american_yield_curve_cash.csv --valuation-date=2024-02-28 --curve=fixtures/american_curve_discounts.csv --dividend-curve=fixtures/american_yield_curve_factors.csv --dividend-extrapolate --concentrated --bid-ask
```

`--dividend-extrapolate` extends only the last forward dividend yield,
independently of `--extrapolate` on the interest curve. Without it, affected
rows return `dividend_beyond_curve_last_pillar`. Bid–ask IV and grid
refinement use the same pair of curves in every solve.

The pure elemental `curve_fd_price` and `curve_fd_iv` also accept a
`discount_curve` for the fifth argument instead of a scalar yield.
Both curves must have the same valuation date. Lower-level solvers can
take a `yield_path` alongside the optional `rate_path`, with paths built
by `discount_forward_path`. When supplied, a path replaces its scalar
counterpart. The FD solver takes steps at the union of interest rate changes,
yield changes, and cash ex-dates. At coincident events it applies the cash
jump once and evaluates American exercise on both sides. It also uses
the full curves when determining optimal exercise at zero volatility,
rather than substituting the rates averaged to expiry.

The included 16 QuantLib 1.41 FD references cover American and European
calls and puts, with and without cash jumps. At 900 space by 1400 time
steps on the concentrated mesh, the largest absolute differences were
0.00121 in price, 0.000042 in delta, and 0.0000046 in gamma. These are
benchmark results, not error bounds. Regenerate the fixtures with
`python tools/generate_american_yield_curve_quantlib.py`.

## American and cash-dividend implied volatility

`qf_fd_iv` inverts the same finite-difference engine used for pricing:

```fortran
fit = fd_implied_vol(side,s,k,t,r,q,quote,space_steps,time_steps, &
                     dividends=schedule,quote_tol=0.01_dp)
```

The function is `pure elemental`, so a scalar schedule can be shared by
an array of contracts. American exercise is the default; use
`american=.false.` for European options with cash dividends. The optional
`domain_sd` forwards the same grid control as pricing. An optional
`max_vol` sets the annualized search cap; the default is the smaller of
2.0 and 4.0 divided by the square root of maturity.

The algorithm prices zero volatility and nine positive probes through
the cap, then solves within a bracket. It checks the repricing residual
before declaring a result. Quote uncertainty is separate from the solver
tolerance. The optional `quote_tol` is an absolute price uncertainty
(for example, half the bid–ask spread); its default is 1e-8 times the
larger of spot and strike. The result includes vol, repricing error, local
volatility sensitivity of price (vega), the estimated volatility change
per quote uncertainty (`vol_uncertainty`), zero-vol and cap prices, the
price-evaluation count, and status. This local sensitivity is neither a
confidence interval nor a finite-difference grid error estimate.

Statuses distinguish prices outside payoff bounds, expiry, flat
early-exercise prices, an unbracketed volatility range, and locally
ill-conditioned roots. A materially decreasing sampled price curve
returns `fd_iv_nonmonotone` rather than selecting an arbitrary root.
This can occur with oversized cash dividends under a stock-price floor.
The sampled diagnostic is not a global monotonicity proof; if it triggers,
check both the model assumptions and the grid. An ill-conditioned result
can contain a trial volatility that reprices the quote but is not reliable
(e.g. quote uncertainty implies more than one volatility point). A quote
at the zero-vol endpoint can be compatible with multiple low vols.

Run `fpm run american_iv` for a mixed call/put cash-dividend batch and an
intrinsic-priced American put with no identified IV. On independent
QuantLib 1.41 American cash-dividend quotes, 11 well-conditioned cases
recovered the generating vol within 0.000079; the remaining case was
correctly flagged as near the deterministic exercise value with too
little volatility sensitivity. Re-inverting own-grid prices is tighter;
compare grids independently before interpreting more decimal places.

## Verification and provenance

The included CSV contains prices and Greeks from **QuantLib Python 1.41**
across 208 European cases (calls and puts, negative rates, dividend yields,
and short and longer maturities) with 192 implied-vol comparisons. Regenerate
with `python -m pip install QuantLib==1.41` and
`python tools/generate_quantlib.py`. Normal tests read the committed fixtures.
The tests also check parity, finite-difference Greeks, numerical tails,
zero expiry, zero vol, bound statuses, and mixed batches. GNU Fortran 14.2
and FPM 0.13.0-alpha: checked (bounds and invalid/zero/overflow traps) and
release tests passed on Linux. Native Windows was not tested.

The Black/BSM implementation is original Fortran, with QuantLib
[`blackformula.hpp`](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/blackformula.hpp)
as an interface reference and QuantLib Python used to generate
numeric comparisons. The separate BAW and Bjerksund–Stensland
pricing cores adapt QuantLib 1.41 and carry its terms in
`licenses/quantlib-baw.txt` and `licenses/quantlib-bjerksund.txt`. For the European CEV port, see `licenses/quantlib-cev.txt`.
The Ju–Zhong port from QuantLib 1.44 is covered by `licenses/quantlib-ju-zhong.txt`.
The Heston tail correction from QuantLib 1.44 is covered by `licenses/quantlib-heston-tail.txt`.
No QuantLib C++ source is redistributed.

`src/qf_brent.f90` adapts the `brent` routine from Jacob Williams's
[roots-fortran](https://github.com/jacobwilliams/roots-fortran/blob/85dc6b98404a61d49944939414f7f56c3f32edd1/src/root_module.F90)
at revision `85dc6b98404a61d49944939414f7f56c3f32edd1`. Changes include a
pure callback with explicit context, fixed binary64, and tolerances and
convergence reporting tuned to log-standard-deviation inversion. The
original BSD-style terms and notices are in `licenses/roots-fortran.txt`.


- **Time-varying Bates jump arrivals for Bermudan options** (qf-equity extension): see [clock, API, and benchmark](docs/BATES_DET_JUMP_BERMUDAN.md).

- **European Heston expansions** (targeted QuantLib port): [LPP2, LPP3, Forde, and comparison with COS/Fourier](docs/HESTON_EXPANSION.md).

- **Staged Heston calibration** (qf-equity extension): [LPP3 warm starts with full COS refinement](docs/HESTON_STAGED_CALIBRATION.md).

- **Historical SPXW warm-start check**: [whole-expiry holdouts and end-to-end timing](docs/HESTON_STAGED_SPXW.md).

# qf-equity features and guides

[Back to the README](../README.md)

Detailed guides to pricing models, calibration, numerical methods, and benchmarks. The papers behind them are listed in the [bibliography](BIBLIOGRAPHY.md).

- [Futures average-price options](FUTURES_AVERAGE.md) add a targeted QuantLib Monte Carlo port with seasoned fixings and shared put/call strips.

- [Schwartz–Smith calibration](SCHWARTZ_SMITH_CALIBRATION.md) fits outright volatilities and spread premiums, then prices held-out delivery pairs.

- [Conditional futures spread quadrature](FUTURES_SPREAD_QUADRATURE.md) adds an explicit reference pricer beside the fast approximations.

- [Bjerksund–Stensland futures spread pricing](BJERKSUND_FUTURES_SPREAD.md) adds a second fast European engine beside Kirk.

- [N-factor commodity futures model](COMMODITY_NFACTOR.md) fits the Cortazar–Naranjo N-factor Gaussian model with a monthly or harmonic delivery-month seasonal, an optional stochastic seasonal, seasonal volatility in calendar time and held-out tenors (`qf_commodity_nf`, `commodity_nf_fit`); on CL 1990–2026 a third factor halves long-end pricing errors in and out of sample, corn shows the old-crop/new-crop seasonal, and a stochastic seasonal factor (moving amplitude and phase of the annual cycle) adds 8,600 log-likelihood points for NG and 6,100 for corn, cutting NG errors to 1–2.6%; seasonal volatility makes corn's June–July volatility 1.6 times its winter level.
- [Two-commodity futures model](COMMODITY_PAIR.md) fits two futures curves jointly by Kalman filter, with separate correlated factors or a shared random walk (cointegration) and per-commodity seasonals (`qf_commodity_pair`, `commodity_pair_fit`); on 1990–2026 WTI and Brent random walks correlate 0.946 (spread random-walk part 6.9% a year) and the common-trend model's cointegration is spurious, while the WTI–heating oil crack spread has a 9.6% random-walk part and a ±2.5% winter seasonal.
- [Dynamic Nelson–Siegel commodity model and forecasts](COMMODITY_DNS.md) fits the dynamic Nelson–Siegel curve model by Kalman filter (`qf_commodity_dns`, `commodity_dns_fit`) and adds h-step forecasts of futures prices with state and process uncertainty to the N-factor, two-commodity and DNS models (`--forecast H`); on CL 1983–2026 and corn the arbitrage-free three-factor model fits better than DNS with the same number of parameters, and on NG both three-factor curve models degenerate while the stochastic seasonal fits.
- [Options on commodity futures](COMMODITY_OPTIONS.md) prices options on one contract (Black with the model variance), calendar-spread options and two-commodity spread options such as the crack spread (exact quadrature and Kirk) under the fitted factor models, including seasonal volatility and the stochastic seasonal (`qf_commodity_options`, `--options D`); corn's model implied volatility is highest for options spanning the summer (33.5% for a 3-month option from May against 21.3% from November) and NG's for options spanning the winter.
- [Options on commodity futures with stochastic rates](MILTERSEN_SCHWARTZ.md) implements Miltersen and Schwartz (1998) (`qf_ms_options`, `commodity_ms_options`: the closed-form call on a futures or forward contract whose variance and stochastic-rate correction alpha come from a Gaussian model, in closed form for Schwartz's model 3 and by quadrature for the Casassus-Collin-Dufresne model). All 72 prices of their copper Tables 1-3 are reproduced to the cent (the six-week lag in Tables 1-2 is 1.5 months), and Monte Carlo confirms the alpha correction. Under our fitted models alpha is at most 0.0004, moving a two-year at-the-money call by 0.15%, while Black with the spot volatility overprices it by 15-84% because mean reversion lowers the futures volatility. The companion paper of Hilliard and Reis (1998) adds Bates-style jumps in the spot price (a Poisson mixture of the same formula, checked by Monte Carlo) and American options on futures whose volatility depends on time to maturity (an equal-variance binomial tree). Their Tables 1 and 3 are reproduced to the cent and the European and one-factor American prices of Table 2 to 0.001. Their two-factor American prices are up to 4 cents below ours, which an independent finite-difference solver confirms.

- [Commodity futures options with stochastic volatility, rates, convenience yield and jumps](YAN.md) implements Yan (2002) (`qf_yan`: Schwartz's three-factor model with a CIR rate, Heston variance and simultaneous jumps in price and variance; futures, forwards, bonds and European futures options from one characteristic function, with the Riccati parts in closed form and the rest by quadrature). The printed futures loading uses the CIR bond root, which does not solve Yan's own ODE and puts the wrong sign on the rate part of beta0. With that error kept, all 42 prices of his full model in Tables 1-2 are reproduced within rounding (three entries print a 5 for a 2), and corrected prices are up to 0.09 higher. His closed form, with ξ_r corrected and two transcription slips fixed, matches our quadrature to 1e-14. Heston, Gaussian and Monte Carlo limits agree.
- [Pilipovic two-factor model](COMMODITY_PILIPOVIC.md) implements Pilipovic's (1997) model, in which spot reverts in levels to a lognormal long-run level with proportional volatility (`qf_pilipovic`: futures linear in the two factors, exact first and second moments, a quasi-likelihood filter built on those moments for log futures prices, and Monte Carlo futures options). `commodity_pilipovic` fits it and Schwartz–Smith to the same panel. Pilipovic fits crude oil better (681 log-likelihood points in 2010–2024, Vuong z 4.3; 189 without 2020–2024) and natural gas worse (−279, z −2.6). Its one distinctive prediction, futures volatility rising with S/L, fails: natural gas volatility is U-shaped in S/L, crude oil volatility falls toward backwardation, and the model moves only 1–4 volatility points. The stationary inverse-gamma tail, the exact moments, the Black limit and recovery from a simulated panel are tested. The "exact solution" of Quan and Guan (2023) is shown to be biased, 30 standard errors low.
- [Level-dependent volatility of commodity futures](COMMODITY_LEVEL_VOL.md) estimates how daily futures return variance depends on the price's deviation from its trailing multi-year mean, with the Samuelson maturity effect, calendar seasonality, the curve slope as an alternative state, Student-t errors, date-clustered and block-bootstrap inference and nonparametric binned volatilities (`qf_level_vol`, `commodity_level_vol`); on eight commodities 1974–2026 the level effect adds 400–2,000 log-likelihood points, energy volatility is U-shaped around the 3–5 year mean (CL 1.5 times higher 40% below it), and grains and gold are one-sided, more volatile when prices are high; a one-parameter RiskMetrics EWMA control (`--ewma`) explains most of this, leaving volatility ratios of 1.0–1.2; with a NAGARCH(1,1) component (`--nagarch`) the low-price side of energy's U is absorbed by clustering and leverage while high prices still raise CL and HO volatility 1.5 times; `--controls` compares the EWMA (fixed and estimated decay), symmetric GARCH and NAGARCH by the composite-likelihood information criterion (CLIC) and date-clustered Vuong statistics: leverage decides energy and copper, symmetric GARCH suits NG and gold, and the grains prefer the EWMA; `--calendar H` estimates weekend and weekday variance effects with a seasonal weekend term: weekend variance relative to a weekday is 1.6 for NG, 1.4–1.5 for corn and soybeans, 1.2 for gold and 1.0 for copper, peaks in the weather season (corn 1.7 in June, NG 1.8 in December), and weekday effects match the EIA report days; `--cross` tests whether other contract months' EWMA volatility predicts a contract's volatility beyond its own: it adds nothing for seven of eight commodities and cannot replace the own volatility, except for gold, whose almost perfectly correlated months give a less noisy common volatility estimate; `--ohlc` (with `tools/futures_panel.py --ohlc` for the Bloomberg per-contract bars) compares a range-based EWMA (squared overnight return plus Parkinson, Garman-Klass or Rogers-Satchell) with the close-return EWMA: ranges alone beat closes for CL, HO and soybeans, and the combination, a fast range EWMA plus a slow close EWMA in the manner of HEAVY models, wins for all eight commodities. `--seasonal-scan` fits 0–3 annual Fourier harmonics in log variance under no control, NAGARCH and NAGARCH-range: corn, soybeans, wheat and NG keep a seasonal worth 110–407 CLIC points under GARCH (corn's volatility peaks in July at 1.8 times its February level, NG's in January with a summer bump), with the amplitude unchanged because a persistence of 0.99 cannot follow an annual cycle, while the energy and metals seasonals vanish. `--delivery J` lets the seasonal differ by the contract's delivery month (torus Fourier terms in calendar and delivery time): NG winter contracts are 10–28% more volatile than summer ones all year, with a sharper winter peak (z 5.3), and corn's summer peak belongs to the new-crop contracts (December, March) rather than old-crop July (60 CLIC points, z 2.2); wheat and soybeans point the same way, not significantly, and crude, heating oil and the metals show nothing.
- [Correlation of futures contracts by delivery month](COMMODITY_CORR.md) models the correlation of adjacent contracts on one commodity in Fisher z with maturity, a pooled EWMA regime control, a calendar seasonal, delivery-pair levels and delivery-pair seasonals, under a bivariate Student-t composite likelihood with date-clustered CLIC and Vuong tests (`commodity_corr`, on `tools/futures_panel.py` panels of 7–13 adjacent tenors): correlation depends on the delivery months in NG, the grains and heating oil (z 15–24) but not crude or the metals beyond the gap; NG Mar/Apr is 0.963 against 0.989 for Feb/Mar and 0.996 in summer, with Oct/Nov and Nov/Dec next, and the harvest breaks the grain curves (corn Jul/Sep 0.943, soybeans Jul/Nov 0.906 and wheat May/Jul 0.935, against 0.97–0.99 within a crop year).
- [Cointegration of related commodities](COMMODITY_COINT.md) tests the soybean crush (soybeans, meal, oil) and the crack spread (crude, heating oil, unleaded or RBOB gasoline) with ADF, Engle–Granger and Johansen tests and an LR test of the physical vector, all with p-values simulated at the sample size (`qf_coint`, `commodity_coint`): the 3-2-1 crack reverts with a half-life of 18 weeks (6 in logs) in 1986–2006 and 17 since 2013 but wandered with the WTI–Brent spread in 2006–2012, crude does not correct while the products do; the board crush reverts within eras (half-life 11–20 weeks) but its level rose from zero in 1975–1989 to $1.35 a bushel since 2020, soybeans and meal correct while soybean oil does not, and the physical 44 lb/11 lb vector is rejected after 1990.
- [Are commodity prices mean-reverting?](COMMODITY_MEANREV.md) separates mean reversion of the rolled nearby price from that of the excess returns a futures holder earns and from the reversion the curve prices (`commodity_meanrev`: ADF with simulated p-values, Lo–MacKinlay variance ratios to five years with wild-bootstrap p-values, curve slope on the price's deviation from its 5-year mean with Newey–West t): the curve prices reversion with a half-life of 2–3 years for the grains and oil, 1.2 for natural gas, 7 for copper and none for gold, and the rolled grain prices revert at about that rate, but no excess-return index rejects a unit root and no variance ratio is significantly below 1, because the roll absorbs the reversion; energy and copper excess returns trend at 3–12 months.
- [Relative basis and commodity futures returns](COMMODITY_RELBASIS.md) applies the rule of Gu, Kang, Lou and Tang (2024): traditional basis minus the next slope of the curve, with Fama–MacBeth regressions, tercile portfolios and alphas as in their tables (`commodity_relbasis`). On 13 grain, energy and metal panels, 1979–2019, relative basis is as fast-moving as reported (pooled AR(1) 0.14 against 0.58), but it does not forecast next-month returns (tercile spread 24 bp, t 0.8, against the paper's 81 bp), while traditional and residual basis do (67–79 bp, t 2.4–2.9). Its significant 2–3-month spreads are mostly the delivery calendar: calendar months explain 14–85% of relative-basis variance for the grains and fuels, and removing them halves those spreads. The result is the same on 19 CME-group and 25 markets (next-month spread 24-30 bp, t 1.1-1.5).
- [Basis-momentum](COMMODITY_BASIS_MOMENTUM.md) replicates Boons and Prado (2019) (`commodity_basis_momentum`: first-minus-second-nearby 12-month momentum, High4/Low4 sorts on nearby and spreading returns, pooled regressions with two-way fixed effects and month-clustered errors, Curv/Slope and M/M2 decompositions, spanning tests with GRS against the Szymanowska et al. and Bakshi-Gao-Rossi factors, decades; five-contract panels from `tools/futures_panel.py`, which gains last-trading-day rules for softs, gasoil and livestock). On 17 of their 21 commodities, 1973 to February 2014, the High4-Low4 basis-momentum portfolio earns 17.4% a year in nearby returns (t 5.8; paper 18.4%) and 4.2% in spreading returns (t 5.9; paper 4.1%), with alphas of 12-14% and 3.4-4.5% against the two benchmark models; the pooled regressions are weaker (coefficient 6.5, t 2.3, against 10.5) because of 1973-74, and match from 1975 (8.5, t 4.4). From March 2014 to 2025 the sorts earn 3-8% (t 0.6-1.3) while the pooled coefficient stays at 10-12 (t 2.6-3.3).
- [Heteroskedasticity of the convenience yield](COMMODITY_CY_HET.md) applies the Section 2 tests of Liu and Tang (2011) (`commodity_cy_het`: implied convenience yield from the front and a contract 2, 8 or 16 months later, Breusch-Pagan, Glejser and two-step GARCH slopes of its daily changes on its level with Newey-West t, plus an EWMA-variance control, a GARCH-X with the level in the intercept and quintile variance ratios). On their January 2000 to February 2006 sample the crude oil slopes are within 2-15% of theirs at 8 and 16 months, heating oil, gasoline and copper match in sign and significance, and the EWMA control halves the slopes but leaves them significant. Over 1973-2026 the effect is strongest and most robust for corn, soybeans, wheat and copper (controlled t 2.6-12). For crude oil since 2006 the linear slopes turn negative: the variance is V-shaped, with deep contango the most volatile state, which the model's variance linear in the convenience yield cannot fit.
- [The maximal convenience-yield model](COMMODITY_CCD.md) of Casassus and Collin-Dufresne (2001) (`qf_ccd`, `commodity_ccd`: a three-factor Gaussian model of the short rate, convenience yield and log spot price in which the convenience yield depends on the price and the rate, with closed-form futures prices, Vasicek yields, essentially affine risk premia, exact weekly transitions and a Kalman likelihood, fitted to weekly futures and the Treasury constant-maturity yields in `data/treasury_cmt.csv`, with likelihood-ratio tests of constant premia, of no storage channel and of Schwartz's model 3). On their August 1995 to July 2001 sample the risk-neutral speeds match the paper within 0.05 for crude oil and silver; the storage channel is rejected at any level for oil, silver and copper but only at 5% for gold, whose published alpha_X is the label on the other speed, since prices identify the two speeds only as a pair. Over 1990-2026 oil and copper keep the storage channel while time-varying risk premia become insignificant, consistent with the absence of reversion in excess returns; the gold and silver fits reach degenerate corners.
- [NAGARCH with daily OHLC ranges](GARCH_OHLC.md) adds the previous day's range-based variance (squared overnight return plus Parkinson, Garman-Klass or Rogers-Satchell) to the NAGARCH recursion (`qf_garch_fit` `nagarch_range_fit`, ported from garch-bfgs; `garch_ohlc_fit`); on SPY, EFA, EEM, EMB and HYG 2007-2026 it adds 34-128 log-likelihood points and lowers out-of-sample QLIKE for all five, and for SPY the daily range recovers most of the gain from intraday realized variance; on SPY 1993-2026, parameters fitted on 1993-2007 lower 2008-2026 QLIKE with t -6. The panel version (`qf_level_vol` `garch_range`, `commodity_level_vol --range-garch`) improves NAGARCH for seven of eight commodity futures (not gold) by 118-483 CLIC points, but only natural gas prefers it to a fast range EWMA in log variance.
- [Related commodities and volatility](RELATED_COMMODITY_VOL.md) asks whether a related market's RiskMetrics EWMA variance predicts a commodity's front-contract volatility beyond its own (`related_vol`): soybeans add nothing to meal and crude nothing to heating oil or gasoline, but the reverse holds, with Brent (t 4.9) and RBOB (t 3.8) predicting WTI and meal predicting soybeans (t 5.9) and soybean oil (t 5.3), robust from 2000 and to an earlier roll. With `--iv`, CBOE implied volatility indices on top of the own close and range EWMAs: OVX adds 50 log-likelihood points to WTI (t 9.7; 32 lagged a day) and GVZ 45 to gold (t 11), each beating both historical measures alone; VIX and MOVE add 5-17 for energy and metals and nothing for grains and natural gas.
- [Implied volatility indices and ETF volatility](ETF_IMPLIED_VOL.md) (`etf_iv_vol`) predicts an ETF's daily variance from its own close and range EWMAs plus any number of implied volatility indices, log-linearly and as GARCH-X (NAGARCH-range with the indices in variance, in an identified form), with joint Wald tests and the second index orthogonalized on the first; for XLE 2007-2026 (Yahoo Finance data in `xle_ohlc.csv`) VIX adds 28 log-likelihood points (t 7.4) but OVX's oil-specific part only a positive, insignificant loading (t 1.4-1.8), while for WTI futures OVX adds 32-50.
- [Intraday data and futures volatility](INTRADAY_RV.md) (`tools/kibot_rv.py`, `intraday_rv`) builds daily realized variance, bipower variation, semivariances and quarticity from Kibot 15-minute bars of the most active contract (no roll jumps) and compares them with daily closes and ranges, on the daily return likelihood and in HAR regressions for log realized variance: on eleven futures 2010-2024 the daily range captures most of the gain over closes, and 15-minute data add 5-68 log-likelihood points beyond it, most for ES (68), the euro, gold and crude (28-33) and least for the grains (5-10); bipower HAR terms, negative semivariance and HARQ's attenuation each win in some markets.

- [Schwartz (1997) commodity models](SCHWARTZ_1997.md) estimate the one-factor, convenience-yield and stochastic-rate models (with an optional seasonal in the delivery month) by Kalman filter from futures panels (`tools/futures_panel.py`, `qf_kalman`, `qf_schwartz97`, `schwartz97_fit`); they reproduce Schwartz's oil estimates, and on CL 1990–2026 the convenience-yield model prices F3–F12 within 0.7% while NG needs a seasonal (one harmonic adds 7,100 log-likelihood points).

- [Two-factor commodity futures curve](SCHWARTZ_SMITH_FUTURES.md) prices outright and calendar-spread options with a shared Schwartz–Smith covariance model.
- [Jumps in the Schwartz–Smith factors](COMMODITY_SS_JUMP.md) implements Dempster, Medova and Tang (SSRN 2637567) (`qf_ss_jump`, `commodity_ss_jump`: jumps in both factors, Gaussian or double-exponential, and a two-state volatility regime as the alternative, estimated by a Gaussian-sum filter with posterior jump probabilities for every date). On their daily oil and copper panels for 2000-2012 the jump sizes and diffusion parameters match the paper (oil x-jump rate 28-29 against 29, copper factor correlation 0.142 against 0.142) and jumps are strongly significant. The intensities are not identified, though: unbounded they reach about two a day, and capped at 50 a year they sit on the cap. For oil the volatility-regime model fits better than any jump model.

- [Seasonal stochastic volatility](COMMODITY_SSV.md) implements Arismendi, Back, Prokopczuk, Paschke and Rudolf (SSRN 1879109) (`qf_ssv`, `commodity_ssv`: Heston variance with a seasonal long-run level, European options on futures by the Lewis integral, and a grid-filter likelihood for daily returns with realized variance as an optional measurement). On the paper's 1997–2006 corn series the seasonal matches theirs (variance peaks in early June, η 0.44 against 0.52) and is significant, and the same peak appears in 2010–2024 with realized variance. For gas in 1997–2006 we find no seasonal, unlike the paper; the 2010–2024 front month has a significant winter seasonal.

- [European futures spread options](FUTURES_SPREAD.md) port QuantLib’s Kirk approximation for mixed put/call strips.

- [Choi basket quadrature](CHOI_BASKET.md) ports QuantLib conditional integration for small long-only European baskets.

- [Correlated European basket strips](EUROPEAN_BASKET.md) add shared scrambled-Sobol or Philox terminal draws with paired correlation comparisons.

- [Scheduled Bachelier futures options](FUTURES_NORMAL_BERMUDAN.md) add shared Gaussian rollback on signed futures prices.

- [Explicit futures option exercise dates](FUTURES_BERMUDAN.md) allow valuation of Bermudan strips and direct schedule comparisons.

- [Premium-style American futures options](FUTURES_AMERICAN.md) use a zero-carry finite-difference strip under flat funding, with analytic European comparison.

- [European Bachelier futures options](FUTURES_BACHELIER.md) add signed futures and strikes to the dated strip interface.

- [European Black–76 futures options](FUTURES_BLACK76.md) support mixed strike strips, distinct contract dates, and separate premium-style and daily-margined quotes.

- [Variance-swap replication](VARIANCE_SWAP.md) ports QuantLib’s log-contract option weights and compares strike spacing, wing coverage, and deterministic carry.

- [VIX from option quotes](VIX.md) implements the Cboe single-term variance, zero-bid strike selection, and constant-maturity interpolation, and reproduces the white paper's worked example (13.93).

- [VIX futures](VIX_FUTURES.md) price futures model-free from SPX forward variance and VIX options, with the Jensen upper bound, and under Heston by Laplace-transform quadrature; Heston VIX options give the SPX-consistent benchmark smile.

- [VIX futures term structure](VIX_TERM_STRUCTURE.md) builds the VIX expiry calendar and a futures curve from SPX strips and VIX options, with replication, bound, and parity gaps per contract.

- [VIX options](VIX_OPTIONS.md) quote and fit VIX smiles on the VIX future: Black-76 implied volatility, Heston on the future with positive spot-vol correlation, and SABR.

- [VIX futures history](VIX_FUTURES_HISTORY.md) studies 2013–2025 daily Cboe VIX futures (a 40,086-row panel): volatility by time to expiry (close-to-close and Parkinson), one- and two-factor mean-reversion fits, VVIX against realized futures volatility, and daily Heston fits of the futures curve.
- [Pooled GARCH for VIX futures](VX_GARCH.md): one GJR or NAGARCH (NAGARCH fits better, theta about -0.7) for all monthly contracts, with a two-exponential Samuelson maturity factor, a level factor (F/20)^gamma and Student t shocks; each contract's state inherits the next shorter contract's at listing, with burn-in before 250 days; composite quasi-likelihood with date-clustered sandwich standard errors (`vx_garch_fit`). On 2013–2025: volatility half-life 1–2 weeks, up moves raise vol six times as much as down moves, vol rises with the price (gamma 1.0 alone, 0.6 with GARCH), but the level alone captures much less than GARCH clustering.
- [What predicts VXX volatility?](VXX_VOL.md): NAGARCH with log-linear covariates (VVIX, VIX, VIX/VIX3M inversion, 30-day constant-maturity future, futures spread) on 2018–2026 VXX returns, robust standard errors, Vuong tests, forward realized-vol regressions and leave-one-episode-out refits (`vxx_vol_fit`): VXX vol is about 0.6–0.7 × VVIX, VVIX beats VIX, and holding VVIX, the level and the GARCH state fixed, an inverted curve raises VXX vol (gamma_inv 2.8, SE 0.45).
- [Dynamic correlation of SPY and VXX](SPY_VXX_DCC.md): two-step DCC-GARCH (`qf_dcc`, `spy_vxx_dcc`) with NAGARCH marginals, an asymmetric term and a correlation target driven by VIX-curve inversion and VVIX; on 2018–2026 the correlation is strongly dynamic (LR 204 over constant, half-life about 12 days, long-run −0.79) but not asymmetric, the covariates matter only without dynamics, and in an out-of-sample hedge the GARCH and DCC betas beat a 60-day rolling beta (62.5% against 60.4% variance reduction, DM 2.1), mostly through the volatilities.
- [Realized GARCH for SPY](REALIZED_GARCH.md): daily realized kernel and 5-minute RV from 1-minute SPY bars (`tools/spy_realized.py`), and the log-linear Realized GARCH of Hansen, Huang and Shek (`qf_realized_garch`, `realized_garch_fit`) against NAGARCH with and without VIX; on 2023–2026 realized variance improves the returns-only log-linear model by 11.5 log-likelihood points (gamma 0.27, t = 3.8) and best tracks next-day realized variance, but only matches NAGARCH and does not beat NAGARCH + log VIX on the return likelihood; under the pricing measure it fits 2026-12-18 SPX options alone best, but jointly with VIX NAGARCH wins and the variance shock goes to its bound.

- [Model-free SPX / VIX consistency](VIX_CONSISTENCY.md) checks whether SPX options, a VIX future and VIX options agree before any fit: the Jensen bound, the convexity gap between the SPX-implied and the option-implied Var(VIX_T), parity, static arbitrage in the VIX strip, and VVIX by the Cboe method, for market quotes and for a fitted model.

- [Model-free VIX bounds and joint SPX/VIX arbitrage](VIX_BOUNDS.md) bound the VIX future from two SPX smiles by linear programming (Guyon, Menegaux and Nutz), and measure in volatility points how far VIX options must move to be consistent with them, with a sparse revised-simplex solver.

- [Joint SPX + VIX Heston calibration](VIX_JOINT.md) fits one Heston model to SPX options, VIX futures, and VIX options and reports the error each market pays.

- [The 3/2 stochastic volatility model](THREE_HALVES.md) prices SPX options, VIX futures and VIX options with an upward VIX smile, and joins the joint SPX + VIX fit.

- [The 4/2 stochastic volatility model](FOUR_TWO.md) (Grasselli) combines the Heston and 3/2 terms, prices SPX options, VIX futures and VIX options with a VIX floor, and joins the joint SPX + VIX fit.
- [Heston with jumps in the variance](SVVJ.md) (SVVJ) prices SPX options by a closed-form characteristic function, and VIX futures and options from the exact law of v_T: a noncentral chi-square plus an independent jump part with a Kummer-function density. In the joint SPX + VIX fit its VIX smile slopes up. Correlated price jumps (SVCJ) extend it, with Bates as a special case.
- [Schöbel–Zhu (Stein–Stein)](SCHOBEL_ZHU.md) prices SPX options by a characteristic function with Ornstein–Uhlenbeck volatility, and VIX futures and options exactly as one-dimensional Gaussian integrals (VIX² is quadratic in the Gaussian σ_T), and joins the joint SPX + VIX fit.
- [Quintic OU volatility](QUINTIC_OU.md) (Abi Jaber, Illand and Li) makes volatility a quintic polynomial of a fast OU process: VIX futures and options as one-dimensional Gaussian integrals of a degree-10 polynomial, an upward VIX smile, SPX options by conditional Monte Carlo with control variates and fixed random numbers, and a joint SPX + VIX fit.
- [Two-factor Bergomi](BERGOMI2F.md), the benchmark forward-variance model: VIX futures and options as two-dimensional Gaussian integrals (nearly flat VIX smile), SPX options by conditional Monte Carlo with an Itô-formula integral, and a joint SPX + VIX fit.
- [Calendar effects in VIX futures](VIX_FUTURES_SEASONALITY.md) (`tools/vx_seasonal.py`): the futures curve prices holidays in each contract's settlement window (−0.75% per holiday, exactly as settlements bear out) and presidential elections (October 2020 +6%, 2024 +9%), but only 8% of spot VIX's annual cycle; for carry ranking, adjust roll-down for holidays and elections, not for the annual cycle.
- [Double Heston, NIG, CGMY, Meixner, Kou, generalized hyperbolic, displaced diffusion and displaced Merton](CF_MODELS.md): European options from the characteristic function by the Lewis formula (double Heston in the little-trap form; generalized hyperbolic with a built-in complex-argument Bessel K; CGMY with its variance gamma and Y = 1 limits), Levenberg–Marquardt calibration to implied volatilities over any maturities; checked against the R scripts in c:\rcode\option_pricing, Heston, variance gamma, Black–Scholes, Merton and Bates with double-exponential jumps; CLI `cf_calibrate`.
- [VXX options](VXX_OPTIONS.md): options on VIX futures ETNs priced consistently with VIX futures and options: a two-factor displaced VIX curve model (NIG or Brownian drivers, exact futures fit, exact discrete martingales on a business-day grid, VIX options by COS, Levenberg–Marquardt calibration to VIX implied vols), the S&P 500 VIX Short-Term Futures Index roll schedule with holidays, VXX by daily simulation with fee and borrow carry, European options with a control variate and American options by Longstaff–Schwartz; CLI `vxx_options`.
- [NIG-driven displaced VIX](VIX_NIG.md): the displaced OU driven by a normal inverse Gaussian Lévy process, so fat tails with finite E[VIX^p] for p < α − β (no cap, unlike Student-t); closed-form future, COS options, maximum-likelihood fit of the floor and NIG shape (1990–2026: c ≈ 5.5, α − β = 5–9, +671 log-likelihood over Gaussian daily); steeper upper VIX wing; and a level-dependent skew (qf_vix_nig_level: grid pricing of the non-affine chain), with skew falling from about 0.9 at VIX 12 to about 0.2 at VIX 40 (constant skew rejected, LR 14 daily, 9.6 weekly).
- [Displaced lognormal VIX](VIX_DISPLACED.md): VIX = c + exp(x) with x Ornstein-Uhlenbeck; maximum-likelihood floor c with a likelihood-ratio interval (about 6 on 1990–2026, about 10 since 2020; c = 0 rejected), closed-form futures, shifted-Black options and implied vol, and a two-parameter futures-curve fit (median RMSE 0.22 points against Heston's 0.19 with three).
- [VIX elasticity](VIX_ELASTICITY.md): quasi-maximum-likelihood estimate of γ in dv = κ(θ − v)dt + σv^γ dW from daily or weekly VIX, with a likelihood-ratio interval, realized vol of log VIX by VIX level, and VIX's calendar effects (up 1.7% on Mondays, down 1.0% on Fridays, up 4.7% over 3-day weekends): γ ≈ 0.94 weekly, 1.13 daily (inflated by short-lived noise), rejecting Heston's ½.
- [Double-mean-reverting model](DMR.md) (Gatheral): fast variance reverting to a slowly reverting level, with powers α, β ∈ [½, 3/2] setting the VIX smile and the elasticity of vol-of-vol (Heston-type ½, lognormal/Hull–White-type 1, 3/2-type 3/2); VIX² exactly linear in the two variances, so VIX futures and options by Monte Carlo of (v_T, v′_T) with an exact control, SPX by conditional Monte Carlo; a joint SPX + VIX fit with any parameters held.
- [Cont–Kokholm](CONT_KOKHOLM.md): 30-day forward variances exponential in a Lévy driver (Brownian plus upward jumps, Samuelson decay), the index a Merton Lévy process run at their clock with leverage ρ; VIX futures in closed form and VIX options by COS, SPX by Monte Carlo over the variance driver with a Poisson series of Black–Scholes prices per path and likelihood-ratio jumps (smooth in every parameter); a joint SPX + VIX fit.
- [GARCH SPX and VIX options](GARCH_OPTIONS.md): daily NAGARCH and Heston–Nandi under the pricing measure, normal or standardized NIG shocks; SPX options by controlled Monte Carlo (normal Heston–Nandi also semi-closed form), VIX as a tabulated function of next-day variance by backward quadrature of the log contract, VIX futures and options from the same paths, Realized GARCH with an independent variance shock (VIX table by quadrature over both shocks), and a joint SPX + VIX fit (CLI modes `nagarch`, `hn`, `rg`).
- [VIX-derived volatility (VDV) model](VDV.md) (Zaugg and Grzelak, arXiv 2608.01479): SPX variance v = ψ_t(VIX) with the VIX a mean-reverting local-vol diffusion; θ_t from VIX futures, σ_LV from VIX options by the forward PDE for VIX calls, the coupling ψ from an exact grid terminal curve (K ψ = Θx²) and the daily backward relation, SPX by conditional Monte Carlo with ρ and k fitted (`vdv_fit`); checked against GBM, Brennan–Schwartz and Heston closed forms (correcting the paper's Heston table) and consistent to 1e−13 for time-homogeneous local vol; on 2026-12-18 quotes it fits VIX to 0.2–0.9 vol points but SPX only to 1.1–2.0 vol points, with ψ turning negative at the large k that the SPX skew needs
- [Rough instantaneous squared VIX, step 1](RISVIX.md) (Yang, Su and Horvath): VIX term structure VIX²(τ) = w V + (1 − w) θ with Mittag–Leffler weight w = E_{α,2}(−κτ^α) (contour-integral Mittag–Leffler checked against mpmath), common (α, κ) and per-date states fitted to VIX9D–VIX6M with the Markovian α = 1 benchmark; VIX futures and options from the affine Volterra transform (product integration on a graded grid, exact weights for the singular resolvent) by a COS density, checked against cumulants, the Markovian Riccati ODEs and Monte Carlo, with calibration of (σ_V, σ_θ, λ, μ); CLIs `risvix_term_fit` and `risvix_vix_options`.
- [Static terminal distributions](TERMINAL_DIST.md): European options when the terminal price or its log is normal, Student t, logistic, hyperbolic secant or generalized error, optionally two-piece skewed and (log families) truncated on the right, which admits a log Student t, plus a log price with a Student t left tail and a GED right tail, by closed forms (incomplete beta and gamma, inverse tangent integral) checked against scipy to 6e−12; a Fortran version of Non-lognormal-option-pricing plus per-expiry calibration (`terminal_dist_fit`), where a skewed, truncated log Student t fits SPX to 0.18–0.36 and VIX to 0.21–0.94 vol points.
- [Path-dependent volatility](PDV.md) (Guyon–Lekeufack, four-factor Markovian): volatility driven by weighted averages of past returns and squared returns, SPX options by controlled Monte Carlo, VIX futures and options by cross-fitted regression Monte Carlo on the state, initial state from return history, and a joint SPX + VIX fit.
- [PDV fitted to index history](PDV_HISTORY.md): quasi-likelihood on daily returns, and least squares on implied-volatility indices (VIX1D to VIX6M, model-consistent expected volatility by Monte Carlo from each day's state), with GJR-GARCH and NAGARCH benchmarks and BFGS from garch-bfgs; CLI `pdv_history_fit`.
- [Quadratic rough Heston](QRHESTON.md) (Gatheral–Jusselin–Rosenbaum, multi-factor Markov lift): V = a(Z − b)² + c with Z a rough filter of the volatility noise (the Zumbach effect), VIX² an exact quadratic form in the factors from linear moment ODEs, VIX futures and options by Monte Carlo to expiry only, SPX options by conditional Monte Carlo, and a joint SPX + VIX fit.
- [Rough Bergomi](RBERGOMI.md) (Bayer–Friz–Gatheral, multi-factor Markov lift), the rough-volatility benchmark: VIX futures and options from exact Gaussian samples of the factors and a closed form for VIX² given them (a nearly flat VIX smile), SPX options by conditional Monte Carlo, and a joint SPX + VIX fit.
- [Lifted rough Heston](LIFTED_HESTON.md) (El Euch–Rosenbaum rough Heston in Abi Jaber's multi-factor affine lift), with no Monte Carlo: SPX options by the Lewis formula, VIX futures by a Laplace identity with complex-step derivatives, VIX options by COS, all on Riccati solves by adaptive ETDRK4; H = ½ is exactly Heston; a deterministic joint SPX + VIX fit.
- [Joint SPX/VIX calibration by a martingale Schrödinger problem](VIX_SCHRODINGER.md) (Guyon): the joint law of (S_T1, VIX_T1, S_T1+30d) closest in entropy to a reference, fitting SPX options at both dates, VIX options and the VIX future exactly or within vol tolerances; dual Newton with per-node martingale and VIX potentials; exotics (forward-start smiles, E[VIX | S], joint digitals) and their spread across references as model risk.
- [Standalone VIX models](VIX_STANDALONE.md) price VIX futures and options from VIX itself: Grünbichler–Longstaff (square-root VIX, noncentral χ²) and log-OU with exponential upward jumps (Lewis formula).

- [Square-root collocating local volatility](SQRT_CLV.md) adds the QuantLib mapping, European repricing, and a matched Normal CLV comparison.

- [Smile-implied terminal distributions](SMILE_RND.md) adds QuantLib-derived quantile tables and explicit wing-coverage diagnostics.

- [Kahale smile interpolation](KAHALE.md) adds European smile interpolation and wing checks alongside convex bid/ask repair.

- [One-dimensional ZABR local volatility](ZABR_LV.md) adds a shared-strike approximation alongside the short formula and two-factor PDE.

- [Normal collocating local volatility](NORMAL_CLV.md) adds QuantLib-compatible mapping, European repricing, and diagnostics for problematic fits.

- [Full finite-difference ZABR](ZABR_FD.md) adds an optional two-factor European pricer alongside the short-maturity approximation.

- [Angled-contour Heston](HESTON_ANGLED.md) adds an opt-in European strip solver and QuantLib’s automatic control-variate selector.

- [Multi-point concentrating mesh](FD_MULTI_MESH.md) adds optional strike anchors for the shared finite-difference strip and compares gamma at matched node counts.

- [TR-BDF2 time stepping](TRBDF2.md) adds an optional shared-grid scheme for European and American Black–Scholes cash-dividend strips.

- [Merton jump-diffusion](MERTON.md) adds the direct Poisson strip engine and analytic European Greeks.
- [Bivariate jump-diffusion tree](JUMP_TREE.md) implements Hilliard and Schwartz (2003) (`qf_jump_tree`: a binomial diffusion axis and a 2m + 1 node jump axis whose probabilities match the first 2m moments of the compound-Poisson log jump; European, American and custom backward-induction claims). All but one of the 48 five-node prices of their Tables 1–2 are reproduced to the last digit (the exception is a misprint). Their 7- and 9-node prices cannot be reproduced: with fixed jumps a correct moment match gives the same price for every node count, and their 9-node prices converge worse than ours. Their American tables follow to the cent with one misprint, and the column order of Amin's American puts is settled. In Trigeorgis's real-options project, everything without salvage matches once the abandon option is placed at year 3 (the text says year 2), and one printed value is a misprint (20.25 for 18.23); the salvage option is underspecified. The Merton series and the Bates finite-difference solver check every price.

- [Scrambled Sobol Heston Monte Carlo](HESTON_SOBOL.md) adds a native Burley scramble and Brownian bridge with whole-strip benchmarks.

- [ZABR short-maturity European smile](ZABR.md) adds the QuantLib approximation for positive forwards, with normal and lognormal pricing.

- [BRM strike holdout replay](BRM_STRIKE_REPLAY.md) separates calibration strikes from held-out options and checks training-volatility uncertainty.

- [Brent calendar-spread options](BRENT_SPREAD.md) adds Bachelier prices, normal implied volatility, and bid–ask calibration for signed spreads.

- [FFT Variance Gamma](VG_FFT.md) adds optional European strike-strip pricing with a moment check and quadrature fallback.

- [Tian binomial pricing and shared strips](TIAN_TREE.md) add an opt-in QuantLib tree plus batched Tian/CRR pricing.

- [Joshi4 binomial pricing](JOSHI4.md) adds a second opt-in QuantLib strike-centered tree.

- [Leisen–Reimer binomial pricing](LEISEN_REIMER.md) adds an opt-in QuantLib tree for European and American options.

- [Choi European cash-dividend pricing](CASH_DIVIDEND_CHOI.md) includes signed spot, escrow, and an opt-in absorbing stock floor with a reusable correction across strike and expiry strips.

- [Broadie–Kaya exact Heston transitions](HESTON_EXACT.md) provide a slow reference for Heston Monte Carlo time-step bias.

- [eSSVI versus SABR on archived SPXW wings](ESSVI_SABR_WINGS_ARCHIVE.md) compares held-out bid–ask coverage across 24 trading days.

- [SPXW SABR wing replay](NOARB_SABR_SPXW.md) compares held-out Cboe bid–ask coverage for the Doust and Hagan fits.

- [No-arbitrage SABR calibration](NOARB_SABR_CALIBRATION.md) fits a fixed-beta smile and compares held-out wing premiums against Hagan.

- [No-arbitrage SABR](NOARB_SABR.md) adds a normalized European strike smile with digitals, density and absorption at zero.

- [Black–Scholes with Vasicek rates](BSM_VASICEK.md) prices European strips using the Vasicek discount bond and exact Gaussian variance.

- [Exponentially fitted Heston integration](HESTON_EFGL.md) adds an opt-in European vanilla engine and benchmarks it against COS, Fourier and asymptotic-tail integration.

- [Rough Heston](ROUGH_HESTON.md) ports QuantLib 1.44's fractional Adams European engine with shared strike strips.

- [Lifted Rough Heston](ROUGH_HESTON_LIFTED.md) adds the factor-count and time-grid controls from QuantLib 1.44.

- [Ju–Zhong American approximation](JU_ZHONG.md) shares the boundary across a strike strip and benchmarks implied-volatility accuracy.

- [Fixed-point American IV](QDFP_IMPLIED_VOL.md) uses Ju–Zhong to propose an IV, then verifies it with native QdFp prices.

- [Joint SPX + VIX fit with an elasticity on the index](SPX_VIX_BETA.md) (`spx_vix_beta`) adds a CEV elasticity beta to the quintic OU model (beta = 1 log SPX, beta = 0 normal SPX) or, with `--model heston`, to Heston, prices SPX by Monte Carlo and the VIX by a backward PDE in (vol factor, ln Y) checked against nested Monte Carlo. On 2026-12-18 with beta free in [-4, 2] the fitted beta is negative in both: Heston -0.76 from every start (objective down 62 percent against Heston, VIX options 15.4 to 8.1 vol points), the quintic model -0.4 to -1.3 from three starts, best -1.11 (objective down 62 percent, VIX options 12.6 to 4.2 vol points, matching the second-expiry downside VIX smile, SPX 0.44 to 0.76). At negative beta the VIX depends on the clamp Y >= 0.25.
- [Simple or log returns for the S&P 500?](SPX_RETURN_FORM.md) (`spx_return_form`) compares daily simple and log returns with a Box-Cox GJR-GARCH profile likelihood, Gaussian and Student-t: simple returns fit better by 10-20 log-likelihood points in 9,300 days, but only through the negative skew, and the likelihood keeps rising to lambda about 5.5. Returns and VIX changes are equally far from jointly normal in either form, and the leverage slope (-4.3) implies a CEV elasticity near -3.3 if it were the only spot-vol link, so a normal model explains about a quarter of it.
- [Pricing SPY options from the SPX surface](SPX_SPY.md) (`spx_spy`) fits SPX forwards, a smooth discount curve and volatilities from a Yahoo snapshot. It projects SPY's forward as q SPX units plus accrued index dividends less expenses, paid on the quarterly ex-dates, and prices SPY options as Black on that forward with the SPX volatility plus a finite-difference early-exercise premium with cash dividends. On 2026-12-21 the SPY forward fitted to SPY calls agrees with the pure-SPX projection within about 40 cents, and the March dividend matches ($1.251 against $1.258). SPY's European-equivalent volatilities are 0-0.17 points below SPX's, and the model lies inside the SPY quote for 68 percent of 5,716 options. SPY puts carry only 0.74 of the model early-exercise premium at the SPX box rate ($3.93 against $5.00 at one year).
- [Synchronized SPY chain replay](SPY_CHAIN_QDFP_REPLAY.md) compares FD and QdFp against actual bid–ask quotes and an independent analytic call control.

- [Three-factor Greeks](HESTON_HW_FD_GREEKS.md) compute delta, gamma and initial-volatility vega on the same solved grid.

- [Dated carry on the three-factor grid](HESTON_HW_FD_CURVES.md) fits the rate and yield curves and preserves dated exercise and cash events.

- [Fixed cash in three-factor Heston–Hull–White](HESTON_HW_FD_CASH.md) supports the spot drop and both exercise conventions.

- [Three-factor Heston–Hull–White finite differences](HESTON_HW_FD.md) price vanilla options with a stochastic short rate.

- [Rough Heston Padé](ROUGH_HESTON_PADE.md) adds an opt-in fast solver and benchmarks it against Adams.

- [American-to-European smile conversion](AMERICAN_EUROPEAN_SMILE.md) compares call and put bid–ask bands under two cash-dividend models.

- [Deterministic Bates jump intensity](BATES_DET_JUMP.md) prices European strips with front- or back-loaded jumps.

- [Double-exponential Bates](BATES_DOUBLE_EXP.md) prices European strikes with asymmetric upside and downside jumps.

- [American quote input sensitivity](AMERICAN_INPUT_SENSITIVITY.md) repeats the full conversion under tested spots and financing rates.

- [Equity with CIR rates](CIR_EQUITY.md) adapts QuantLib’s FdCIRVanillaEngine and supports equity yield/volatility term inputs and theta.

- [Same-curve CIR versus Hull–White](CIR_HW_COMPARE.md) compares European strikes with explicit volatility-matching choices.

- [Signed-correlation CIR benchmarks](CIR_SIGNED_CORRELATION.md) independently verify the native European grid.

- [Same-curve Bermudan CIR versus Hull–White](CIR_HW_BERMUDAN_COMPARE.md) compares exercise premiums with one rate-volatility match at expiry and explicit cash-dividend timing.

- [LiRS implied volatility](LIRS_IV.md) is an optional fast path with Brent fallback.

- [LiRS versus Brent on archived SPXW](LIRS_SPXW_ARCHIVE.md) separates solver gains from CSV overhead.

- For scheduled exercise see [Longstaff–Schwartz Monte Carlo](LONGSTAFF_SCHWARTZ.md), a targeted QuantLib port. Its Monte Carlo engine also handles fixed cash dividends and pre- or post-drop exercise.

- [European CEV](CEV.md) includes a targeted QuantLib driftless port and an equity spot-with-carry extension.

- [European GJR-GARCH strike strips](GJR_GARCH.md) port QuantLib’s Edgeworth approximation and benchmark its limits against simulation.

- [Discrete GJR-GARCH Monte Carlo](GJR_GARCH_MC.md) provides a shared-path European strip fallback with paired error bars.

- [One-date Bermudan GJR-GARCH](GJR_GARCH_BERMUDAN.md) uses spot and conditional variance in the early-exercise decision.

- [Forward SABR vanilla pricing](SABR.md) adds stochastic volatility with the absorbing CEV limit and scheduled exercise.

- [Fixed-beta SABR smile calibration](SABR_SMILE.md) separates the Hagan quote approximation from SABR diffusion prices.

- [CEV exercise strips](CEV_EXERCISE.md) add European, Bermudan and American grids for both state conventions.

- [Fixed cash dividends on the spot CEV grid](CEV_CASH.md) support both ex-date exercise conventions.

- European Heston pricing is available in [the Heston guide](HESTON.md).

- [Fourier-cosine Heston pricing](HESTON_COS.md) is an optional strip pricer with a checked Fourier fallback.

- [Heston asymptotic tail correction](HESTON_TAIL.md) is an opt-in faster route for selected difficult Fourier strips.

- [Heston stochastic local volatility](HESTON_SLV.md) adds supplied-leverage European and Bermudan pricing.

- [Particle leverage calibration](HESTON_SLV_CALIBRATION.md) checks synthetic local-volatility targets at held-out strikes.

- [Deterministic leverage calibration](HESTON_SLV_FDM.md) adds a forward-density alternative to particle fitting.

- [Matched-European early-exercise comparison](SLV_EXERCISE_COMPARE.md) checks local volatility against calibrated Heston SLV.

- [Correlation sweep](SLV_CORRELATION.md) refits Heston SLV at three correlations and compares the resulting Bermudan exercise premiums.

- [Heston terminal probabilities and quantiles](HESTON_TERMINAL.md) complement the quote-only tail bounds.

- [Andreasen–Huge calibration](ANDREASEN_HUGE.md) provides a piecewise-constant alternative to the eSSVI workflow.

- [SPXW archive holdouts](ANDREASEN_HUGE_ARCHIVE.md) compare Andreasen–Huge and eSSVI across 127 sessions.

- [Linear AH expiry interpolation](ANDREASEN_HUGE_LINEAR.md) tests a price-only alternative without changing the calibrated slices.

- [AH vs. eSSVI Bermudan benchmark](AH_BERMUDAN_COMPARE.md) uses both surfaces in the same early-exercise solver.

- [Piecewise time-dependent Heston](HESTON_PTD.md) prices European strike strips with scheduled parameter changes.

- [Variance Gamma](VARIANCE_GAMMA.md) prices European call and put strips under asymmetric jump dynamics.

- [Bermudan Variance Gamma](VG_BERMUDAN.md) prices mixed strike strips on scheduled exercise dates.

- [Dated Bermudan VG curves](VG_BERMUDAN_DATED.md) use rate and yield discount factors between exercise dates.

- [Bermudan VG cash dividends](VG_BERMUDAN_CASH.md) support decisions before or after a fixed ex-date drop.

- [European VG calibration](VG_CALIBRATION.md) fits several expiries with an explicit held-out expiry test.

- [Risk-neutral tail bounds](TAIL_BOUNDS.md) extract one-expiry probability ranges directly from European bid–ask quotes.

- [Escrowed cash dividends](ESCROWED_DIVIDENDS.md) add QuantLib’s alternative to the default spot-jump model.

- [Black–Scholes/Hull–White](BSM_HULL_WHITE.md) prices European options with stochastic short rates.

- [Bermudan equity/Hull–White](BSM_HW_BERMUDAN.md) adds two-state early exercise with exact Gaussian steps.

- [Heston/Hull–White](HESTON_HULL_WHITE.md) prices European strike strips with stochastic variance and independent stochastic rates.

- [Black–Scholes equity with CIR rates](CIR_EQUITY.md) adds an alternative positive-rate model for vanilla pricing and exercise.

- [H1-HW](H1_HW.md) adds positive stock–rate correlation through QuantLib’s approximation.

- [Signed-correlation Heston/Hull–White](HESTON_HW_SIGNED_MC.md) prices European strikes using shared variance paths.

- [Three-factor hybrid paths](HYBRID_HW_PATH.md) adds a targeted QuantLib process port with explicit exercise-date-ready states.

- [Three-factor Bermudan strips](HYBRID_HW_BERMUDAN.md) learn exercise policies with spot, variance and the short rate.

- [Cash dividends in three-factor strips](HYBRID_HW_CASH.md) supports exercise before or after an ex-dividend drop.

- [Dated hybrid carry](HYBRID_HW_CURVES.md) adds nonflat rate and dividend-yield curves to three-factor Bermudan pricing.

- [Hybrid Bermudan scenario P&L](HYBRID_HW_SCENARIOS.md) reprices signed portfolios under rate, yield and cash-dividend shocks.

- [Hybrid calendar portfolios](HYBRID_HW_CALENDARS.md) use shared paths for scenario P&L across different expiries.

- [Hybrid scenario CSV](HYBRID_HW_SCENARIO_CSV.md) prices mixed-expiry portfolios from editable files.

- [Hybrid portfolio Greeks](HYBRID_HW_PORTFOLIO_GREEKS.md) reports paired delta and initial-volatility vega with bump-size checks.

- Analytic European CSV benchmarks: [Black–Scholes/Hull–White](HYBRID_HW_BSM_BENCHMARK.md) and [independent-rate Heston–Hull–White](HYBRID_HW_HESTON_BENCHMARK.md).

- Mixed portfolios: [analytic and Monte Carlo routing](HYBRID_HW_MIXED_CSV.md) in one CSV run.

- [European control variates](HYBRID_HW_EUROPEAN_CV.md) reduce Monte Carlo noise with deterministic or eligible stochastic Hull–White rates.

- [Exercise-time controls](HYBRID_HW_STOPPING_CV.md) can reduce paired P&L noise further on Bermudan positions.

- [Heston Monte Carlo](HESTON_MC.md) adds a QE-martingale path engine for European options.

- [Heston Bermudan Monte Carlo](HESTON_BERMUDAN_MC.md) adds a two-state exercise policy and fixed cash dividends.

- European and American [Heston finite differences](HESTON_FD.md) are also available.

- The Heston grid also accepts [discrete cash dividend schedules](HESTON_CASH_DIVIDENDS.md).

- Both stochastic-volatility grids support [scheduled exercise](STOCHASTIC_VOL_EXERCISE.md).

- Both grids also accept [weekend diffusion clocks](STOCHASTIC_VOL_CLOCK.md).

- Both grids return [spot delta and gamma](STOCHASTIC_VOL_GREEKS.md) from the same solve.

- They also return [initial-volatility vega](STOCHASTIC_VOL_INITIAL_VEGA.md) from that solve.

- Both grids accept [dated rate and dividend-yield curves](STOCHASTIC_VOL_CURVES.md).

- Both grids offer [shared-grid pricing across strikes](STOCHASTIC_VOL_STRIPS.md) with and without fixed cash dividends.

- European normal-jump Bates pricing is available in [the Bates guide](BATES.md).

- [Bates Monte Carlo](BATES_MC.md) ports the compensated jump step and samples the European jump at expiry.

- [Bates Bermudan Monte Carlo](BATES_BERMUDAN_MC.md) adds scheduled exercise and fixed cash dividends to those paths.

- [Dated Monte Carlo curves](STOCHASTIC_VOL_MC_CURVES.md) share the grid pricers' rate and yield inputs.

- [Bermudan stock control variate](STOCHASTIC_VOL_STOCK_CONTROL.md) reduces sampling error without changing the exercise policy.

- [Bermudan Monte Carlo strikes in one run](STOCHASTIC_VOL_MC_STRIPS.md) share paths across calls and puts.

- [Signed Monte Carlo positions](STOCHASTIC_VOL_MC_POSITIONS.md) report paired sampling errors for the whole position.

- [European calendar spreads](STOCHASTIC_VOL_MC_CALENDAR.md) share paths across expiries.

- [Bermudan calendar spreads](STOCHASTIC_VOL_MC_BERMUDAN_CALENDAR.md) allow a different exercise schedule per leg and fixed cash dividends.

- The [Bates grid pricer](BATES_FD.md) adds American exercise and supports cash dividends.

- See [Bates calibration and the SPXW pilot](BATES_CALIBRATION.md) for synthetic and market holdouts.

- Shared Heston strips and joint fits are covered in [the calibration guide](HESTON_CALIBRATION.md).

- The [SPXW Heston/eSSVI replay](SPXW_HESTON_ESSVI.md) compares held-out strikes on market data.

- [Scenario P&L](OPTION_SCENARIO.md) reprices signed European and American books under spot and volatility shocks.

- [Local-volatility finite differences](LOCAL_VOL_FD.md) price European and American options with a supplied volatility function.

- [Local-volatility cash dividends](LOCAL_VOL_CASH.md) support mixed-right strips and explicit event order.

- [European calibration around one cash dividend](ONE_CASH_CALIBRATION.md) fits and reprices a synthetic strip.

- [Bid–ask fitting](ONE_CASH_BID_ASK.md) adds conditional volatility bands and flags spreads that cannot all be matched.

- [Dupire queries](DUPIRE_QUERY.md) derive local volatility from fitted eSSVI or a supplied European total-variance surface.

- [Dupire round-trip](DUPIRE_ROUNDTRIP.md) reprices European calls and puts from a known implied surface.

- [Short-end eSSVI completion](ESSVI_SHORT_END.md) tests European recovery and early-exercise sensitivity.

- [Fitted eSSVI strike wings](ESSVI_WINGS.md) include a held-out SPXW local-volatility replay.

- [Fitted eSSVI exercise strips](ESSVI_EXERCISE.md) compare European, Bermudan and American prices on one smile.

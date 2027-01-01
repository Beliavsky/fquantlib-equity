# Bibliography

[Back to features](FEATURES.md)

These are the papers whose models or methods are implemented in qf-equity.
Each entry is followed by the modules and guides that use it.

- Many engines are targeted ports of QuantLib (Ballabio et al.,
  <https://github.com/lballabio/QuantLib>). For those, this list cites the
  paper behind the method, and the guide links the QuantLib source that was
  ported.
- Most citations in the guides give only author and year. Venues, volumes and
  pages were added from general knowledge and have not been checked against
  the papers, except where a guide already gave a DOI or arXiv id.
- **(unverified)** marks entries whose title or venue is uncertain. Check
  these before citing them elsewhere.
- **Not implemented** marks papers that a guide discusses but does not
  implement.

## Equity diffusions, trees and early exercise

- F. Black and M. Scholes (1973), The pricing of options and corporate
  liabilities, *Journal of Political Economy* 81(3), 637–654. The base
  model throughout (`qf_equity`, `qf_fd`, `qf_tree`).
- F. Black (1976), The pricing of commodity contracts, *Journal of Financial
  Economics* 3, 167–179. `qf_futures_black76`, `qf_vix_options`
  ([FUTURES_BLACK76](FUTURES_BLACK76.md)).
- L. Bachelier (1900), *Théorie de la spéculation*. `qf_bachelier`,
  `qf_futures_bachelier`, `qf_futures_normal_exercise`
  ([FUTURES_BACHELIER](FUTURES_BACHELIER.md)).
- J. C. Cox, S. A. Ross and M. Rubinstein (1979), Option pricing: a
  simplified approach, *Journal of Financial Economics* 7(3), 229–263. The
  default CRR tree in `qf_tree`.
- Y. Tian (1993), A modified lattice approach to option pricing, *Journal of
  Futures Markets* 13(5), 563–577. `qf_tree` ([TIAN_TREE](TIAN_TREE.md)).
- D. Leisen and M. Reimer (1996), Binomial models for option valuation:
  examining and improving convergence, *Applied Mathematical Finance* 3(4),
  319–346. `qf_tree` ([LEISEN_REIMER](LEISEN_REIMER.md)).
- M. Joshi (2009), The convergence of binomial trees for pricing the American
  put, *Journal of Risk* 11(4) (unverified). The Joshi4 tree in `qf_tree`
  ([JOSHI4](JOSHI4.md)).
- G. Barone-Adesi and R. Whaley (1987), Efficient analytic approximation of
  American option values, *Journal of Finance* 42(2), 301–320. `qf_baw`.
- N. Ju and R. Zhong (1999), An approximate formula for pricing American
  options, *Journal of Derivatives* 7(2), 31–40. `qf_ju_zhong`
  ([JU_ZHONG](JU_ZHONG.md)).
- L. Andersen, M. Lake and D. Offengelden (2016), High-performance American
  option pricing, *Journal of Computational Finance* 20(1), 39–87. The QdFp
  fixed-point engine in `qf_qdfp` and `qf_qdfp_iv`
  ([QDFP_IMPLIED_VOL](QDFP_IMPLIED_VOL.md)).
- F. A. Longstaff and E. S. Schwartz (2001), Valuing American options by
  simulation: a simple least-squares approach, *Review of Financial Studies*
  14(1), 113–147. `qf_longstaff_schwartz`, `qf_heston_lsm`, `qf_bates_lsm`,
  `qf_vxx` ([LONGSTAFF_SCHWARTZ](LONGSTAFF_SCHWARTZ.md)).
- J. C. Cox (1975, published 1996), The constant elasticity of variance
  option pricing model, *Journal of Portfolio Management* 22, 15–17.
  `qf_cev`, `qf_cev_fd` ([CEV](CEV.md)).
- R. C. Merton (1976), Option pricing when underlying stock returns are
  discontinuous, *Journal of Financial Economics* 3, 125–144. `qf_merton`
  ([MERTON](MERTON.md)).
- J. E. Hilliard and A. Schwartz (2005), Pricing European and American
  derivatives under a jump-diffusion process: a bivariate tree approach,
  *Journal of Financial and Quantitative Analysis* 40(3), 671–691; working
  paper SSRN 398480 (2003), whose tables are checked. `qf_jump_tree`
  ([JUMP_TREE](JUMP_TREE.md)).
- K. I. Amin (1993), Jump diffusion option valuation in discrete time,
  *Journal of Finance* 48(5), 1833–1863. His American put example is
  checked in `test_jump_tree` ([JUMP_TREE](JUMP_TREE.md)).
- L. Trigeorgis (1993), The nature of option interactions and the
  valuation of investments with multiple real options, *Journal of
  Financial and Quantitative Analysis* 28(1), 1–20. The project of
  `test_jump_tree` ([JUMP_TREE](JUMP_TREE.md)).
- B. Dupire (1994), Pricing with a smile, *Risk* 7(1), 18–20. `qf_dupire`,
  `qf_local_vol_strip` ([DUPIRE_QUERY](DUPIRE_QUERY.md)).

## Cash dividends, baskets, spreads and commodity futures

- J. Choi (2018), Sum of all Black–Scholes–Merton models: an efficient pricing
  method for spread, basket, and Asian options, *Journal of Futures Markets*
  38(6), 627–644, arXiv [1805.03172](https://arxiv.org/abs/1805.03172).
  `qf_choi_basket`, `qf_cash_choi` ([CHOI_BASKET](CHOI_BASKET.md),
  [CASH_DIVIDEND_CHOI](CASH_DIVIDEND_CHOI.md)).
- E. Kirk (1995), Correlation in the energy markets, in *Managing Energy
  Price Risk*, Risk Publications. `qf_futures_spread`
  ([FUTURES_SPREAD](FUTURES_SPREAD.md)).
- P. Bjerksund and G. Stensland (2014), Closed form spread option valuation,
  *Quantitative Finance* 14(10), 1785–1794. `qf_bjerksund`
  ([BJERKSUND_FUTURES_SPREAD](BJERKSUND_FUTURES_SPREAD.md)).
- E. Schwartz and J. E. Smith (2000), Short-term variations and long-term
  dynamics in commodity prices, *Management Science* 46(7), 893–911,
  [doi:10.1287/mnsc.46.7.893.12034](https://doi.org/10.1287/mnsc.46.7.893.12034).
  `qf_schwartz_smith`, `qf_schwartz_smith_fit`
  ([SCHWARTZ_SMITH_FUTURES](SCHWARTZ_SMITH_FUTURES.md)).
- M. A. H. Dempster, E. Medova and K. Tang, Latent jump diffusion factor
  estimation for commodity futures, SSRN 2637567. `qf_ss_jump`,
  `commodity_ss_jump` ([COMMODITY_SS_JUMP](COMMODITY_SS_JUMP.md)).
- C.-J. Kim (1994), Dynamic linear models with Markov-switching, *Journal of
  Econometrics* 60, 1–22. The Gaussian-sum filter of `qf_ss_jump`.
- C. A. Ball and W. N. Torous (1983), A simplified jump process for common
  stock returns, *Journal of Financial and Quantitative Analysis* 18(1),
  53–65. At most one jump per interval in `qf_ss_jump`.
- L. Arismendi, J. Back, M. Prokopczuk, R. Paschke and M. Rudolf, Seasonal
  stochastic volatility: implications for the pricing of commodity options,
  SSRN 1879109. `qf_ssv`, `commodity_ssv` ([COMMODITY_SSV](COMMODITY_SSV.md)).
- H. Albrecher, P. Mayer, W. Schoutens and J. Tistaert (2007), The little
  Heston trap, *Wilmott Magazine*, January, 83–92. The form of the Heston
  characteristic function in `qf_ssv`.
- E. S. Schwartz (1997), The stochastic behavior of commodity prices:
  implications for valuation and hedging, *Journal of Finance* 52(3),
  923–973. `qf_schwartz97`, `qf_kalman` ([SCHWARTZ_1997](SCHWARTZ_1997.md));
  the curve-implied reversion speed in `commodity_meanrev`
  ([COMMODITY_MEANREV](COMMODITY_MEANREV.md)).
- R. Gibson and E. S. Schwartz (1990), Stochastic convenience yield and the
  pricing of oil contingent claims, *Journal of Finance* 45(3), 959–976.
  Model 2 of `qf_schwartz97`; their Tables VI and VII are checked in
  `test_schwartz97` ([SCHWARTZ_1997](SCHWARTZ_1997.md)).
- J. E. Hilliard and J. Reis (1998), Valuation of commodity futures and options
  under stochastic convenience yields, interest rates, and jump diffusions in
  the spot, *Journal of Financial and Quantitative Analysis* 33(1), 61–86.
  `qf_ms_options` (jump-diffusion futures options, two-factor futures,
  American options with maturity-dependent volatility;
  [MILTERSEN_SCHWARTZ](MILTERSEN_SCHWARTZ.md)).
- X. Yan (2002), Valuation of commodity derivatives in a new multi-factor
  model, *Review of Derivatives Research* 5, 251–271. `qf_yan`
  ([YAN](YAN.md)).
- G. Bakshi and D. Madan (2000), Spanning and derivative-security valuation,
  *Journal of Financial Economics* 55, 205–238. The futures option of
  `qf_yan` from the discounted characteristic function.
- D. Pilipovic (1997), *Energy Risk: Valuing and Managing Energy
  Derivatives*, McGraw-Hill. The two-factor model of `qf_pilipovic`,
  `commodity_pilipovic` ([COMMODITY_PILIPOVIC](COMMODITY_PILIPOVIC.md)).
- X.-H. Quan and W.-Q. Guan (2023), A Monte Carlo simulation for the
  two-factor Pilipovic model, *ICEA 2023*, ACM, 96–98,
  doi:10.1145/3659154.3659177. Its "exact solution" is shown to be biased
  in `test_pilipovic` ([COMMODITY_PILIPOVIC](COMMODITY_PILIPOVIC.md)).
- K. R. Miltersen and E. S. Schwartz (1998), Pricing of options on commodity
  futures with stochastic term structures of convenience yields and interest
  rates, *Journal of Financial and Quantitative Analysis* 33(1), 33–59.
  `qf_ms_options`, `commodity_ms_options`
  ([MILTERSEN_SCHWARTZ](MILTERSEN_SCHWARTZ.md)).
- K. J. Casassus and P. Collin-Dufresne (2005), Stochastic convenience
  yield implied from commodity futures and interest rates, *Journal of
  Finance* 60(5), 2283–2331; working paper "Maximal" convenience yield
  model implied by commodity futures (2001), SSRN 301555. `qf_ccd`,
  `commodity_ccd` ([COMMODITY_CCD](COMMODITY_CCD.md)).
- G. Cortazar and L. Naranjo (2006), An N-factor Gaussian model of oil
  futures prices, *Journal of Futures Markets* 26(3), 243–268.
  `qf_commodity_nf` ([COMMODITY_NFACTOR](COMMODITY_NFACTOR.md)).
- G. Cortazar and E. S. Schwartz (2003), Implementing a stochastic model for
  oil futures prices, *Energy Economics* 25(3), 215–238. The three-factor
  case of `qf_commodity_nf` (unverified: page range).
- J. Back, M. Prokopczuk and M. Rudolf (2013), Seasonality and the valuation
  of commodity options, *Journal of Banking & Finance* 37(2). Seasonal
  volatility in `qf_commodity_nf` ([COMMODITY_NFACTOR](COMMODITY_NFACTOR.md))
  (unverified: volume, issue and pages).
- R. Paschke and M. Prokopczuk (2009), Integrating multiple commodities in a
  model of stochastic price dynamics, *Journal of Energy Markets* 2(3).
  `qf_commodity_pair` ([COMMODITY_PAIR](COMMODITY_PAIR.md)) (unverified:
  volume, issue and pages).
- C. Sørensen (2002), Modeling seasonality in agricultural commodity futures,
  *Journal of Futures Markets* 22(5), 393–426. The deterministic seasonal in
  `qf_schwartz97` (unverified: page range).
- P. A. Samuelson (1965), Proof that properly anticipated prices fluctuate
  randomly, *Industrial Management Review* 6(2), 41–49. Provides the
  maturity effect in the VIX futures GARCH (`qf_vx_garch`), in
  Cont–Kokholm and in `qf_level_vol`
  ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md)).
- H. Bessembinder, J. F. Coughenour, P. J. Seguin and M. M. Smoller (1996),
  Is there a term structure of futures volatilities? Reevaluating the
  Samuelson hypothesis, *Journal of Derivatives* 4(2), 45–58. The maturity
  effect across commodities, strongest where prices mean-revert;
  `qf_level_vol` (unverified: page range).
- A. Deaton and G. Laroque (1992), On the behaviour of commodity prices,
  *Review of Economic Studies* 59(1), 1–23. Storage with a stock-out
  constraint makes volatility rise with the price level; motivates
  `qf_level_vol`, and slow reversion of the price itself in
  [COMMODITY_MEANREV](COMMODITY_MEANREV.md).
- V. K. Ng and S. C. Pirrong (1994), Fundamentals and volatility: storage,
  spreads, and the dynamics of metals prices, *Journal of Business* 67(2),
  203–230. Volatility rising with the spread (backwardation); the slope
  state in `qf_level_vol` (unverified: page range).
- L. Kogan, D. Livdan and A. Yaron (2009), Oil futures prices in a
  production economy with investment constraints, *Journal of Finance*
  64(3), 1345–1375. A V-shaped relation between futures volatility and the
  curve's slope; `qf_level_vol` (unverified: page range), and the V-shaped
  convenience-yield variance of crude oil since 2006 in
  [COMMODITY_CY_HET](COMMODITY_CY_HET.md).
- P. Liu and K. Tang (2011), The stochastic behavior of commodity prices
  with heteroskedasticity in the convenience yield, *Journal of Empirical
  Finance* 18(2), 211–224, SSRN 1108594. The Section 2 tests in
  `commodity_cy_het` ([COMMODITY_CY_HET](COMMODITY_CY_HET.md))
  (unverified: venue, volume and pages).
- K. Demeterfi, E. Derman, M. Kamal and J. Zou (1999), More than you ever
  wanted to know about volatility swaps, Goldman Sachs Quantitative Strategies
  Research Notes. Log-contract replication in `qf_variance_swap`
  ([VARIANCE_SWAP](VARIANCE_SWAP.md)).

## Commodity returns: mean reversion, spreads and the cross-section

- H. Bessembinder, J. F. Coughenour, P. J. Seguin and M. M. Smoller (1995),
  Mean reversion in equilibrium asset prices: evidence from the futures
  term structure, *Journal of Finance* 50(1), 361–375. The curve slope on
  the price's deviation from its long-run mean in `commodity_meanrev`
  ([COMMODITY_MEANREV](COMMODITY_MEANREV.md)).
- T. J. Moskowitz, Y. H. Ooi and L. H. Pedersen (2012), Time series
  momentum, *Journal of Financial Economics* 104(2), 228–250. Compared with
  the 3–12 month trending of energy and copper excess returns in
  [COMMODITY_MEANREV](COMMODITY_MEANREV.md).
- D. P. Simon (1999), The soybean crush spread: empirical evidence and
  trading strategies, *Journal of Futures Markets* 19(3), 271–289. The board
  crush in `commodity_coint` ([COMMODITY_COINT](COMMODITY_COINT.md)).
- P. B. Girma and A. S. Paulson (1999), Risk arbitrage opportunities in
  petroleum futures spreads, *Journal of Futures Markets* 19(8), 931–955.
  The 3-2-1 crack spread in `commodity_coint`
  ([COMMODITY_COINT](COMMODITY_COINT.md)).
- M. Boons and M. Prado (2019), Basis-momentum, *Journal of Finance* 74(1),
  239–279. Replicated by `commodity_basis_momentum`
  ([COMMODITY_BASIS_MOMENTUM](COMMODITY_BASIS_MOMENTUM.md)); basis momentum
  is a control in `commodity_relbasis`.
- M. Szymanowska, F. de Roon, T. Nijman and R. van den Goorbergh (2014), An
  anatomy of commodity futures risk premia, *Journal of Finance* 69(1),
  453–482. The basis and spreading factors of the spanning tests in
  `commodity_basis_momentum`.
- G. Bakshi, X. Gao and A. G. Rossi (2019), Understanding the sources of
  risk underlying the cross section of commodity returns, *Management
  Science* 65(2), 619–641. The average, carry and momentum factors of the
  spanning tests in `commodity_basis_momentum`.
- M. Gu, W. Kang, D. Lou and K. Tang (2024), Relative basis and the expected
  returns of commodity futures, SSRN 3404561. Applied by
  `commodity_relbasis` ([COMMODITY_RELBASIS](COMMODITY_RELBASIS.md)).
- E. F. Fama and J. D. MacBeth (1973), Risk, return, and equilibrium:
  empirical tests, *Journal of Political Economy* 81(3), 607–636. The
  cross-sectional regressions of `commodity_relbasis`.
- M. R. Gibbons, S. A. Ross and J. Shanken (1989), A test of the efficiency
  of a given portfolio, *Econometrica* 57(5), 1121–1152. The GRS test in
  `commodity_basis_momentum`.

## Stochastic volatility and Fourier pricing

- S. L. Heston (1993), A closed-form solution for options with stochastic
  volatility with applications to bond and currency options, *Review of
  Financial Studies* 6(2), 327–343. `qf_heston` and its engines
  ([HESTON](HESTON.md)).
- F. Fang and C. W. Oosterlee (2008), A novel pricing method for European
  options based on Fourier-cosine series expansions, *SIAM Journal on
  Scientific Computing* 31(2), 826–848. The COS method in `qf_heston`
  ([HESTON_COS](HESTON_COS.md)), `qf_vix_nig`, `qf_cont_kokholm`,
  `qf_lifted_heston` and `qf_risvix`.
- P. Carr and D. Madan (1999), Option valuation using the fast Fourier
  transform, *Journal of Computational Finance* 2(4), 61–73. `qf_vg_fft`
  ([VG_FFT](VG_FFT.md)).
- A. L. Lewis (2000), *Option Valuation under Stochastic Volatility*, Finance
  Press; and A. L. Lewis (2001), A simple option formula for general
  jump-diffusion and other exponential Lévy processes, working paper. The
  Lewis formula in `qf_lewis`, used by `qf_cf_models`, `qf_three_halves`,
  `qf_four_two`, `qf_svvj`, `qf_schobel_zhu`, `qf_lifted_heston` and
  `qf_ssv`.
- A. Elices (2008), Models with time-dependent parameters using transform
  methods: application to Heston's model, arXiv 0708.2020 (unverified).
  `qf_heston_ptd` ([HESTON_PTD](HESTON_PTD.md)).
- M. Broadie and Ö. Kaya (2006), Exact simulation of stochastic volatility and
  other affine jump diffusion processes, *Operations Research* 54(2),
  217–231, [doi:10.1287/opre.1050.0247](https://doi.org/10.1287/opre.1050.0247).
  `qf_heston_exact` ([HESTON_EXACT](HESTON_EXACT.md)).
- L. Andersen (2008), Simple and efficient simulation of the Heston stochastic
  volatility model, *Journal of Computational Finance* 11(3), 1–42. The QE-M
  step in `qf_heston_mc` ([HESTON_MC](HESTON_MC.md)).
- The QuantLib Heston engines ported in [HESTON_ANGLED](HESTON_ANGLED.md),
  [HESTON_TAIL](HESTON_TAIL.md) and [HESTON_EFGL](HESTON_EFGL.md) follow
  Andersen and Lake's work on Fourier pricing with angled contours and
  asymptotic control variates. The papers behind them are not identified here
  (unverified).
- D. S. Bates (1991), The crash of '87: was it expected? The evidence from
  options markets, *Journal of Finance* 46(3), 1009–1044. The jump-diffusion
  futures option, extended in `qf_ms_options` (Hilliard and Reis 1998).
- D. S. Bates (1996), Jumps and stochastic volatility: exchange rate processes
  implicit in Deutsche mark options, *Review of Financial Studies* 9(1),
  69–107. `qf_bates` and its engines ([BATES](BATES.md)).
- S. G. Kou (2002), A jump-diffusion model for option pricing, *Management
  Science* 48(8), 1086–1101. `qf_cf_models`; the double-exponential Bates
  ([BATES_DOUBLE_EXP](BATES_DOUBLE_EXP.md)).
- D. B. Madan, P. Carr and E. C. Chang (1998), The variance gamma process and
  option pricing, *European Finance Review* 2, 79–105,
  [doi:10.1023/A:1009703431535](https://doi.org/10.1023/A:1009703431535).
  `qf_variance_gamma`, `qf_vg_bermudan`, `qf_vg_calibration`
  ([VARIANCE_GAMMA](VARIANCE_GAMMA.md)).
- P. Christoffersen, S. Heston and K. Jacobs (2009), The shape and term
  structure of the index option smirk: why multifactor stochastic volatility
  models work so well, *Management Science* 55(12), 1914–1932. Double Heston
  in `qf_cf_models` ([CF_MODELS](CF_MODELS.md)).
- O. E. Barndorff-Nielsen (1997), Normal inverse Gaussian distributions and
  stochastic volatility modelling, *Scandinavian Journal of Statistics* 24,
  1–13. `qf_cf_models`, `qf_vix_nig`, `qf_vix_two_factor`, `qf_garch_options`.
- P. Carr, H. Geman, D. Madan and M. Yor (2002), The fine structure of asset
  returns: an empirical investigation, *Journal of Business* 75(2), 305–332.
  CGMY in `qf_cf_models`.
- W. Schoutens and J. L. Teugels (1998), Lévy processes, polynomials and
  martingales, *Communications in Statistics: Stochastic Models* 14
  (unverified). Meixner in `qf_cf_models`.
- E. Eberlein and U. Keller (1995), Hyperbolic distributions in finance,
  *Bernoulli* 1(3), 281–299. The generalized hyperbolic model in
  `qf_cf_models`.
- R. Schöbel and J. Zhu (1999), Stochastic volatility with an
  Ornstein–Uhlenbeck process: an extension, *European Finance Review* 3,
  23–46; and E. M. Stein and J. C. Stein (1991), Stock price distributions
  with stochastic volatility: an analytic approach, *Review of Financial
  Studies* 4(4), 727–752. `qf_schobel_zhu` ([SCHOBEL_ZHU](SCHOBEL_ZHU.md)).
- D. Duffie, J. Pan and K. Singleton (2000), Transform analysis and option
  pricing for affine jump-diffusions, *Econometrica* 68(6), 1343–1376. SVVJ
  and SVCJ in `qf_svvj` ([SVVJ](SVVJ.md)).
- P. S. Hagan, D. Kumar, A. S. Lesniewski and D. E. Woodward (2002), Managing
  smile risk, *Wilmott Magazine*, September, 84–108. `qf_sabr`,
  `qf_sabr_smile` ([SABR](SABR.md), [SABR_SMILE](SABR_SMILE.md)).
- P. Doust (2012), No-arbitrage SABR, *Journal of Computational Finance*
  15(3), 3–31. `qf_noarb_sabr`, `qf_noarb_sabr_calibration`
  ([NOARB_SABR](NOARB_SABR.md)).
- J. Andreasen and B. Huge (2011), ZABR: expansions for the masses, SSRN
  working paper (unverified). `qf_zabr`, `qf_zabr_lv`, `qf_zabr_fd`
  ([ZABR](ZABR.md)).

## Rough and forward-variance models

- O. El Euch and M. Rosenbaum (2019), The characteristic function of rough
  Heston models, *Mathematical Finance* 29(1), 3–38. `qf_rough_heston`
  ([ROUGH_HESTON](ROUGH_HESTON.md)) and `qf_lifted_heston`.
- J. Gatheral and R. Radoičić (2019), Rational approximation of the rough
  Heston solution, *International Journal of Theoretical and Applied Finance*
  22(3). The Padé solver in `qf_rough_heston`
  ([ROUGH_HESTON_PADE](ROUGH_HESTON_PADE.md)).
- E. Abi Jaber (2019), Lifting the Heston model, *Quantitative Finance*
  19(12), 1995–2013. `qf_lifted_heston` ([LIFTED_HESTON](LIFTED_HESTON.md)),
  `qf_rough_kernel` and [ROUGH_HESTON_LIFTED](ROUGH_HESTON_LIFTED.md).
- E. Abi Jaber and O. El Euch (2019), Multifactor approximation of rough
  volatility models, *SIAM Journal on Financial Mathematics* 10(2), 309–349.
  Tried as the kernel quadrature in `qf_rough_kernel` and replaced (see
  [QRHESTON](QRHESTON.md)).
- C. Bayer, P. Friz and J. Gatheral (2016), Pricing under rough volatility,
  *Quantitative Finance* 16(6), 887–904. `qf_rbergomi`
  ([RBERGOMI](RBERGOMI.md)).
- J. Gatheral, P. Jusselin and M. Rosenbaum (2020), The quadratic rough Heston
  model and the joint S&P 500/VIX smile calibration problem, *Risk*, May.
  `qf_qrheston` ([QRHESTON](QRHESTON.md)).
- L. Bergomi (2005), Smile dynamics II, *Risk*, October, 67–73; and
  L. Bergomi (2008), Smile dynamics III, *Risk*, October. `qf_bergomi2f`
  ([BERGOMI2F](BERGOMI2F.md)).
- E. Abi Jaber, C. Illand and S. Li (2022), The quintic Ornstein–Uhlenbeck
  volatility model that jointly calibrates SPX and VIX smiles, arXiv
  2212.10917 (arXiv id unverified). `qf_quintic_ou`
  ([QUINTIC_OU](QUINTIC_OU.md)).
- J. Guyon and J. Lekeufack (2023), Volatility is (mostly) path-dependent,
  *Quantitative Finance* 23(9), 1221–1258. `qf_pdv`, `qf_pdv_history`
  ([PDV](PDV.md), [PDV_HISTORY](PDV_HISTORY.md)).

## VIX, its futures and options

- Cboe, *Cboe Volatility Index Mathematics Methodology*, and *Cboe VIX Index*
  white paper (version 6.0, February 2026). `qf_vix` ([VIX](VIX.md)); the
  VVIX calculation in `qf_vix_consistency`.
- S&P Dow Jones Indices, S&P 500 VIX Futures Indices methodology. Provides the
  roll schedule in `qf_vxx` ([VXX_OPTIONS](VXX_OPTIONS.md)).
- P. Carr and L. Wu (2006), A tale of two indices, *Journal of Derivatives*
  13(3), 13–29. Model-free VIX futures in `qf_vix_futures`
  ([VIX_FUTURES](VIX_FUTURES.md)).
- Hülsbusch and Kraftschik (2017) (unverified: title and venue not recorded),
  Theorem 1. The futures identity F² = E[VIX²] − Var(VIX) in
  `qf_vix_futures`, `qf_vix_term` and `qf_vix_consistency`.
- P. Van Tassel (2018) (unverified: title and venue not recorded). Measures of
  SPX/VIX disagreement in [VIX_TERM_STRUCTURE](VIX_TERM_STRUCTURE.md).
- A. Grünbichler and F. A. Longstaff (1996), Valuing futures and options on
  volatility, *Journal of Banking & Finance* 20, 985–1001.
  `qf_vix_standalone` ([VIX_STANDALONE](VIX_STANDALONE.md)).
- J. Mencía and E. Sentana (2013), Valuation of VIX derivatives, *Journal of
  Financial Economics* 108(2), 367–391. Log-OU VIX with jumps in
  `qf_vix_standalone`.
- S. L. Heston (1997), A simple new formula for options with stochastic
  volatility, working paper; P. Carr and J. Sun (2007), A new approach for
  option pricing under stochastic volatility, *Review of Derivatives Research*
  10, 87–150; and G. G. Drimus (2012), Options on realized variance by
  transform methods: a non-affine stochastic volatility model, *Quantitative
  Finance* 12(11). The 3/2 model in `qf_three_halves`
  ([THREE_HALVES](THREE_HALVES.md)).
- M. Grasselli (2017), The 4/2 stochastic volatility model: a unified approach
  for the Heston and the 3/2 model, *Mathematical Finance* 27(4), 1013–1034.
  `qf_four_two` ([FOUR_TWO](FOUR_TWO.md)).
- A. Sepp (2008), VIX option pricing in a jump-diffusion model, *Risk*, April,
  84–89. VIX options under SVVJ in `qf_svvj`.
- J. Gatheral (2008), Consistent modeling of SPX and VIX options,
  presentation at the Fifth World Congress of the Bachelier Finance Society,
  London. `qf_dmr` ([DMR](DMR.md)).
- R. Cont and T. Kokholm (2013), A consistent pricing model for index options
  and volatility derivatives, *Mathematical Finance* 23(2), 248–274.
  `qf_cont_kokholm` ([CONT_KOKHOLM](CONT_KOKHOLM.md)).
- J. Guyon, R. Menegaux and M. Nutz (2017), Bounds for VIX futures given
  S&P 500 smiles, *Finance and Stochastics* 21(3), 593–630. `qf_vix_bounds`
  ([VIX_BOUNDS](VIX_BOUNDS.md)).
- J. Guyon (2020), The joint S&P 500/VIX smile calibration puzzle solved,
  *Risk*, April; and J. Guyon (2024), Dispersion-constrained martingale
  Schrödinger problems and the exact joint S&P 500/VIX smile calibration
  puzzle, *Finance and Stochastics* 28 (unverified). `qf_vix_schrodinger`
  ([VIX_SCHRODINGER](VIX_SCHRODINGER.md)) and `qf_vix_bounds`.
- A. Zaugg and L. A. Grzelak (2026), the VIX-derived volatility (VDV) model:
  a VIX-first joint SPX–VIX framework, arXiv
  [2608.01479](https://arxiv.org/abs/2608.01479). `qf_vdv`, `vdv_fit`
  ([VDV](VDV.md)). The guide corrects the paper's Heston table.
- Yang, Su and Horvath (2026), Rough instantaneous squared VIX (RISVIX), arXiv
  [2611.07120](https://arxiv.org/abs/2611.07120). Step 1 is in `qf_risvix`
  ([RISVIX](RISVIX.md)).
- Luo, Zhang and Zhang (2019) (unverified: title and venue not recorded). The
  Markovian ISVIX model, the α = 1 case of `qf_risvix`.
- J. Baldeaux and A. Badran (2014), Consistent modelling of VIX and equity
  derivatives using a 3/2 plus jumps model, *Applied Mathematical Finance*
  21(4), 299–312. **Not implemented**; discussed in
  [THREE_HALVES](THREE_HALVES.md).
- M. Grasselli, A. Stanghellini and S. Svaluto-Ferro (2026), A joint
  framework for SPX, VIX and VXX, arXiv
  [2611.25047](https://arxiv.org/abs/2611.25047). **Reviewed, not
  implemented** ([SIGNATURE_SPX_VIX_VXX_REVIEW](SIGNATURE_SPX_VIX_VXX_REVIEW.md)).

## GARCH and time-series econometrics

- L. R. Glosten, R. Jagannathan and D. E. Runkle (1993), On the relation
  between the expected value and the volatility of the nominal excess return
  on stocks, *Journal of Finance* 48(5), 1779–1801. GJR in `qf_garch_fit`,
  `qf_gjr_garch`, `qf_gjr_garch_mc` and `qf_vx_garch`.
- R. F. Engle and V. K. Ng (1993), Measuring and testing the impact of news on
  volatility, *Journal of Finance* 48(5), 1749–1778. NAGARCH in
  `qf_garch_fit`, `qf_garch_options`, `qf_vx_garch` and `qf_level_vol`
  ([VX_GARCH](VX_GARCH.md), [VXX_VOL](VXX_VOL.md),
  [COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md), [GARCH_OHLC](GARCH_OHLC.md)).
- R. F. Engle and J. G. Rangel (2008), The spline-GARCH model for
  low-frequency volatility and its global macroeconomic causes, *Review of
  Financial Studies* 21(3), 1187–1222. A unit-mean GARCH component times a
  slowly varying deterministic variance; the NAGARCH form of `qf_level_vol`
  ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md)) (unverified: page range).
- C. Varin and P. Vidoni (2005), A note on composite likelihood inference and
  model selection, *Biometrika* 92(3), 519–528. The CLIC with effective
  parameters tr(J H⁻¹), printed by `commodity_level_vol` and
  `commodity_corr` ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md),
  [COMMODITY_CORR](COMMODITY_CORR.md)).
- R. A. Fisher (1915), Frequency distribution of the values of the
  correlation coefficient in samples from an indefinitely large population,
  *Biometrika* 10(4), 507–521. The z transform used to compare correlations
  of adjacent contracts in `commodity_corr`
  ([COMMODITY_CORR](COMMODITY_CORR.md)).
- J.P. Morgan/Reuters (1996), *RiskMetrics — Technical Document*, 4th ed.
  The EWMA variance (λ = 0.94) of `related_vol`
  ([RELATED_COMMODITY_VOL](RELATED_COMMODITY_VOL.md)) and the pooled EWMA
  correlation of `commodity_corr`.
- R. F. Engle and A. J. Patton (2001), What good is a volatility model?,
  *Quantitative Finance* 1(2), 237–245. `etf_iv_vol`
  ([ETF_IMPLIED_VOL](ETF_IMPLIED_VOL.md)).
- H. Han and D. Kristensen (2014), Asymptotic theory for the QMLE in GARCH-X
  models with stationary and nonstationary covariates, *Journal of Business
  & Economic Statistics* 32(3), 416–429. The GARCH-X fits of `etf_iv_vol`.
- K. R. French and R. Roll (1986), Stock return variances: the arrival of
  information and the reaction of traders, *Journal of Financial Economics*
  17(1), 5–26. The weekend-variance benchmark for the calendar study of
  `commodity_level_vol --calendar` ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md)).
- R. Roll (1984), Orange juice and weather, *American Economic Review* 74(5),
  861–880. Weather as public information priced by futures; motivates the
  weekend study ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md)).
- J.-C. Duan (1995), The GARCH option pricing model, *Mathematical Finance*
  5(1), 13–32. Risk-neutral NAGARCH in `qf_garch_options`
  ([GARCH_OPTIONS](GARCH_OPTIONS.md)).
- J.-C. Duan, G. Gauthier and J.-G. Simonato (1999), An analytical
  approximation for the GARCH option pricing model, *Journal of Computational
  Finance* 2(4), 75–116. The Edgeworth engine in `qf_gjr_garch`
  ([GJR_GARCH](GJR_GARCH.md)).
- S. L. Heston and S. Nandi (2000), A closed-form GARCH option valuation model,
  *Review of Financial Studies* 13(3), 585–625. `qf_garch_options`.
- R. F. Engle (2002), Dynamic conditional correlation: a simple class of
  multivariate GARCH models, *Journal of Business & Economic Statistics*
  20(3), 339–350. `qf_dcc` ([SPY_VXX_DCC](SPY_VXX_DCC.md)).
- L. Cappiello, R. F. Engle and K. Sheppard (2006), Asymmetric dynamics in the
  correlations of global equity and bond returns, *Journal of Financial
  Econometrics* 4(4), 537–572. ADCC in `qf_dcc`.
- T. Bollerslev and J. M. Wooldridge (1992), Quasi-maximum likelihood
  estimation and inference in dynamic models with time-varying covariances,
  *Econometric Reviews* 11(2), 143–172. Robust standard errors in
  `qf_garch_fit`, `qf_vx_garch` and `qf_dcc`.
- Q. H. Vuong (1989), Likelihood ratio tests for model selection and
  non-nested hypotheses, *Econometrica* 57(2), 307–333. `vxx_vol_fit`;
  date-clustered in `commodity_corr` ([COMMODITY_CORR](COMMODITY_CORR.md)).
- F. X. Diebold and C. Li (2006), Forecasting the term structure of
  government bond yields, *Journal of Econometrics* 130(2), 337–364. The
  dynamic Nelson–Siegel model of `qf_commodity_dns`
  ([COMMODITY_DNS](COMMODITY_DNS.md)).
- N. S. Grønborg and A. Lunde (2016), Analyzing oil futures with a dynamic
  Nelson–Siegel model, *Journal of Futures Markets* 36(2), 153–173.
  `qf_commodity_dns` (unverified: volume, issue and pages).
- F. X. Diebold and R. S. Mariano (1995), Comparing predictive accuracy,
  *Journal of Business & Economic Statistics* 13(3), 253–263; with
  W. K. Newey and K. D. West (1987), A simple, positive semi-definite,
  heteroskedasticity and autocorrelation consistent covariance matrix,
  *Econometrica* 55(3), 703–708. The hedge test in `spy_vxx_dcc`; Newey–West
  standard errors also in `commodity_meanrev`, `commodity_relbasis` and
  the spanning regressions of `commodity_basis_momentum`.
- D. A. Dickey and W. A. Fuller (1979), Distribution of the estimators for
  autoregressive time series with a unit root, *Journal of the American
  Statistical Association* 74(366), 427–431. The ADF test in `qf_coint`,
  with p-values simulated at the sample size; used by `commodity_coint` and
  `commodity_meanrev` ([COMMODITY_COINT](COMMODITY_COINT.md),
  [COMMODITY_MEANREV](COMMODITY_MEANREV.md)).
- R. F. Engle and C. W. J. Granger (1987), Co-integration and error
  correction: representation, estimation, and testing, *Econometrica* 55(2),
  251–276. The Engle–Granger test in `qf_coint`.
- S. Johansen (1991), Estimation and hypothesis testing of cointegration
  vectors in Gaussian vector autoregressive models, *Econometrica* 59(6),
  1551–1580. Trace and maximum-eigenvalue tests with a restricted constant,
  and the LR test of a known vector, in `qf_coint`.
- M. Osterwald-Lenum (1992), A note with quantiles of the asymptotic
  distribution of the maximum likelihood cointegration rank test
  statistics, *Oxford Bulletin of Economics and Statistics* 54(3), 461–472.
  The published 5% points that `test_coint` checks the simulated ones
  against.
- T. S. Breusch and A. R. Pagan (1979), A simple test for
  heteroscedasticity and random coefficient variation, *Econometrica*
  47(5), 1287–1294; and H. Glejser (1969), A new test for
  heteroskedasticity, *Journal of the American Statistical Association*
  64(325), 316–323. The variance-on-level regressions of `commodity_cy_het`
  ([COMMODITY_CY_HET](COMMODITY_CY_HET.md)).
- A. W. Lo and A. C. MacKinlay (1988), Stock market prices do not follow
  random walks: evidence from a simple specification test, *Review of
  Financial Studies* 1(1), 41–66. The bias-corrected overlapping variance
  ratio of `commodity_meanrev`.
- J. H. Kim (2006), Wild bootstrapping variance ratio tests, *Economics
  Letters* 92(1), 38–43. The random-sign wild bootstrap for the variance
  ratio p-values of `commodity_meanrev` (cited here for the method; the
  guide does not cite it).
- P. R. Hansen, Z. Huang and H. H. Shek (2012), Realized GARCH: a joint model
  for returns and realized measures of volatility, *Journal of Applied
  Econometrics* 27(6), 877–906. `qf_realized_garch`
  ([REALIZED_GARCH](REALIZED_GARCH.md)).
- Z. Huang, T. Wang and P. R. Hansen (2017), Option pricing with the realized
  GARCH model: an analytical approximation approach, *Journal of Futures
  Markets* 37(4), 328–358 (unverified). The log-linear form and its pricing
  measure in `qf_realized_garch`.
- C. Tong and Z. Huang (2020), Pricing VIX options with realized volatility,
  SSRN 3724718. The Realized GARCH fit in `realized_garch_fit`; VIX-option
  pricing not yet implemented.
- O. E. Barndorff-Nielsen, P. R. Hansen, A. Lunde and N. Shephard (2008),
  Designing realised kernels to measure the ex-post variation of equity prices
  in the presence of noise, *Econometrica* 76(6), 1481–1536; and (2009),
  Realized kernels in practice: trades and quotes, *Econometrics Journal*
  12(3), C1–C32. The Parzen realized kernel and bandwidth in
  `tools/spy_realized.py`.
- M. Parkinson (1980), The extreme value method for estimating the variance of
  the rate of return, *Journal of Business* 53(1), 61–65.
  [VIX_FUTURES_HISTORY](VIX_FUTURES_HISTORY.md),
  [COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md), [GARCH_OHLC](GARCH_OHLC.md).
- M. B. Garman and M. J. Klass (1980), On the estimation of security price
  volatilities from historical data, *Journal of Business* 53(1), 67–78.
  Range estimator of `qf_level_vol` and `qf_garch_fit`
  ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md), [GARCH_OHLC](GARCH_OHLC.md)).
- L. C. G. Rogers and S. E. Satchell (1991), Estimating variance from high,
  low and closing prices, *Annals of Applied Probability* 1(4), 504–512.
  Drift-robust range estimator of `qf_level_vol` and `qf_garch_fit`
  ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md), [GARCH_OHLC](GARCH_OHLC.md)).
- N. Shephard and K. Sheppard (2010), Realising the future: forecasting with
  high-frequency-based volatility (HEAVY) models, *Journal of Applied
  Econometrics* 25(2), 197–231. Realized measures driving short-run and
  returns long-run volatility; compare the combined close and range EWMA
  of [COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md).
- T. G. Andersen, T. Bollerslev, F. X. Diebold and P. Labys (2003), Modeling
  and forecasting realized volatility, *Econometrica* 71(2), 579–625.
  Realized variance from 15-minute bars in `tools/kibot_rv.py` and
  `intraday_rv` ([INTRADAY_RV](INTRADAY_RV.md)).
- F. Corsi (2009), A simple approximate long-memory model of realized
  volatility, *Journal of Financial Econometrics* 7(2), 174–196. The HAR
  models of `intraday_rv`.
- T. G. Andersen, T. Bollerslev and F. X. Diebold (2007), Roughing it up:
  including jump components in the measurement, modeling and forecasting of
  return volatility, *Review of Economics and Statistics* 89(4), 701–720.
  The continuous and jump components in `intraday_rv`.
- O. E. Barndorff-Nielsen and N. Shephard (2004), Power and bipower
  variation with stochastic volatility and jumps, *Journal of Financial
  Econometrics* 2(1), 1–37. Bipower variation in `tools/kibot_rv.py` (cited
  here for the method; the guide does not cite it).
- A. J. Patton and K. Sheppard (2015), Good volatility, bad volatility:
  signed jumps and the persistence of volatility, *Review of Economics and
  Statistics* 97(3), 683–697. The semivariance models of `intraday_rv`.
- T. Bollerslev, A. J. Patton and R. Quaedvlieg (2016), Exploiting the
  errors: a simple approach for improved volatility forecasting, *Journal
  of Econometrics* 192(1), 1–18. The quarticity-adjusted HARQ of
  `intraday_rv`.

## Smiles, surfaces and densities

- J. Gatheral and A. Jacquier (2014), Arbitrage-free SVI volatility surfaces,
  *Quantitative Finance* 14(1), 59–71, arXiv
  [1204.0646](https://arxiv.org/abs/1204.0646). `qf_svi`, `qf_ssvi`.
- S. Hendriks and C. Martini (2019), The extended SSVI volatility surface,
  *Journal of Computational Finance* 22(5) (unverified). eSSVI in `qf_ssvi`
  and `qf_surface`.
- G. Corbetta, P. Cohort, I. Laachir and C. Martini (2019), Robust calibration
  and arbitrage-free interpolation of SSVI slices, arXiv
  [1804.04924](https://arxiv.org/abs/1804.04924), section 7.2. The short end in
  [ESSVI_SHORT_END](ESSVI_SHORT_END.md).
- J. Andreasen and B. Huge (2011), Volatility interpolation, *Risk*, March,
  76–79. `qf_andreasen_huge` ([ANDREASEN_HUGE](ANDREASEN_HUGE.md)).
- N. Kahale (2004), An arbitrage-free interpolation of volatilities, *Risk*,
  May, 102–106. `qf_kahale` ([KAHALE](KAHALE.md)).
- L. A. Grzelak (2019), The CLV framework: a fresh look at efficient pricing
  with smile, *International Journal of Computer Mathematics* 96(11)
  (unverified). `qf_normal_clv`, `qf_sqrt_clv` ([NORMAL_CLV](NORMAL_CLV.md),
  [SQRT_CLV](SQRT_CLV.md)).
- D. Bertsimas and I. Popescu (2002), On the relation between option and stock
  prices: a convex optimization approach, *Operations Research* 50(2),
  358–374. `qf_tail_bounds` ([TAIL_BOUNDS](TAIL_BOUNDS.md)).
- C. Fernández and M. F. J. Steel (1998), On Bayesian modeling of fat tails and
  skewness, *Journal of the American Statistical Association* 93, 359–371.
  Two-piece skewing in `qf_terminal_dist` ([TERMINAL_DIST](TERMINAL_DIST.md)).

## Interest-rate hybrids and stochastic local volatility

- O. Vasicek (1977), An equilibrium characterization of the term structure,
  *Journal of Financial Economics* 5(2), 177–188. `qf_bsm_vasicek`
  ([BSM_VASICEK](BSM_VASICEK.md)); the bond prices in `qf_ccd`.
- J. Hull and A. White (1990), Pricing interest-rate-derivative securities,
  *Review of Financial Studies* 3(4), 573–592. `qf_bsm_hull_white`,
  `qf_bsm_hw_bermudan`, `qf_hybrid_hw_path`, `qf_heston_hw_fd`.
- J. C. Cox, J. E. Ingersoll and S. A. Ross (1985), A theory of the term
  structure of interest rates, *Econometrica* 53(2), 385–407.
  `qf_cir_equity` ([CIR_EQUITY](CIR_EQUITY.md)).
- G. R. Duffee (2002), Term premia and interest rate forecasts in affine
  models, *Journal of Finance* 57(1), 405–443. The essentially affine risk
  premia of `qf_ccd` ([COMMODITY_CCD](COMMODITY_CCD.md)).
- Q. Dai and K. J. Singleton (2000), Specification analysis of affine term
  structure models, *Journal of Finance* 55(5), 1943–1978. The A0(3)
  maximal-model classification behind `qf_ccd`.
- R.-R. Chen and L. Scott (1993), Maximum likelihood estimation for a
  multifactor equilibrium model of the term structure of interest rates,
  *Journal of Fixed Income* 3(3), 14–31. The exact-inversion likelihood of
  the paper `qf_ccd` replicates (not used: we filter all series).
- L. A. Grzelak and C. W. Oosterlee (2011), On the Heston model with
  stochastic interest rates, *SIAM Journal on Financial Mathematics* 2(1),
  255–286. H1-HW in `qf_heston` ([H1_HW](H1_HW.md)).
- A. Battauz and F. Rotondi (2022), *Computational Management Science*,
  [doi:10.1007/s10287-022-00427-x](https://link.springer.com/article/10.1007/s10287-022-00427-x)
  (title unverified). American calls under Gaussian rates
  ([CIR_HW_BERMUDAN_COMPARE](CIR_HW_BERMUDAN_COMPARE.md)).
- A. W. van der Stoep, L. A. Grzelak and C. W. Oosterlee (2014), The Heston
  stochastic-local volatility model: efficient Monte Carlo simulation,
  *International Journal of Theoretical and Applied Finance* 17(7)
  (unverified); and J. Guyon and P. Henry-Labordère (2012), Being particular
  about calibration, *Risk*, January. Particle leverage in
  `qf_heston_slv_calibration` and `qf_heston_slv_fdm`
  ([HESTON_SLV_CALIBRATION](HESTON_SLV_CALIBRATION.md)).

## Numerical methods

- C. F. Van Loan (1978), Computing integrals involving the matrix
  exponential, *IEEE Transactions on Automatic Control* 23(3), 395–404. The
  exact transition covariance in `qf_ccd` ([COMMODITY_CCD](COMMODITY_CCD.md)).
- J. Crank and P. Nicolson (1947), with R. Rannacher (1984), Finite element
  solution of diffusion problems with irregular data, *Numerische Mathematik*
  43, 309–327. Time stepping in `qf_fd`.
- R. E. Bank, W. M. Coughran, W. Fichtner, E. H. Grosse, D. J. Rose and
  R. K. Smith (1985), Transient simulation of silicon devices and circuits,
  *IEEE Transactions on Computer-Aided Design* 4(4), 436–451. TR-BDF2
  ([TRBDF2](TRBDF2.md)).
- K. J. in 't Hout and S. Foulon (2010), ADI finite difference schemes for
  option pricing in the Heston model with correlation, *International Journal
  of Numerical Analysis and Modeling* 7(2), 303–320. Hundsdorfer–Verwer and
  Craig–Sneyd ADI in `qf_heston_fd`, `qf_zabr_fd` and `qf_sabr`.
- S. M. Cox and P. C. Matthews (2002), Exponential time differencing for stiff
  systems, *Journal of Computational Physics* 176(2), 430–455; and A.-K.
  Kassam and L. N. Trefethen (2005), Fourth-order time-stepping for stiff
  PDEs, *SIAM Journal on Scientific Computing* 26(4), 1214–1233. ETDRK4 in
  `qf_lifted_heston`.
- B. Burley (2020), Practical hash-based Owen scrambling, *Journal of Computer
  Graphics Techniques* 9(4); and S. Joe and F. Y. Kuo (2008), Constructing
  Sobol sequences with better two-dimensional projections, *SIAM Journal on
  Scientific Computing* 30(5), 2635–2654. `qf_sobol_directions`,
  `qf_sobol_bridge`, `qf_heston_rqmc` ([HESTON_SOBOL](HESTON_SOBOL.md)).
- J. K. Salmon, M. A. Moraes, R. O. Dror and D. E. Shaw (2011), Parallel random
  numbers: as easy as 1, 2, 3, *Proceedings of SC11*. Philox in
  `qf_mc_random`.
- M. Li (2011), An adaptive successive over-relaxation method for computing
  the Black–Scholes implied volatility, *Quantitative Finance* 11(8),
  1245–1269 (unverified). LiRS in [LIRS_IV](LIRS_IV.md).

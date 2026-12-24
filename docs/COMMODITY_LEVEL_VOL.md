# Level-dependent volatility of commodity futures

[Back to features](FEATURES.md)

Does the volatility of a commodity futures return depend on how far the price
has moved from its long-run level? The hypothesis is that variance is roughly
quadratic in the price relative to its trailing multi-year average: both very
low prices (distress, production cuts) and very high prices (low stocks,
stock-outs) bring more volatility than normal prices do. The theory of
storage predicts the high-price side (Deaton and Laroque 1992; Ng and Pirrong
1994; Kogan, Livdan and Yaron 2009). The study controls for the Samuelson
(1965) maturity effect and for calendar seasonality. Recent volatility can
be controlled for by a RiskMetrics EWMA (`--ewma`, one parameter) or by a
NAGARCH(1,1) component (`--nagarch`, three parameters).

`qf_level_vol` holds the model and estimators; `commodity_level_vol` runs the
study on one daily futures panel.

## Data and observations

The panels come from `tools/futures_panel.py --daily --tenors 1,2,3,6,12`:
the 1st, 2nd, 3rd, 6th and 12th nearby contracts, unadjusted.

Each observation is a daily log return of the same contract:
- returns on roll days, when the n-th nearby changes contract, are dropped;
- so are returns within about a week of the last trading day (τ < 0.02
  years);
- returns next to a missing or non-positive price drop out too, including
  CL in April 2020.

Each return is paired with three quantities.
- **τ**: the contract's years to its last trading day.
- **The level deviation d**: the front contract's log price on the previous
  day minus its mean over the previous W years (default 5). Until W years of
  history exist the window expands. The sample starts 2 years after the first
  date, so runs with W = 3, 5 and 10 use the same returns and their
  likelihoods compare.
- **The slope**: the previous day's annualized basis (ln F₁ − ln F₄)/(τ₄ − τ₁)
  between the 1st and 6th nearbies. It is positive in backwardation.

## Model

Daily variance h, per trading day, follows the log form

    log h = c + s e^{−κτ} + (a d + b d²)(1 + λ e^{−κτ}) + g·slope
            + Σ_{k≤H} (u_k cos 2πkt + w_k sin 2πkt)

with r = √h·e, where e is a standardized Student-t (or, with `--gaussian`,
Gaussian) error. The terms:
- s e^{−κτ} is the Samuelson effect: volatility rises as expiry approaches,
  at rate κ;
- a d + b d² is the level effect: b > 0 makes variance U-shaped in d, with
  its minimum at d* = −a/(2b);
- λ lets the level effect differ between short and long maturities (λ > 0
  puts more of it at the front);
- g·slope is the alternative state variable;
- with `--ewma`, φ·log v is added, where v is the RiskMetrics EWMA variance
  of the same column's past returns (centered at its sample mean):
  v_t = 0.94 v_{t−1} + 0.06 r²_{t−1}, updated only by same-contract returns
  (roll days and τ < 0.02 skip the update), started from the mean square of
  the first 60 returns. φ = 1 would be pure RiskMetrics scaled by the
  Samuelson, level and seasonal terms; `--ewma-lambda` changes the decay;
- the harmonics give calendar seasonality in variance (`--seasonal H`; corn
  in summer, NG in winter).

`--components` instead uses

    h = e^{S(t) + φ log v} (e^c + e^{c_S} e^{−2κτ} e^{a d + b d² + g·slope}),

in which only the short-maturity component depends on the level.

**Estimation.** The composite log-likelihood treats the returns of different
tenors on one date as independent; it is maximized by BFGS. Because the
returns on a date are strongly correlated, plain Hessian standard errors are
too small. The study reports:
- date-clustered sandwich standard errors, with the scores summed by date;
- block-bootstrap standard errors and percentile intervals: circular blocks
  of 126 consecutive dates (about six months) are resampled as date weights
  in the likelihood and the model is refit.

The bootstrap also captures the volatility clustering that the model leaves
out, and it gives the widest intervals.

**Model selection.** Because the composite likelihood counts each date about
five times, AIC's penalty of 2k is far too small, and the LR statistics are
not χ². The model table therefore also prints the composite-likelihood
information criterion of Varin and Vidoni (2005):

    CLIC = −2 ℓ_c + 2 p_eff,   p_eff = tr(J H⁻¹)

Here:
- ℓ_c is the composite log-likelihood;
- H is the negative Hessian;
- J is the outer product of the scores summed by date (the "meat" of the
  sandwich).

When the likelihood is correctly specified and the tenors are independent,
p_eff equals k. In these fits it is 3.0–4.4 times k.

**Binned volatility.** Without any functional form, √(252·mean r²) is
computed for d in bins of width 0.2. This is done for all maturities, for
short maturities (τ < 0.25) and for long ones (0.4 ≤ τ < 1.5), with
block-bootstrap 90% intervals. Each bin also reports the number of distinct
calendar years behind it: an extreme bin often rests on only a few episodes.

## Usage

    commodity_level_vol c:\data\futures_panels\cl_daily.txt --seasonal 2
    commodity_level_vol c:\data\futures_panels\cl_daily.txt --seasonal 2 --window 10 --boot 0

Options:
- `--cols` selects the tenors;
- `--slope-col` sets the slope's far column;
- `--kappa` fixes κ;
- `--boot B` and `--block L` set the bootstrap (default 100 replications of
  126-date blocks; 0 skips it);
- `--start-years` and `--tau-min` set the sample;
- `--ewma` (with `--ewma-lambda L`, default 0.94), `--ewma-fit-lambda`,
  `--garch` and `--nagarch` add a volatility control;
- `--controls` runs only the comparison of the four controls (below).

The program prints:
- the binned tables, of volatility and of realized volatility relative to
  the EWMA forecast;
- five nested models (Samuelson only; + level; + level × maturity; slope
  without level; level, interaction and slope);
- the estimates with Hessian and clustered standard errors;
- the bootstrap for the level × maturity model, with d* and the volatility
  ratios at d = ±0.5;
- that model's fitted volatility by d at τ = 0.1 and 1 year.

A run with 100 bootstrap replications takes 40–60 minutes; without the
bootstrap, about 3 minutes.

## Results

The data are Bloomberg daily panels, 1974–2026, with the start depending on
the commodity. Settings: W = 5 years, two calendar harmonics, Student-t
errors, and 200 bootstrap replications of six-month blocks.

**The level effect is large everywhere.** Adding a d + b d² to the
Samuelson-only model (8 parameters) raises the composite log-likelihood by
400–2,000 points.

| | sample | returns | LR level | b (boot se) | d* [90%] | vol ratio d = −0.5 [90%] | vol ratio d = +0.5 [90%] |
|---|---|---|---|---|---|---|---|
| CL | 1985–2026 | 48,048 | 2,629 | 2.53 (0.40) | 0.06 [0.00, 0.13] | 1.52 [1.37, 1.69] | 1.29 [1.16, 1.45] |
| HO | 1988–2026 | 44,899 | 1,672 | 2.29 (0.33) | 0.06 [−0.00, 0.12] | 1.43 [1.28, 1.69] | 1.25 [1.15, 1.37] |
| NG | 1992–2026 | 40,406 | 1,414 | 1.94 (0.42) | −0.04 [−0.12, 0.04] | 1.15 [1.08, 1.26] | 1.22 [1.14, 1.31] |
| HG | 1990–2026 | 38,269 | 793 | 1.28 (0.51) | −0.08 [−0.62, 0.09] | 1.08 [0.92, 1.34] | 1.16 [1.11, 1.25] |
| C | 1974–2026 | 49,541 | 2,305 | 2.68 (1.14) | −0.23 [−0.57, −0.12] | 1.02 [0.84, 1.20] | 1.55 [1.42, 1.73] |
| W | 1974–2026 | 40,960 | 1,797 | 1.39 (0.50) | −0.39 [−0.91, −0.19] | 0.92 [0.80, 1.06] | 1.46 [1.36, 1.62] |
| S | 1974–2026 | 48,050 | 1,829 | 2.00 (0.75) | −0.28 [−0.80, −0.14] | 0.97 [0.77, 1.20] | 1.71 [1.55, 1.87] |
| GC | 1977–2026 | 56,608 | 3,959 | 0.94 (0.13)* | −0.63 [−3.9, −0.18] | 0.84 [0.64, 1.08] | 1.52 [1.41, 1.67] |

How to read the table:
- **LR level** is twice the log-likelihood gain of the level model over the
  Samuelson-only model.
- **b and its standard error** come from the level × maturity model's block
  bootstrap.
- **d\*** is the level of minimum variance.
- **The volatility ratios** are relative to d = 0, at τ = 0.1 years, with
  bootstrap 90% intervals. The ratios at τ = 1 year are close to these.
- **\*Gold:** the Samuelson effect is absent (κ = 0.004), which leaves the
  interaction λ unidentified. Gold's b is therefore the level model's, with
  a date-clustered standard error.

**The shape differs by sector.**
- **Energy (CL, HO, NG): U-shaped, as hypothesized.** Variance is lowest
  near the five-year mean (d\* within 0.06 of zero). For CL and HO, a price
  40% (e^{−0.5}) below its five-year mean raises volatility more (×1.5) than
  a price 65% above it (×1.3). NG's U is nearly symmetric.
- **Copper:** a weak U.
- **Grains (C, W, S) and gold: mostly one-sided.** Volatility rises with
  high prices (×1.5–1.7 at d = +0.5) and is flat or slightly lower at low
  prices. The minimum lies well below the mean.

  This is the "inverse leverage" pattern of storable commodities, and the
  theory of storage predicts it. When stocks are scarce, prices are high and
  supply shocks cannot be buffered.

The binned volatilities show the same shapes without a functional form. For
CL short maturities, annualized volatility runs:

| d bin | < −0.6 | −0.6 to −0.4 | −0.4 to −0.2 | −0.2 to 0 | 0 to 0.2 | 0.2 to 0.4 | 0.4 to 0.6 | ≥ 0.6 |
|---|---|---|---|---|---|---|---|---|
| volatility (%) | 85.6 | 46.8 | 38.5 | 27.9 | 28.4 | 31.5 | 41.5 | 38.1 |

For corn short maturities it runs:

| d bin | −0.6 to −0.4 | −0.4 to −0.2 | −0.2 to 0 | 0 to 0.2 | 0.2 to 0.4 | 0.4 to 0.6 | ≥ 0.6 |
|---|---|---|---|---|---|---|---|
| volatility (%) | 22.5 | 21.2 | 18.9 | 22.6 | 27.8 | 33.2 | 31.5 |

The extreme bins rest on few episodes. CL's d < −0.6 bin covers 4 calendar
years (1986, 2008–09, 2015–16 and 2020), and its 90% bootstrap interval is
48–128%.

**The level effect is not concentrated at the front.** The interaction λ is
near zero for CL (0.08), HO (0.01) and soybeans (0.01). It is negative for
NG (−0.34 [−0.54, −0.10]) and corn (−0.34 [−0.58, −0.04]), where the level
moves long-maturity volatility proportionally more. The Samuelson term
itself is large: for CL, volatility at τ = 0.1 is 1.37 times that at τ = 1
for every d. The level effect multiplies the whole term structure rather
than only its short end.

**Window.** The table gives the LR of the level × maturity model against
Samuelson only, for each trailing window W. The sample is the same in all
three columns.

| | W = 3 | W = 5 | W = 10 |
|---|---|---|---|
| CL | **3,556** | 2,629 | 1,630 |
| HO | **2,320** | 1,672 | 923 |
| NG | **1,514** | 1,426 | 877 |
| HG | **1,361** | 798 | 1,300 |
| C | 1,770 | 2,321 | **2,730** |
| W | 1,323 | 1,800 | **2,411** |
| S | 1,486 | **1,829** | 1,818 |
| GC | 3,265 (not converged) | 3,972 | **4,396** |

Energy and copper prefer a short window. With W = 3, CL's high-price side is
stronger (×1.49 at d = +0.5). With W = 10 it disappears (×1.04): what
matters for energy is distance from the last few years' prices. Grains and
gold prefer the 10-year window and stay one-sided.

**Slope against level.** The slope alone (model 4) is a much weaker state
variable than the level: its LR is 0–1,100 against 800–4,000. Given the
level, the slope adds a lot for wheat (+841), NG (+346), gold (+293), corn
(+167) and copper (+109), and little for CL (+6), HO (+36) and soybeans (0).
Its sign changes once the level is in the model, so the two states are
collinear (correlation 0.5–0.65, except gold at −0.2). They should be read
jointly.

**Caveats.**
- **Recent volatility.** A crash makes d very negative and makes recent
  volatility high, so without a volatility control d partly stands for
  volatility clustering. The EWMA section below shows this is most of the
  effect.
- **NG's d includes its seasonal.** NG's front-month price, and hence d,
  include the winter–summer seasonal.
- **Composite likelihood.** The LR statistics are not χ². Their size is
  indicative; the bootstrap and clustered standard errors carry the
  inference.
- **Gold's Samuelson effect is absent.** Gold's maturity effect is nil, and
  its slope mostly reflects interest rates.

## Controlling for recent volatility (EWMA)

The table compares runs with `--ewma` (decay 0.94, W = 5, two harmonics),
using date-clustered standard errors. "LR level" is the level model's LR
against the Samuelson + EWMA model. The volatility ratios are relative to
d = 0, at τ = 0.1.

| | φ | LR level | b (se) | vol ratio d = −0.5 | vol ratio d = +0.5 |
|---|---|---|---|---|---|
| CL | 0.85 | 249 | 0.86 (0.11) | 1.12 | 1.11 |
| HO | 0.82 | 176 | 0.76 (0.12) | 1.12 | 1.09 |
| NG | 0.84 | 114 | 0.43 (0.10) | 1.04 | 1.07 |
| HG | 0.81 | 50 | 0.28 (0.13) | 1.02 | 1.04 |
| C | 0.86 | 97 | 0.55 (0.16) | 1.03 | 1.11 |
| W | 0.85 | 112 | 0.47 (0.15) | 1.01 | 1.10 |
| S | 0.82 | 166 | 0.77 (0.25) | 1.01 | 1.22 |
| GC | 0.89 | 319 | 0.20 (0.12)* | 0.92 | 1.14 |

\*Gold's level effect is mostly linear: a = 0.46 (0.10).

Notes on the table:
- φ is from the Samuelson + EWMA model; it falls to 0.74–0.80 once the
  level enters.
- For corn, HO, wheat, soybeans, copper and gold the EWMA's 60-return
  start-up drops 35–120 early returns of the farthest column, so their
  log-likelihoods differ slightly in sample from the runs without EWMA.

**Recent volatility explains most of the level effect.**
- **EWMA against level.** On CL and NG (identical samples), Samuelson +
  EWMA alone beats Samuelson + level by 2,385 and 1,798 log-likelihood
  points.
- **What survives.** Given the EWMA, the level term still adds 25–160
  points, with b two to eight clustered standard errors from zero (gold's
  effect is linear, b only 1.7 standard errors). The
  volatility ratios shrink from 1.3–1.7 to 1.0–1.2.
- **Shapes.** The sector pattern remains in weakened form: energy keeps a
  symmetric U (×1.1 at d = ±0.5), and grains and gold stay one-sided
  (soybeans ×1.22 at d = +0.5).
- **No functional form.** Realized volatility relative to the EWMA forecast,
  √(mean r²/v), is nearly flat across the d bins: 1.02–1.10 for CL and
  1.03–1.06 for corn. A pure RiskMetrics forecaster would gain little from
  d. The parametric level term partly compensates for φ < 1, the EWMA's
  under-reaction at extremes.
- **Decay.** A decay of 0.97 instead of 0.94 lowers the Samuelson + EWMA
  log-likelihood for seven of eight commodities (not copper). With the 0.97
  decay, the level LR is somewhat larger for energy and wheat, and smaller
  for corn, copper and gold.
- **Window.** With the EWMA, a 10-year window halves the energy level LRs
  (CL 128, NG 64, HO 94) and helps copper (92); grains and gold are about
  unchanged.

**Inference.** The block bootstrap without EWMA gave standard errors two to
three times the clustered ones. With the EWMA soaking up the clustering, the
gap should be smaller, but the bootstrap has not been run on the EWMA model.
If it is about twice the clustered standard errors, b stays significant for
CL, HO and NG, and becomes marginal (1.5–1.7 standard errors) for the grains,
copper and gold.

## Controlling for volatility clustering with NAGARCH

`--nagarch` multiplies the deterministic variance by a unit-mean NAGARCH(1,1)
component, in the style of spline-GARCH (Engle and Rangel 2008):

    h = g·e^D,   g' = (1 − p) + β g + α g (e − θ)²,   p = β + α(1 + θ²),

Here:
- D is the log form above;
- e = r/√h is the standardized return;
- each tenor column has its own g, updated at its observations and started
  at 1.

The deterministic terms set the long-run variance that g reverts to. θ > 0
is the leverage effect: falling prices raise volatility. The parameters are
logit p, the logit of α(1 + θ²)/p, and θ, so the process is always
stationary. All eight commodities fit in 4 minutes in parallel without the
bootstrap. The program also prints realized volatility relative to the
conditional volatility of the Samuelson + NAGARCH model, by d bin.

The table uses W = 5, two harmonics, Student-t errors and date-clustered
standard errors. The columns:
- **θ** is from model 1 → model 2;
- **ratios** are at τ = 0.1, relative to d = 0, for the long-run variance;
- **vs EWMA** is the level + NAGARCH log-likelihood minus level + EWMA.

| | persistence | θ | LR level | a (se) | b (se) | vol ratio d = −0.5 | vol ratio d = +0.5 | vs EWMA |
|---|---|---|---|---|---|---|---|---|
| CL | 0.992 | 0.32 → 0.55 | 294 | 0.80 (0.27) | 1.76 (0.28) | 1.01 | 1.51 | +106 |
| HO | 0.993 | 0.18 → 0.41 | 221 | 0.50 (0.39) | 1.87 (0.38) | 1.13 | 1.47 | +52 |
| NG | 0.994 | −0.15 → 0.22 | 108 | 1.30 (0.39) | 0.39 (0.25) | 0.74 | 1.51 | +66 |
| HG | 0.996 | 0.17 → 0.63 | 124 | 1.76 (0.49) | 0.00 (0.49) | 0.67 | 1.50 | +62 |
| C | 0.995 | −0.14 → −0.04 | 32 | 0.89 (0.56) | −1.32 (0.65) | 0.68 | 1.06 | −63 |
| W | 0.996 | −0.33 → −0.21 | 24 | 0.37 (0.35) | 0.73 (0.41) | 1.00 | 1.19 | +7 |
| S | 0.990 | −0.18 → 0.08 | 104 | 1.88 (0.47) | −1.28 (1.19) | 0.45 | 1.47 | −37 |
| GC | 0.998 | −0.54 → −0.11 | 77 | 2.78 (0.81) | −0.08 (0.49) | 0.50 | 1.97 | +55 |

**Findings.**
- **NAGARCH against EWMA.** NAGARCH has the higher log-likelihood for six
  of eight commodities, by 7–106 points with two more parameters. Corn and
  soybeans are better with the EWMA. By CLIC (below), wheat also prefers the
  EWMA. Persistence is 0.990–0.998.
- **The level term survives.** Given NAGARCH it adds 12–147 log-likelihood
  points (LR 24–294): more than with the EWMA for CL, HO and copper, less
  for corn and wheat. In corn and wheat the level barely matters once
  clustering is modeled.
- **Energy's U splits in two.** For CL the low-price side disappears
  (ratio 1.01 at d = −0.5). When the level enters, the leverage parameter θ
  rises from 0.32 to 0.55: the high volatility after crashes is clustering
  plus leverage. The high-price side remains, ×1.5 for CL and HO. HO keeps a
  small low-price effect (1.13).
- **Elsewhere the effect is monotone: volatility rises with the price.**
  This holds for NG, copper, soybeans and gold. b is insignificant or
  negative, so d\* is undefined. The ratios are large (gold 0.50 and 1.97),
  but they describe the long-run variance that a near-unit-root GARCH
  reverts to. With persistence above 0.99 the level term mostly captures
  low-frequency volatility, and over d = ±0.5 it extrapolates beyond most of
  the data (d has a standard deviation of 0.2–0.36).
- **Residual check.** Realized volatility relative to the Samuelson +
  NAGARCH conditional volatility is mildly U-shaped for energy:
  - CL: 0.95–0.99 near d = 0, 1.08–1.10 in the extreme bins;
  - NG: 0.96 near d = 0, 1.10–1.16 at the extremes;
  - gold: within 0.98–1.07.

**AIC and CLIC.** NAGARCH has two more parameters than the EWMA (model 1:
11 against 9). AIC charges only 4 points for them. CLIC charges 23–32, because
p_eff rises by 11.5–15.9. The table compares CLIC between EWMA (λ = 0.94) and
NAGARCH; positive values favor NAGARCH.

| | p_eff, level model (EWMA → NAGARCH) | ΔCLIC, level model | ΔCLIC, best model of each family |
|---|---|---|---|
| CL | 41.8 → 54.8 | +185 | +211 (EWMA 2, NAGARCH 5) |
| HO | 42.9 → 58.7 | +73 | +119 (5, 5) |
| NG | 39.3 → 50.8 | +109 | +115 (2, 3) |
| HG | 40.6 → 55.1 | +95 | +89 (5, 2) |
| C | 35.3 → 51.1 | −158 | −144 (2, 5) |
| W | 33.3 → 48.0 | −16 | −60 (5, 2) |
| S | 35.8 → 50.0 | −102 | −93 (3, 5) |
| GC | 41.0 → 55.2 | +81 | +81 (2, 2) |

CLIC confirms NAGARCH for energy, copper and gold. Corn, wheat and soybeans
prefer the EWMA: wheat flips from AIC's +10 to −16. Within each family CLIC
still selects a level model over the Samuelson model, by 8–303 points. For
corn, NAGARCH models 4 and 5 stop at the iteration limit, with the same
log-likelihood as runs that converged.

**Caveats.** The bootstrap has not been run on these models, and the
date-clustered standard errors were 2–3 times too small before volatility
clustering was modeled. The quadratic is a poor form for the commodities
where the effect is monotone; a linear level term, or the slope, fits them
almost as well.

## Comparing the volatility controls

`--controls` fits the level model (2) and the full model (5) under four
controls:
- the EWMA with decay 0.94;
- the EWMA with estimated decay;
- symmetric GARCH(1,1), which is NAGARCH with θ = 0;
- NAGARCH.

For each control it prints CLIC and pairwise Vuong statistics. A Vuong
statistic takes the composite log-likelihood difference summed by date,
subtracts the p_eff difference so that it tests the CLIC difference, and
divides by the date-clustered Newey–West standard error. All eight
commodities run in about 20 minutes in parallel.

The table below is for the level model.
- **ΔCLIC** is measured against the best control.
- **z** is the Vuong statistic of the best control against the runner-up
  from the other family (EWMA or GARCH), and of NAGARCH against symmetric
  GARCH.

| | best | EWMA | EWMA, λ̂ | GARCH | NAGARCH | λ̂ | z best vs other family | z NAGARCH vs GARCH |
|---|---|---|---|---|---|---|---|---|
| CL | NAGARCH | 185 | 129 | 207 | 0 | 0.918 | 1.44 | 3.07 |
| HO | NAGARCH | 73 | 71 | 91 | 0 | 0.926 | 1.07 | 1.99 |
| HG | NAGARCH | 95 | 80 | 130 | 0 | 0.956 | 1.49 | 2.38 |
| NG | NAGARCH | 109 | 99 | 12 | 0 | 0.928 | 1.66 | 0.58 |
| GC | GARCH | 85 | 88 | 0 | 4 | 0.947 | 1.08 | −0.33 |
| C | EWMA, λ̂ | 1 | 0 | 150 | 159 | 0.930 | 2.25 | −2.51 |
| W | EWMA, λ̂ | 9 | 0 | 33 | 25 | 0.956 | 0.39 | 0.50 |
| S | EWMA, λ̂ | 1 | 0 | 99 | 103 | 0.932 | 1.70 | −0.42 |

Model 5 gives the same ranking, except that:
- for wheat the fixed-decay EWMA is best;
- for NG, GARCH and NAGARCH tie (z = 0.02).

**Findings.**
- **NAGARCH beats the EWMA for energy and copper only through leverage.**
  Symmetric GARCH fits no better than the EWMA, or worse. θ is 0.41–0.63,
  and NAGARCH against GARCH is significant (z 2.0–3.2).
- **NG and gold prefer GARCH, without leverage.** For NG, GARCH and NAGARCH
  are close (θ 0.2). For gold, symmetric GARCH is best (θ −0.11). Both beat
  the EWMA by 85–109 CLIC points.
- **The grains prefer the EWMA.** Corn's preference is significant in the
  level model (z 2.2–2.4), but not in model 5 (z 1.9). For wheat the four controls are within 33 CLIC
  points, and no Vuong statistic exceeds 0.6.
- **Estimating the decay helps little.** λ̂ is 0.918–0.956. It gains 56 CLIC
  points for CL and 10–15 for copper and NG, and no ranking against GARCH
  changes. The EWMA loading φ is 0.72–0.82 everywhere: variance responds
  less than one-for-one to the EWMA.
- **Large CLIC differences are not significant.** Differences of 85–185 CLIC
  points give Vuong z of only 1.1–1.8, because the daily log-likelihood
  differences are heavy-tailed and clustered. Most comparisons between the
  EWMA and GARCH families are not significant at 5%. Leverage is the
  exception: the leverage parameter θ is identified sharply, so the
  NAGARCH–GARCH comparison is significant.
- **Caveats.**
  - GARCH is nested in NAGARCH at θ = 0, so their Vuong statistic is only a
    guide. A Wald test on θ with the clustered standard error makes the same
    point.
  - Two fits stopped at the iteration limit: corn NAGARCH and soybean GARCH
    in model 5.

## Tests

`test_level_vol` checks the following.
- **Panel to observations.** On a 200-date synthetic panel it checks that
  roll days, a missing price and a near-expiry contract drop out, and that d,
  the slope and the EWMA variance (against a direct recursion) are exact.
- **Recovery.** It recovers the log-form parameters (Samuelson, level,
  interaction, EWMA loading; Gaussian errors) from 6,000 simulated dates ×
  3 tenors, all within 2.2 date-clustered standard errors.
- **Control variants.** On the same panel:
  - the estimated-decay EWMA at the build's decay matches the fixed EWMA's
    likelihood (error 6e-15);
  - NAGARCH at θ = 0 matches symmetric GARCH exactly;
  - the Vuong statistic is antisymmetric, and zero against itself.
- **NAGARCH recovery.** Level model × NAGARCH component (persistence 0.97,
  θ = 0.5), simulated per tenor; all eight parameters within 2 standard
  errors.

## References

- P. A. Samuelson (1965), Proof that properly anticipated prices fluctuate
  randomly.
- A. Deaton and G. Laroque (1992), On the behaviour of commodity prices.
- V. K. Ng and S. C. Pirrong (1994), Fundamentals and volatility: storage,
  spreads, and the dynamics of metals prices.
- H. Bessembinder, J. F. Coughenour, P. J. Seguin and M. M. Smoller (1996),
  Is there a term structure of futures volatilities? Reevaluating the
  Samuelson hypothesis.
- L. Kogan, D. Livdan and A. Yaron (2009), Oil futures prices in a production
  economy with investment constraints.
- R. F. Engle and V. K. Ng (1993), Measuring and testing the impact of news
  on volatility (NAGARCH).
- R. F. Engle and J. G. Rangel (2008), The spline-GARCH model for
  low-frequency volatility and its global macroeconomic causes.
- C. Varin and P. Vidoni (2005), A note on composite likelihood inference
  and model selection.

See [BIBLIOGRAPHY](BIBLIOGRAPHY.md).

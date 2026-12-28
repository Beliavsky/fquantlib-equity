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
- `--controls` runs only the comparison of the four controls (below);
- `--calendar H` runs only the weekend and weekday study (below);
- `--cross` runs only the study of other contract months (below);
- `--ohlc FILE` runs only the comparison of range-based and close-based
  volatility (below), with `--range-est K` and `--range-lambda L`; with
  `--range-garch` it compares NAGARCH-range instead (below).
- `--seasonal-scan` runs only the calendar harmonic scan (below);
- `--delivery J` runs only the delivery-month seasonal study (below), with
  H = `--seasonal` calendar harmonics (default 2).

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

## Weekend and weekday effects

**The question.** Stock variance from Friday's close to Monday's close is only
modestly above one weekday's (French and Roll 1986). If variance accrued in
calendar time, the ratio would be 3. French and Roll concluded that much
volatility is generated by trading itself. Weather keeps changing over the
weekend, and so do the forecast models that predict it, so weather-driven
commodities should have more weekend variance, mainly in their weather
seasons.

**Method.** Each return gets a calendar code from its end date's weekday
and the number of calendar days since the previous trading date:
- a one-day return ending Tuesday–Friday;
- a return spanning 2 days (a midweek holiday);
- a return spanning 3 days (a weekend);
- a return spanning 4 or more days (a long weekend).

`--calendar H` then does two things.
1. **Binned ratios.** It prints the mean squared return of each code
   relative to all one-day returns:
   - by season and by calendar month;
   - for all multi-day returns, with block-bootstrap 90% intervals.
2. **Models.** It fits the level model, with harmonics and the chosen
   control, under four calendar specifications compared by CLIC:
   - no calendar terms;
   - a weekend effect δ₀ in log variance for multi-day returns;
   - one-day weekday effects as well (Tuesday–Thursday free, Friday minus
     their sum);
   - in addition, H annual harmonics in the weekend effect.

With NAGARCH, the calendar terms enter D, so a Monday return is
standardized by its own variance in the recursion. The test recovers all
six calendar parameters from simulated returns.

The results below use W = 5, two harmonics in the base variance, the
NAGARCH control and H = 1. All eight commodities run in about 25 minutes in
parallel. The columns:
- **ratio exp(δ₀)** is the model weekend variance ratio, with its 90%
  interval;
- **binned** is the raw multi-day/one-day ratio;
- **fitted peak and trough** is the seasonal weekend ratio by month;
- **ΔCLIC** columns are improvements over the previous specification.

| | ratio exp(δ₀) | binned | fitted peak (month) | fitted trough (month) | ΔCLIC weekend | ΔCLIC weekdays | ΔCLIC seasonal |
|---|---|---|---|---|---|---|---|
| NG | 1.61 (1.51–1.71) | 1.70 | 1.81 (Dec) | 1.44 (Jun) | 675 | 391 | 4 |
| S | 1.48 (1.39–1.57) | 1.55 | 1.67 (Jul) | 1.31 (Jan) | 483 | 53 | 9 |
| C | 1.39 (1.31–1.46) | 1.34 | 1.71 (Jun) | 1.13 (Dec) | 346 | −8 | 57 |
| W | 1.31 (1.23–1.39) | 1.31 | 1.58 (Apr) | 1.09 (Oct) | 200 | 4 | 32 |
| HO | 1.30 (1.21–1.39) | 1.33 | 1.52 (Dec) | 1.12 (Jun) | 188 | 191 | 15 |
| CL | 1.29 (1.21–1.38) | 1.38 | 1.47 (Nov) | 1.15 (May–Jun) | 189 | 137 | 4 |
| GC | 1.19 (1.11–1.27) | 1.25 | flat, 1.16–1.22 | | 76 | 90 | −19 |
| HG | 1.00 (0.93–1.08) | 0.92 | 1.14 (Dec–Jan) | 0.87 (Jun–Jul) | −9 | −21 | 3 |

**Findings.**
- **Weekend variance is far below calendar time everywhere.** The highest
  ratio is 1.6, against 3 for variance accruing in calendar time. Most
  weekend weather news is either not news, or arrives in forecasts that
  traders price on Friday or Monday.
- **The weather markets have the largest weekend effects.** NG (1.61) and
  soybeans (1.48) are highest, then corn and wheat (1.31–1.39). The metals
  look like financial assets: gold 1.19 and copper 1.00. Crude oil and
  heating oil are in between (1.3).
- **The seasonality follows the weather.** Corn's weekend ratio peaks in
  June (1.71 against 1.13 in December), during pollination weather, and
  soybeans' in July. Wheat's peaks in April, during the winter-wheat growing
  season. NG's and heating oil's peak in December. Gold's is flat.
  - The seasonal amplitude is significant for corn (z 4.4) and wheat (3.5),
    marginal for soybeans, NG, HO and copper
    (z 2.2–2.4), and not significant for CL
    or gold.
  - CLIC prefers the seasonal weekend term for all six non-metals. Copper
    prefers no calendar terms at all, and gold prefers weekday effects with
    a constant weekend effect.
- **Long weekends in the weather season are the most volatile.** Returns
  spanning 4 or more days in June–August, mostly the 4 July weekend, have
  4.2 times the one-day variance for corn and 5.4 times for soybeans.
- **Energy has visible hurricane and OPEC episodes.**
  - The binned September weekend ratio is 2.2–2.25 for CL and HO, which one
    harmonic cannot capture. These are probably Gulf hurricanes that made
    landfall over weekends.
  - Two-day returns in autumn are 4–5 times one-day returns for CL and HO.
    This is probably Thanksgiving, which in 2014 coincided with the OPEC
    meeting.
- **Weekday effects match scheduled reports.**
  - NG's Thursday one-day variance is e^0.26 = 1.30 times average: the EIA
    storage report is released on Thursdays.
  - CL's and HO's Wednesday variance is e^0.16–0.18 times average: the EIA
    petroleum status report is released on Wednesdays.
  - Gold's Thursday and Friday variance is higher, consistent with US
    macroeconomic releases.
  - Friday one-day returns are the quietest in energy (NG e^−0.21).
  - For the grains, weekday effects add little (CLIC −8 to +53).

**Caveats.**
- The ratios are relative to the average one-day return, and the weekday
  effects are estimated alongside them.
- No financial asset is in the Bloomberg sample, so the benchmark for
  financial assets is the literature and the metals.
- The EWMA control would also need the calendar effect in its update; this
  study uses NAGARCH, whose recursion standardizes each return by its own
  variance.

## Do other contract months predict a contract's volatility?

**The question.** In every model above, a tenor's volatility dynamics come
from its own past returns. Other contract months might add information:
- front-month shocks could predict deferred volatility;
- long-dated news could predict front volatility;
- the other months' average could be a cleaner volatility estimate than a
  single contract's, which carries delivery and roll noise.

**Method.** For each return, the program computes the log of the mean EWMA
variance of the other used columns, on the same date and through the
previous day. It does the same for the shorter columns and for the longer
columns separately. Each variable is centered over the observations where
it exists.

`--cross` fits the level model, with two harmonics and decay 0.94, four
ways:
- the column's own EWMA (φ);
- own EWMA + the other columns' (ψ);
- own EWMA + the shorter and longer columns' separately (ψ_s, ψ_l);
- the other columns' EWMA alone.

All eight commodities run in about 15 minutes in parallel.

The columns of the table:
- **corr** is the correlation of the own log EWMA with the others' log
  EWMA;
- **ΔCLIC** is the improvement of own + others over own only;
- **ψ** comes with its date-clustered standard error;
- **others only** is the CLIC loss of the others-only fit against own only,
  with its Vuong z.

| | corr | ΔCLIC (own + others) | ψ (se) | ψ_s (se) | ψ_l (se) | others only: CLIC loss (z) |
|---|---|---|---|---|---|---|
| CL | 0.91 | −2 | 0.03 (0.04) | 0.01 (0.01) | 0.00 (0.02) | 357 (−6.9) |
| HO | 0.90 | +3 | 0.10 (0.04) | 0.03 (0.02) | 0.01 (0.02) | 196 (−6.8) |
| NG | 0.53 | +4 | −0.07 (0.03) | −0.07 (0.02) | −0.01 (0.02) | 1,358 (−14.5) |
| HG | 0.96 | −4 | 0.02 (0.09) | −0.03 (0.02) | −0.02 (0.03) | 161 (−4.1) |
| C | 0.83 | 0 | −0.05 (0.04) | −0.02 (0.01) | 0.01 (0.02) | 860 (−11.8) |
| W | 0.83 | −2 | 0.04 (0.05) | 0.07 (0.02) | −0.01 (0.02) | 481 (−8.9) |
| S | 0.84 | −2 | 0.02 (0.04) | −0.02 (0.02) | 0.03 (0.02) | 504 (−8.8) |
| GC | 0.99 | +36 | 0.43 (0.06) | 0.03 (0.01) | 0.03 (0.01) | −10 (+0.7) |

**Findings.**
- **A contract's own recent volatility is enough.** For seven of eight
  commodities, the other months' EWMA adds at most 5 CLIC points. ψ is
  within about 2.3 standard errors of zero, and φ hardly moves.
- **The other months cannot replace a contract's own volatility.** The
  others-only fit loses 160–1,360 CLIC points (Vuong z −4 to −14.5).
  The loss is largest for NG, whose front and deferred volatility are least
  correlated (0.53). Contract months differ in their own volatility dynamics,
  even though their returns are highly correlated.
- **Gold is the exception, because of noise rather than information.** Its
  months are almost perfectly correlated (0.99). Own and others' EWMAs
  enter with similar weights (0.37 and 0.43), and the others-only fit is as
  good as own only (z 0.7). Averaging over months gives a less noisy
  estimate of one common volatility. It is not a lead from one month to
  another.
- **Directional effects are small, and they vary by commodity.**
  - Wheat's deferred months load on the shorter months' EWMA (ψ_s 0.07,
    z 3.8).
  - In NG, high front-month volatility *lowers* deferred variance once each
    contract's own EWMA is in the model (ψ_s −0.065, z −2.7). Front-month NG
    spikes, mostly in winter, are transient and specific to the front month.
  - The CLIC gains are 2–5 points, too small to matter.
- **What this implies for NAGARCH.** Given these EWMA results, a NAGARCH
  version with cross-month shocks would likely matter only for gold, where
  a common volatility factor would serve better than separate per-column
  GARCH factors.

## Do daily OHLC ranges predict close-to-close volatility better?

**Data.** `tools/futures_panel.py --ohlc DIR PATH` writes a companion file
aligned line by line with the daily panel. For each date and tenor it holds
the open, high, low and settlement of the panel's contract, taken from the
per-contract Bloomberg files (`PX_OPEN`, `PX_HIGH`, `PX_LOW`, `PX_LAST`).
- Every one of the 41,000–60,000 settlements per commodity matches the panel
  price.
- Tenors 1–4 have usable bars on nearly every day since the 1970s and 1980s.
- The 12th month often has degenerate bars, with no trades (O = H = L = C).

**Proxy.** For each same-contract return:

    q = ln(O/C_prev)² + intraday estimator

The intraday estimator is one of:
- Parkinson, ln(H/L)²/(4 ln 2);
- Garman–Klass, 0.5 ln(H/L)² − (2 ln 2 − 1) ln(C/O)²;
- Rogers–Satchell, u(u − c) + d(d − c), with u, d and c the logs of H, L and
  C relative to O.

H and L are widened to cover the open and the settlement. A day without a
usable bar (a missing field, or H = L) uses r² instead. The share of such
days is 0.2–6% for energy and the grains and about 21% for copper and gold,
mostly from the 12th month.

**Models.** The proxy's EWMA enters log variance like the close EWMA.
`--ohlc` fits the level model, with two harmonics, five ways:
- the close EWMA at decay 0.94;
- the close EWMA with estimated decay;
- the range EWMA at decay 0.94;
- the range EWMA with estimated decay;
- both, with estimated decays.

All eight commodities run in about 20 minutes per estimator in parallel.

**Choice of estimator.** Parkinson is the best range proxy for every
commodity. Garman–Klass is next, and Rogers–Satchell is worst. The two that
use the open and the settlement suffer from timing mismatches: in the
electronic era the open is the evening session's open, and H and L cover
hours after the settlement. Parkinson uses only H and L.

The table is for Parkinson, with estimated decays. The columns:
- **range vs close** is the CLIC improvement of the range EWMA alone over
  the close EWMA alone, with its Vuong z;
- **both vs best single** is the CLIC improvement of the combined model;
- the loadings and decays are those of the combined model.

| | range vs close (z) | both vs best single | φ_close (se) | φ_range (se) | λ_close | λ_range |
|---|---|---|---|---|---|---|
| CL | +567 (5.9) | +15 | 0.17 (0.07) | 0.64 (0.07) | 0.97 | 0.83 |
| HO | +295 (3.1) | +117 | 0.31 (0.05) | 0.52 (0.05) | 0.98 | 0.80 |
| S | +195 (2.9) | +60 | 0.23 (0.05) | 0.69 (0.04) | 1.00 | 0.89 |
| NG | +30 (0.4) | +141 | 0.43 (0.05) | 0.41 (0.06) | 0.95 | 0.83 |
| HG | +8 (0.1) | +231 | 0.46 (0.05) | 0.41 (0.05) | 0.98 | 0.83 |
| C | +6 (0.1) | +185 | 0.31 (0.05) | 0.55 (0.05) | 0.82 | 0.96 |
| W | −28 (−0.3) | +248 | 0.47 (0.05) | 0.44 (0.05) | 0.99 | 0.83 |
| GC | −161 (−1.3) | +191 | 0.52 (0.04) | 0.30 (0.04) | 0.96 | 0.84 |

**Findings.**
- **Ranges add information everywhere.** For every commodity the combined
  model beats either EWMA alone, by 15–248 CLIC points. Both loadings are
  significant: the range loading has z 7–17, and the close loading z 2.4–12.
- **Ranges alone beat closes alone only for CL, HO and soybeans** (z
  2.9–5.9). For CL, the range EWMA alone captures nearly everything: the
  combined model gains only 15 more points. For NG, copper, corn and wheat
  the two single proxies are about equal. For gold the close EWMA is better
  (z −1.3). Gold's mean range proxy is 1.3–1.6 times its mean r², so its H
  and L cover more than the settlement-to-settlement window, or contain bad
  prints.
- **The two proxies work at different horizons.** The range EWMA decays
  fast (λ 0.80–0.89 in the combined model) and the close EWMA slowly
  (0.95–1.00). Recent ranges measure short-run volatility, and closes
  measure the slow component. This is the structure of the HEAVY model
  (Shephard and Sheppard 2010), which drives short-run volatility with
  realized measures and long-run volatility with returns. Corn reverses the
  pattern (λ 0.82 close, 0.96 range).
- **Caveats.**
  - The proxies enter a fixed-decay recursion in log variance with no GARCH
    component. NAGARCH-range, the parametric counterpart, is next.
  - The pre-electronic and electronic eras mix different session definitions
    of H and L; the sample is not split by era here.

## NAGARCH-range: the range inside the GARCH factor

```
commodity_level_vol cl_daily.txt --seasonal 2 --ohlc cl_ohlc.txt --range-est 1 --range-garch
```

**The model.** This is the panel version of the ETF model in
[GARCH_OHLC](GARCH_OHLC.md). The unit-mean factor of each tenor becomes

    g' = (1 − p) + β g + α g (e − θ)² + γ g x,   x = q/(ρ h),

with the following pieces:
- q is the return's own range proxy (squared overnight return +
  Parkinson);
- ρ = mean q / mean r², so x, like e², has mean about 1;
- p = α(1 + θ²) + γ + β is the persistence;
- γ = s_r p, where s_r is the logistic of one new parameter (`lgt_grng`).

Four level models (with two harmonics) are compared:
1. NAGARCH;
2. NAGARCH-range;
3. NAGARCH with the range EWMA (estimated decay) in log variance;
4. the close + range EWMA model of the previous section.

Each takes about 8 minutes per commodity.

**Results.** The first three columns are the CLIC loss against the best
model.

| | NAGARCH | NAGARCH-range | NAGARCH + range EWMA | close + range EWMA | γ, θ (NAGARCH-range) | Vuong z, NAGARCH-range vs NAGARCH |
|---|---|---|---|---|---|---|
| CL | 630 | 147 | **0** | 177 | 0.089, 3.72 | 4.74 |
| HO | 340 | 88 | 12 | **0** | 0.061, 1.19 | 2.98 |
| NG | 177 | **0** | 100 | 105 | 0.044, 0.53 | 3.26 |
| HG | 159 | 41 | 48 | **0** | 0.039, 1.35 | 2.58 |
| C | 350 | 196 | 60 | **0** | 0.047, −0.06 | 2.78 |
| W | 273 | 162 | 90 | **0** | 0.039, −0.56 | 2.09 |
| S | 358 | 107 | 60 | **0** | 0.064, 0.26 | 3.85 |
| GC | 126 | 126 | **0** | 18 | 0.000, −0.11 | 0 (coincide) |

**Findings.**
- **The range improves NAGARCH for every commodity except gold.** Putting
  the day's range in the recursion gains 118–483 CLIC points, with Vuong z
  2.1–4.7. γ is 0.04–0.09, and persistence stays at 0.99.
- **For gold, γ goes to 0** and NAGARCH-range is NAGARCH. Two features of
  gold's range proxy explain it:
  - 20% of its proxies fall back to r²;
  - its mean proxy is 1.28 times its mean r², with the scale changing by
    era.

  In the recursion, x enters on the variance scale, so a proxy that is
  biased by era misleads it. The log-variance range EWMA is centered, so the
  scale does not matter; it still helps gold (126 CLIC points over NAGARCH,
  z 2.66).
- **NAGARCH-range is best only for natural gas.** There it beats every
  alternative, by 100 CLIC points or more (z 2.07 against NAGARCH + range
  EWMA, 1.78 against the EWMA model).
- **For the others, a range EWMA in log variance does better than the range
  inside the GARCH recursion.**
  - In CL, it is best on top of NAGARCH (z 2.05 against NAGARCH-range).
  - In HO, copper and the grains, the close + range EWMA model is best,
    by 12–196 CLIC points. Those gaps are mostly not significant (z 0.2–2.6).

  The range EWMA has its own fast decay (λ 0.83–0.97), separate from the
  slow decay of the close returns. NAGARCH-range ties both to a single
  persistence, as GARCH does, and that costs it. This is the HEAVY result:
  realized measures need their own short memory.
- **θ inflates in energy when γ takes the shock** (CL 0.55 → 3.7, HO
  0.41 → 1.19), as it did for the ETFs. For the grains it stays near 0.

## Calendar seasonality under NAGARCH and NAGARCH-range

```
commodity_level_vol c_daily.txt --seasonal-scan
commodity_level_vol c_daily.txt --ohlc c_ohlc.txt --range-est 1 --seasonal-scan
```

In this model the seasonal enters log variance as an annual Fourier series,

    s(t) = Σ_{k≤H} (u_k cos 2πkt + w_k sin 2πkt).

The NAGARCH factor multiplies that seasonal variance and reverts to it, as in
spline-GARCH. The earlier sections fixed H = 2 as a control. Here H runs from
0 to 3 in three level models:
- with no volatility control;
- with NAGARCH;
- with NAGARCH-range (given `--ohlc`).

Each H is fitted from a cold start and from the H − 1 estimates, and the
better fit is kept. A run takes 4–8 minutes per commodity.

**Results.** In the table:
- **ΔCLIC** is H = 0 against the best H, i.e. what the seasonal is worth;
- **z** is the Vuong statistic of the best H against H = 0;
- **pk/tr** is the peak/trough ratio of the volatility multiplier
  exp(s/2) at mid-month for the best H;
- for gold, NAGARCH-range is NAGARCH (γ = 0, see above);
- a dash means H = 0 is best.

| | no control: ΔCLIC (H) | z | NAGARCH: ΔCLIC (H) | z | NAGARCH-range: ΔCLIC (H) | z | pk/tr (NAGARCH-range) | peak, trough |
|---|---|---|---|---|---|---|---|---|
| C | 2,159 (3) | 7.2 | 407 (2) | 4.7 | 280 (2) | 3.8 | 1.82 | Jul, Feb |
| S | 1,265 (3) | 5.7 | 270 (3) | 3.6 | 163 (3) | 2.7 | 1.53 | Jul, Jan–Apr |
| W | 572 (3) | 4.0 | 153 (1) | 2.9 | 110 (1) | 2.5 | 1.34 | Jun, Dec |
| NG | 655 (2) | 4.1 | 175 (2) | 2.9 | 163 (2) | 2.9 | 1.44 | Jan, Sep–Oct |
| CL | 117 (1) | 1.5 | 3 (1) | 0.1 | 1 (1) | 0.1 | 1.16 | Dec–Jan, Jul |
| HO | 96 (1) | 1.4 | — | | — | | | |
| GC | 28 (2) | 0.5 | 8 (1) | 0.3 | | | | |
| HG | — | | — | | — | | | |

Volatility multiplier by month under NAGARCH-range, at the best H:

| | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C | 0.79 | 0.78 | 0.81 | 0.92 | 1.12 | 1.32 | 1.41 | 1.31 | 1.13 | 0.98 | 0.88 | 0.83 |
| S | 0.89 | 0.90 | 0.90 | 0.90 | 1.00 | 1.22 | 1.37 | 1.23 | 1.01 | 0.91 | 0.90 | 0.90 |
| W | 0.88 | 0.93 | 1.00 | 1.08 | 1.14 | 1.16 | 1.14 | 1.08 | 1.00 | 0.93 | 0.88 | 0.86 |
| NG | 1.24 | 1.13 | 0.97 | 0.90 | 0.94 | 1.03 | 1.05 | 0.96 | 0.86 | 0.86 | 0.99 | 1.17 |

**Findings.**
- **Grains and natural gas keep their seasonal under GARCH.**
  - It is worth 110–407 CLIC points (z 2.5–4.7) under NAGARCH and
    NAGARCH-range.
  - The fitted amplitude hardly changes from the model without a control:
    corn 1.79 → 1.75 → 1.82, soybeans 1.60 → 1.56 → 1.53, NG 1.42 → 1.41 →
    1.44.
  - The reason is persistence. At 0.99–0.996, the factor's half-life is
    70–170 trading days, too slow to follow an annual cycle, so the
    deterministic seasonal still does the work.
- **The likelihood gain still falls by 75–85%.** For corn it goes from
  2,159 to 407, and for soybeans from 1,265 to 270.
  - Without a control, the seasonal is one of the few ways the model can
    move its variance at all. Under GARCH the conditional variance is close
    to the truth with or without the seasonal, so the seasonal only corrects
    the factor's lag.
  - The range factor reacts faster than the close factor and takes away a
    little more (corn 407 → 280).
  - With the seasonal, NAGARCH's α falls (corn 0.081 → 0.056) and β rises:
    without it, the factor had to react faster to catch the seasonal swings.
- **The shapes follow the weather.**
  - Corn and soybeans peak in July, during pollination and pod setting.
    Corn's volatility is then 1.8 times its February level.
  - Wheat peaks in June, before the winter-wheat harvest, and one harmonic
    is enough.
  - NG peaks in January, during the heating season. The second harmonic
    (z 6) adds a June–July cooling-season bump and makes September–October,
    the end of injection, the trough.
  - Soybeans need two or three harmonics for the sharp July peak.
  - These match the seasonal weekend effect above and the weekly fits in
    [COMMODITY_NFACTOR](COMMODITY_NFACTOR.md).
- **Energy (except NG) and the metals have no seasonal once volatility
  clusters.** CL's and HO's winter peak (1.15 without a control, z 1.4–1.5)
  is not significant even there. Under GARCH it is worth 0–3 CLIC points,
  and HO and copper choose H = 0.
- **H = 2, the setting of the earlier sections, is fine for the grains and
  NG.** It is within 22 CLIC points of the best H everywhere. For CL, HO and
  the metals it costs 13–30 points of penalty for no gain.
- **Caveats.**
  - The NAGARCH and NAGARCH-range fits for corn at H = 0 stopped without
    converging, even after a restart, so their ΔCLIC may be overstated
    somewhat.
  - CLIC differences larger than the Vuong z suggests are typical here: the
    Vuong statistic is date-clustered with Newey–West weights, and seasonal
    misfit is serially correlated within a year.

## Does the seasonal differ by delivery month?

```
commodity_level_vol c_daily.txt --ohlc c_ohlc.txt --range-est 1 --seasonal 2 --delivery 2
```

A contract's volatility comes from news about supply and demand for its own
delivery, and the same news matters differently to different deliveries.
- **Grains: old crop and new crop.** US summer weather sets the size of the
  new crop. December corn and November soybeans (new crop) carry the full
  shock. July contracts (old crop) are priced off stocks already harvested,
  and they expire before pollination ends.
- **Natural gas and heating oil: winter and summer.** In autumn, winter
  weather forecasts move the January and February contracts more than the
  July contract trading on the same day.

The calendar seasonal above is fitted to all tenors with one shape. The
front contract at a date is fixed by the roll schedule, so that shape mixes
calendar news, delivery month and maturity. Because the panel has five
tenors, each date shows contracts of several delivery months, and the two
can be separated.

**The model.** With T the contract's delivery time (the middle of its
delivery month), log variance gains torus Fourier terms in (t, T):

    Σ_{j≤J} [ (p_j + Σ_{h≤H} (pc_jh cos 2πht + ps_jh sin 2πht)) cos 2πjT
            + (q_j + Σ_{h≤H} (qc_jh cos 2πht + qs_jh sin 2πht)) sin 2πjT ]

- **p_j, q_j** shift the level by delivery month (for example, winter
  contracts more volatile all year).
- **The interactions** give each delivery month its own calendar seasonal.
- **J is limited by the delivery months.** With D listed delivery months,
  J ≤ (D − 1)/2 keeps the terms identified. For the grains, copper and gold
  (D = 5), J = 2 spans all delivery-month dummies.

**The comparison.** Three level models with H = 2 calendar harmonics are
fitted under NAGARCH-range:
1. the calendar seasonal alone;
2. plus J = 2 delivery-month level terms (4 parameters);
3. plus their interactions with the calendar harmonics (16 more).

Models 2 and 3 are fitted from a cold start and warm-started from the
previous model, and the better fit is kept. A run takes 10–35 minutes.

**Results.** ΔCLIC is the gain against model 1 (positive is better). z is
the date-clustered Vuong statistic against model 1.

| | listed months | + delivery level: ΔCLIC | z | + interactions: ΔCLIC | z |
|---|---|---|---|---|---|
| NG | all 12 | 58 | 5.3 | 84 | 4.6 |
| C | Mar May Jul Sep Dec | 1 | 0.3 | 60 | 2.2 |
| W | Mar May Jul Sep Dec | 8 | 1.5 | 38 | 1.5 |
| S | Jan Mar May Jul Nov | 9 | 1.4 | 20 | 1.0 |
| HO | all 12 | 0 | 0.0 | 9 | 0.7 |
| CL | all 12 | −1 | −0.7 | 7 | 0.6 |
| GC | Feb Apr Jun Aug Dec | 7 | 3.8 | −5 | −0.3 |
| HG | Mar May Jul Sep Dec | −2 | −0.7 | −25 | −2.3 |

NG volatility multiplier by delivery month under model 2:

| Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.03 | 1.04 | 1.02 | 0.96 | 0.89 | 0.87 | 0.92 | 1.01 | 1.09 | 1.11 | 1.07 | 1.03 |

Model 3 multiplier exp((s(t) + delivery terms)/2) by delivery month (rows)
and calendar month (columns). The centering is observation-weighted.
Blanks have fewer than 200 returns: a contract is not seen near or after
its own expiry.

Corn:

| | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec | pk/tr |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Mar | 0.79 | 0.71 | | | | 1.65 | 1.68 | 1.39 | 1.09 | 0.94 | 0.89 | 0.86 | 2.35 |
| May | 0.78 | 0.77 | 0.81 | 0.92 | | | | 1.45 | 1.25 | 1.05 | 0.90 | 0.82 | 1.88 |
| Jul | 0.79 | 0.79 | 0.83 | 0.92 | 1.06 | 1.20 | | 1.28 | 1.17 | 1.03 | 0.91 | 0.83 | 1.62 |
| Sep | | 0.69 | 0.93 | 0.90 | 0.97 | 1.31 | 1.46 | 0.86 | | | | | 2.13 |
| Dec | | | | 1.00 | 1.23 | 1.39 | 1.39 | 1.25 | 1.09 | 0.98 | 0.90 | | 1.55 |
| one seasonal | 0.80 | 0.78 | 0.81 | 0.92 | 1.12 | 1.33 | 1.41 | 1.32 | 1.13 | 0.98 | 0.89 | 0.84 | 1.81 |

Natural gas:

| | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec | pk/tr |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Jan | | | | | | 0.91 | | | 0.73 | 0.80 | 1.07 | 1.44 | 1.96 |
| Feb | 1.55 | 1.37 | | | | | 0.93 | | | 0.78 | 0.99 | 1.34 | 1.98 |
| Mar | 1.37 | 1.33 | | | | | | 0.83 | | | 0.92 | 1.18 | 1.65 |
| Apr | 1.16 | 1.17 | 1.09 | | | | | | 0.67 | | | 1.03 | 1.74 |
| May | 1.04 | 1.02 | 0.98 | 0.99 | | | | | | 0.59 | | | 1.78 |
| Jun | | 0.98 | 0.89 | 0.90 | 1.01 | | | | | | 0.66 | | 1.52 |
| Jul | | | 0.89 | 0.86 | 0.96 | 1.09 | | | | | | 0.88 | 1.27 |
| Aug | 1.04 | 1.04 | | 0.89 | 0.94 | 1.08 | 1.15 | | | | | | 1.30 |
| Sep | | 1.02 | | | 0.97 | 1.05 | 1.14 | 1.18 | | | | | 1.21 |
| Oct | | | 0.97 | | | 1.01 | 1.04 | 1.09 | 1.14 | | | | 1.18 |
| Nov | | | | 0.91 | | | 0.94 | 0.91 | 0.96 | 1.09 | | | 1.20 |
| Dec | | | | | 0.88 | | | 0.81 | 0.79 | 0.91 | 1.18 | | 1.50 |
| one seasonal | 1.24 | 1.13 | 0.97 | 0.90 | 0.94 | 1.03 | 1.05 | 0.96 | 0.86 | 0.86 | 0.99 | 1.17 | 1.44 |

(The NG cells come from tenors 1, 2, 3, 6 and 12 only, hence the gaps.)

**Findings.**
- **Natural gas: yes, strongly.**
  - Winter-delivery contracts (September–March) are 10–28% more volatile
    than May–July contracts all year (October 1.11 against June 0.87;
    z 5.3).
  - Their seasonal is also sharper. The February contract's volatility in
    January is twice its October level, while summer contracts swing
    1.2–1.3 times.
  - So the single seasonal (peak/trough 1.44) understates winter contracts
    (1.65–1.98) and overstates summer ones.
  - The interactions add 25 CLIC points over the level shift (z 1.7). That
    fit stopped unconverged, so the gain may be understated.
- **Corn: yes, as old and new crop predicts.**
  - The level shift is worth nothing. The interactions are worth 60 CLIC
    points (z 2.2).
  - In June and July, the new-crop contracts are the volatile ones:
    December 1.39, and next year's March 1.65–1.68.
  - The old-crop July contract reaches only 1.20 in June. Its peak/trough is
    1.62, against 2.35 for March, and its winter level is the same as the
    others'.
  - The raw volatilities agree. In June, July corn (old crop, a few weeks
    from expiry) moves 22% a year and December corn 30%, despite the
    Samuelson effect favoring July.
- **Wheat and soybeans: the same direction, not significant.**
  - In soybeans, the new-crop contracts (November, January, March) peak at
    1.28–1.49 in July. The old-crop July contract peaks at 1.22.
  - In wheat, each contract peaks one to two months before its delivery
    (July contracts in May, September in July).
  - They gain 20–38 CLIC points with z 1.0–1.5.
- **Crude oil, heating oil and the metals: no.**
  - CL and HO gain 7–9 CLIC points (z 0.6–0.7), within the penalty's noise.
  - Copper loses 25 points.
  - Gold has a small delivery-level difference (7 points, z 3.8, at most 3%
    in volatility) and no seasonal.
  - This matches the calendar scan, where these markets had no seasonal
    under GARCH.
- **Caveats.**
  - The delivery terms are partly confounded with maturity. For contracts
    less than a year out, (t, T) fix τ up to whole years, so a maturity
    effect not captured by s e^{−κτ} can leak into the interactions. Only
    contracts a year or more apart (tenors 6 and 12) separate the two.
    This could make the CL and HO patterns look like seasonals, though
    there they are not significant anyway.
  - The level shifts are not exposed to this confounding.
  - Each cell's multiplier comes from the contracts observed in it. The
    tables blank cells with fewer than 200 returns, but cells with a few
    hundred (corn's March contract in June) rest on far tenors.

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
  - NAGARCH-range with a vanishing range share matches NAGARCH (2e-15).
    Without OHLC (x = e²), symmetric NAGARCH-range matches GARCH with the
    range share moved to the news term (4e-15);
  - the Vuong statistic is antisymmetric, and zero against itself. It is
    also zero for two models that coincide, such as a nested model at its
    boundary.
- **Other months.** With two columns, column 1's other-month EWMA equals
  column 2's own EWMA up to centering (spread 0). The shorter and longer
  terms vanish where they are undefined.
- **Range proxy.** Without usable bars, the range EWMA equals the close EWMA
  (error 9e-16). With synthetic bars, a Garman–Klass proxy (overnight plus
  intraday) matches a hand computation exactly.
- **Calendar codes.** On real 2001 business dates with a Friday holiday,
  the code of every return is exact, including weekends and the 4-day
  holiday weekend.
- **Delivery-month seasonal recovery.** From 6,000 simulated dates × 3
  contracts of four quarterly delivery months, it recovers the calendar
  harmonic, the delivery harmonic and its four interactions with the
  calendar harmonic, all within 1.5 date-clustered standard errors, and it
  checks the parameter names and count.
- **Calendar recovery.** Weekday effects, the weekend effect and its annual
  harmonic, from 8,000 simulated dates × 3 tenors: all within 1.2
  date-clustered standard errors.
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
- K. R. French and R. Roll (1986), Stock return variances: the arrival of
  information and the reaction of traders.
- R. Roll (1984), Orange juice and weather.
- C. Varin and P. Vidoni (2005), A note on composite likelihood inference
  and model selection.

See [BIBLIOGRAPHY](BIBLIOGRAPHY.md).

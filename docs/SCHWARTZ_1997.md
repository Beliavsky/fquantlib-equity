# Schwartz (1997) commodity models by Kalman filter

The three models of E. S. Schwartz (1997), "The stochastic behavior of
commodity prices: implications for valuation and hedging", *Journal of
Finance* 52(3), 923–973, estimated from panels of futures prices. An optional
deterministic seasonal in the delivery month follows Sørensen (2002).

| piece | what it does |
|---|---|
| `tools/futures_panel.py` | builds a weekly or daily panel (time to last trade, delivery month, price per tenor; optional short rate) from a file of prices by tenor |
| `qf_kalman` | Kalman filter with diagonal measurement noise, processing observations one at a time (no matrix inverse; NaN = missing) |
| `qf_schwartz97` | the three models: futures prices, exact transitions, filter, maximum-likelihood fit, standard errors, Vasicek fit for model 3 |
| `schwartz97_fit` | fits model 1, 2 or 3 to a panel |
| `test/test_schwartz97.f90` | checks below |

## Models

X = ln S. Under the historical measure P:

| model | state | dynamics |
|---|---|---|
| 1 | X | dX = κ(α − X)dt + σ dz |
| 2 | X, δ | dS/S = (μ − δ)dt + σ1 dz1,  dδ = κ(α − δ)dt + σ2 dz2,  dz1 dz2 = ρ dt |
| 3 | X, δ, and an observed short rate r | model 2, plus under Q dr = a(m* − r)dt + σ3 dz3, with correlations ρ13 (S, r) and ρ23 (δ, r) |

- **Pricing measure.** Under Q, α becomes α* = α − λ/κ (model 1) or
  α^ = α − λ/κ (models 2 and 3), and μ becomes r.
- **Futures prices.** F(T) = E^Q[S_T]. Model 1 is Schwartz's eq. (9). For
  models 2 and 3, with B_k(T) = (1 − e^{−kT})/k, J_k = ∫B_k and
  I_kl = ∫B_k B_l:

      ln F = X − δ B_κ + (m* − α^)T + (r − m*)B_a + α^ B_κ
             + ½[σ2² I_κκ + σ3² I_aa + 2ρ13 σ1σ3 J_a − 2ρ σ1σ2 J_κ − 2ρ23 σ2σ3 I_κa].

  Model 2 is the case σ3 = 0 and r = m* = a constant rate, and reproduces
  Schwartz's A(T) (eq. 20). The integrals switch to power series when kT is
  small, so κ → 0 is stable.
- **Seasonality.** ln F gains s(t_del) = Σ_k c_k cos 2πk t_del + d_k sin 2πk t_del,
  where t_del is the middle of the delivery month in years
  (`--harmonics K`, K ≤ 3). X is then the deseasonalized log spot.
- **State space.**
  - Transition: the exact Gaussian transition over the actual gap between dates (the P dynamics of (X, δ) do not involve r).
  - Measurement: ln F per contract plus independent N(0, me_i²) noise, one me per tenor, as in Schwartz.
  - Model 3: the observed short rate enters the measurement intercept. a, m* (= m) and σ3 come from a separate exact-likelihood Vasicek fit to the rate. ρ13 and ρ23 are the correlations of the rate innovations with the filtered state innovations of a first pass; the model is then refitted with them held.
- **Estimation.**
  - The filter starts from a loose prior, and the first date's likelihood term is not counted.
  - BFGS with finite differences on the mean log-likelihood, from three starting points.
  - Standard errors: the sandwich of per-date scores (the prediction-error decomposition), and the inverse Hessian.
- **Floors.** κ ≥ 1e−4 and me ≥ 1e−5, imposed smoothly through
  floor + e^θ. With two latent factors, two tenors are often priced almost
  exactly and their me sit at the floor (Schwartz's tables show the same
  zeros). Their standard errors are then meaningless.

## Data

```
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\CL.csv c:\data\futures_panels\cl_weekly.txt --tenors 1,3,5,7,9,12,18 --fetch-irx c:\data\futures_panels\irx.csv
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\NG.csv c:\data\futures_panels\ng_weekly.txt --tenors 1,2,3,4,5,6,7,8,9,10,11,12 --rates c:\data\futures_panels\irx.csv
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\CL.csv c:\data\futures_panels\cl_schwartz.txt --tenors 1,3,5,7,9 --rates c:\data\futures_panels\irx.csv --start 1985-01-02 --end 1995-02-17
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\CL.csv c:\data\futures_panels\cl_s90.txt --tenors 1,5,9,13,17 --rates c:\data\futures_panels\irx.csv --start 1990-01-02 --end 1995-02-17
```

- **Source.** The input files are Bloomberg daily closes by nearby number
  (CL1..CL20), with each nearby's contract symbol. They are licensed and stay
  outside the repository, as do the panels built from them.
- **Sampling.** Weekly, one date per week: the last trading day from Monday
  to Wednesday.
- **Time to maturity.** Measured to each contract's last trading day under
  the exchange rule, on a weekday calendar. CL's rule is 3 business days
  before the 25th of the month before delivery; NG's is 3 business days
  before the delivery month.
- **Short rate.** Yahoo's ^IRX (13-week T-bill discount yield), converted to
  a continuously compounded rate.
- **Non-positive prices** become missing. The −$37 close of 20 April 2020 was
  a Monday, so the weekly panels never use it.

```
fpm run --profile release schwartz97_fit -- c:\data\futures_panels\cl_schwartz.txt 2
fpm run --profile release schwartz97_fit -- c:\data\futures_panels\cl_weekly.txt 3 --start 1990-01-01
fpm run --profile release schwartz97_fit -- c:\data\futures_panels\ng_weekly.txt 2 --harmonics 2 --states ng_states.csv
```

Options: `--start` and `--end` (dates), `--rate R` (model 2's constant rate;
the default is the panel's mean short rate), `--states FILE` (the filtered
X, δ and spot by date).

## Results

### CL on Schwartz's samples

Schwartz's estimates (his Tables IV, VI and IX) against these fits:

| sample, contracts | model | | κ | σ (σ1) | σ2 | ρ | μ | α | λ |
|---|---|---|---|---|---|---|---|---|---|
| 1/1985–2/1995, F1 F3 F5 F7 F9 | 1 | Schwartz | 0.301 | 0.334 | | | | 3.093 | −0.242 |
| | | here | 0.299 | 0.314 | | | | 2.829 | 0.043 |
| | 2 | Schwartz | 1.876 | 0.393 | 0.527 | 0.766 | 0.142 | 0.106 | 0.198 |
| | | here | 1.798 | 0.384 | 0.530 | 0.801 | 0.174 | 0.138 | 0.259 |
| 1/1990–2/1995, F1 F5 F9 F13 F17 | 1 | Schwartz | 0.428 | 0.257 | | | | 2.991 | 0.002 |
| | | here | 0.468 | 0.275 | | | | 2.892 | −0.009 |
| | 2 | Schwartz | 1.488 | 0.358 | 0.426 | 0.922 | 0.238 | 0.180 | 0.291 |
| | | here | 1.510 | 0.377 | 0.469 | 0.919 | 0.121 | 0.069 | 0.154 |
| | 3 | Schwartz | 1.314 | 0.344 | 0.372 | 0.915 | 0.315 | 0.249 | 0.353 |
| | | here | 1.393 | 0.369 | 0.432 | 0.915 | 0.118 | 0.064 | 0.142 |

- **What matches.** κ, the volatilities and ρ match closely.
- **What doesn't.** μ, α and λ have standard errors about as large as the
  estimates (here as in the paper), and depend on the rate. Schwartz used
  r = 0.06 for model 2 and a = 0.2, m* = 0.07, σ3 = 0.0081 for model 3; these
  fits use the sample's mean T-bill rate, and a Vasicek fit giving a = 0.36,
  m* = 0.038, σ3 = 0.0077.
- **Likelihood gains.**

  | sample | model 2 over model 1, Schwartz | here | model 3 over model 2, Schwartz | here |
  |---|---|---|---|---|
  | 1/1985–2/1995 | 2137 | 2285 | – | +5.5 |
  | 1/1990–2/1995 | 794 | 825 | −11 | −7.4 |

  The levels differ by constants and data details, so only the differences
  are compared.
- **Other differences.** The weekly dates and the first-contract treatment
  differ slightly: me for F1 is 1.6% here against Schwartz's 2.2%.
- **Run time:** 6–40 seconds per fit.

### CL 1990–2026, F1 F3 F5 F7 F9 F12 F18 (1,882 weeks)

| model | log-likelihood | κ | σ1 | σ2 | ρ | pricing RMSE F1 / F3 / F9 / F12 / F18 (%) |
|---|---|---|---|---|---|---|
| 1 | 25,658 | 0.0001 (floor) | 0.270 | | | 7.4 / 4.1 / 1.5 / 3.2 / 5.9 |
| 2 | 43,431 | 1.148 | 0.383 | 0.340 | 0.838 | 2.8 / 0.7 / 0.0 / 0.4 / 1.6 |
| 3 | 43,522 | 1.076 | 0.381 | 0.327 | 0.837 | 2.8 / 0.7 / 0.0 / 0.4 / 1.5 |

- **Model 1 finds no mean reversion over 36 years.** κ goes to its floor and
  the fit does not formally converge. The log spot then behaves as a random
  walk, and the single factor cannot fit the curve: pricing errors are
  3–7%.
- **Model 2's convenience yield** reverts with a half-life of about 7 months
  (κ 1.15). Pricing errors are under 0.7% from F3 to F12.
- **Model 3 adds 91 log-likelihood points with no more estimated parameters.**
  Rates moved from 0 to 6% over these years. The Vasicek fit gives a = 0.12,
  m* = 0.018, σ3 = 0.0074; the two-step ρ13 and ρ23 are 0.097 and 0.094. On
  Schwartz's 1990–1995 sample, with rates in a narrow range, model 3 did not
  help.
- **Run time:** about 2.5 minutes per fit.

### NG 1990–2026, the first 12 contracts (1,869 weeks), model 2

| seasonal harmonics | log-likelihood | κ | σ1 | σ2 | ρ | cos1 | sin1 | cos2 | sin2 |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 28,461 | 0.87 | 0.51 | 0.68 | 0.914 | | | | |
| 1 | 35,593 | 1.53 | 0.53 | 0.83 | 0.944 | 0.076 | 0.013 | | |
| 2 | ≥ 40,010 | 1.37 | 0.51 | 0.71 | 0.935 | 0.076 | 0.013 | 0.029 | 0.021 |

- **Seasonality matters a great deal.** One harmonic adds 7,131
  log-likelihood points for 2 parameters, and its amplitude puts winter
  delivery about 7.7% above the deseasonalized level, peaking in January. A
  second harmonic adds at least another 4,400 and sharpens the winter peak.
- **The K = 2 fit stopped short of convergence** at the iteration limit, so
  its log-likelihood is a lower bound. Its rerun, and the K = 3 fit, were
  stopped for low system memory.
- **Two harmonics are not enough.** Pricing errors are still 2–6% per
  contract, and monthly dummies do not fix that: see
  [COMMODITY_NFACTOR](COMMODITY_NFACTOR.md).
- **Run time:** 3.5–8 minutes per fit.

## Gibson and Schwartz (1990)

Model 2 is the model of R. Gibson and E. S. Schwartz, "Stochastic
convenience yield and the pricing of oil contingent claims", *Journal of
Finance* 45(3) (1990), 959–976.

**Their method.** They solved the pricing PDE numerically, by ADI; the
closed form came later (Jamshidian and Fein 1990, Bjerksund 1991, Schwartz
1997). Their steps:

- **Proxies:** the spot price is the nearest NYMEX contract, and the
  convenience yield comes from the spread between the first two contracts.
- **Process parameters:** fitted to weekly data from January 1984 to
  November 1988 by seemingly unrelated regression: κ 16.0747, α 0.1861,
  σ2 1.1211, ρ 0.32, σ1 0.3534.
- **Market price of risk:** λ was fitted to 2,180 futures prices, giving
  −1.796. Their Q drift of δ is κ(α − δ) − λσ2 (eq. 4). In this module's
  convention λ is −1.796 × 1.1211 = −2.0135, so α^ = α − λσ2/κ = 0.311.

**Table VI does not follow from those values.** Table VI gives the present
value B = e^{−rT}F of a barrel delivered in 1–10 years on three dates.

- **With the stated λ,** the closed form gives 21.98, 10.44 and 13.59 at
  one year, against their 26.12, 12.39 and 16.14. These are Hilliard and
  Reis's (1998) Table 3 values, from the same parameters (see
  [MILTERSEN_SCHWARTZ](MILTERSEN_SCHWARTZ.md)).
- **With α^ fitted instead,** α^ = 0.1274 reproduces all 30 entries within
  0.044, and within 0.02 on two of the three dates. The 3/21/86 column runs
  3–4 cents high throughout.
- **No reading of the stated λ gives α^ near 0.127.** We tried λσ2/κ with
  either sign, λ/κ, and σ2 read as a variance. So their numerical solution
  does not correspond to their stated λ. It implies a risk-neutral long-run
  convenience yield of 0.127 rather than 0.311: about 13 percent a year of
  value lost on long-dated oil, as their text says ("roughly 50 percent of
  its value within 5 years"), against 27 percent under the stated λ.
- **Table VII then follows exactly.** The hedge ratios are ∂B/∂S = B/S and
  ∂B/∂δ = −B(1 − e^{−κT})/κ, and they match within 0.005 and 0.008.

`test_schwartz97` checks both readings. Their weekly regressions and the
fit of λ to 1984–88 futures prices are not reproduced: our oil panels start
in 1990.

## Verification

`test/test_schwartz97.f90`:

| check | result |
|---|---|
| B, J, I against Simpson quadrature, k from 0.0004 to 4, T from 0.02 to 6 (both sides of the series switch) | 8e−11 relative |
| model 2 ln F against Schwartz's printed A(T), eq. (20) | 0 |
| model 3 with σ3 = 0 and r = m* against model 2 | 0 |
| model 1 and model 3 futures against E^Q[S_T] by Euler Monte Carlo (100,000 paths, 500 steps, all correlations nonzero) | z −0.64 and 1.51 |
| model 2 weekly transition mean and covariance against fine Euler (200,000 paths) | largest \|z\| 1.94 |
| sequential Kalman update against the matrix form (state, covariance, log-likelihood) | 6e−15 |
| Gibson and Schwartz (1990) Tables VI and VII (below), with α^ fitted to Table VI | B within 0.044; ∂B/∂S within 0.005; ∂B/∂δ within 0.008 |
| model 2 with one seasonal harmonic: recovery from 1,500 simulated weeks, 5 tenors, 14 parameters | converged; largest \|estimate − truth\|/se 1.84 |

## Not done

- Schwartz's applications: long-dated futures and hedging contracts beyond
  the observed maturities, and capital budgeting.
- Model 3's ρ13 and ρ23 are set in two steps, not estimated jointly.
- There is no Kalman smoother, so the states are filtered only.

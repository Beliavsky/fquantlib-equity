# VIX futures history

`qf_vix_futures_history` and the CLI `vix_futures_history` study the daily
history of Cboe VIX futures with no option data:

- how the volatility of a future falls with its time to expiry, and how many
  mean-reversion speeds that needs;
- how VVIX compares with the volatility futures then realize;
- daily Heston fits of the futures curve.

## Data

`vx_panel.csv` (repository root) is built by `tools/vx_panel.py` from Cboe's
per-contract files (`VX_YYYY-MM-DD.csv`, the date being final settlement):

```
python tools/vx_panel.py path/to/VX vx_panel.csv
```

- 40,086 rows, 2013-01-02 to 2025-08-13: 555 contracts, 151 monthly and 404
  weekly (from August 2015).
- `price` is Settle, or Close where Settle is 0 (Cboe's 2013 files). Rows
  with neither are dropped.
- `monthly` marks the standard contract, expiring 30 days before the third
  Friday of the next month (29–31 days around holidays).
- `days` is calendar days to expiry. The row dated on the expiry is the final
  settlement value.
- Open, high, low, close and volume are kept as given. They are 0 when there
  was no trade; Settle is then a Cboe mark.

Spot VIX and VVIX come from `spy_gspc_vix_indices.csv`.

## Usage

```
fpm run --profile release vix_futures_history -- vx_panel.csv spy_gspc_vix_indices.csv [sigma [series.csv [c [sigma_d]]]]
```

- `sigma` (default 0.6) is the Heston volatility of variance held fixed in
  the daily curve fits.
- `series.csv` receives one row per day of those fits (`-` for none).
- `c` (default 6.2) and `sigma_d` (default 1.5) are the floor and the
  volatility of log(VIX − c) held in the displaced curve fits on the same
  days (see [VIX_DISPLACED.md](VIX_DISPLACED.md)). Those fits are printed
  as the `displaced` rows.

## Methods

**Volatility by maturity.**
- Returns are daily log returns of each contract between consecutive trading
  days of the panel, grouped by days to expiry at the start of the return.
- Each bucket has a close-to-close variance, 252 mean(r²), with a standard
  error from the sample variance of r².
- It also has a Parkinson range variance, 252 mean((ln H/L)²)/(4 ln 2), from
  days with trades. The range covers the session only.

**Mean-reversion fits.**
- If ln VIX, or the forward variance, is driven by Ornstein–Uhlenbeck
  factors, the variance of d ln F(t, T) at time to expiry τ is:
  - one factor: A e^{−2k₁τ};
  - two factors (Bergomi's two-factor model): A e^{−2k₁τ} + B e^{−2k₂τ} +
    2ρ√(AB) e^{−(k₁+k₂)τ}.
- The fit is weighted least squares on the monthly bucket variances (weights
  1/se²).
- It searches a log-spaced grid of speeds from 0.05 to 200 a year. For each
  (k₁, k₂) it solves a linear least-squares problem for (A, B, C), kept only
  if A, B ≥ 0 and |ρ| ≤ 1.
- Buckets of 245 days and more are left out: the back months trade thinly,
  and their close-to-close variance is inflated by noise (their range
  variance keeps falling).

**VVIX against realized volatility.**
- For each monthly contract, take the first date 28–32 days before its expiry
  that has a VVIX value.
- The realized variance is Σ r² from that date to expiry, divided by the time
  in years.
- It is compared with (VVIX/100)² on the starting date. VVIX is the 30-day
  implied volatility of VIX, so both measure the volatility of the contract
  over the same window.

**Heston curve fits.**
- Each day, the monthly futures 5 to 280 days out (at least 4) and spot VIX
  are fitted with the Heston VIX future, for (v₀, κ, θ) with σ fixed.
- Spot VIX enters as 100√(a v₀ + b), the τ = 0 point.
- The method is Levenberg–Marquardt in log parameters, starting from the
  previous day's fit. Residuals are in VIX points.

## Results

**Volatility by maturity, monthly contracts, 2013–2025.**

| days to expiry | 1–4 | 4–8 | 8–15 | 15–22 | 22–29 | 29–36 | 36–50 | 50–64 | 64–85 | 85–106 | 106–127 | 127–155 | 155–183 | 183–245 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| close to close | 0.86 | 1.01 | 1.01 | 0.77 | 0.74 | 0.65 | 0.72 | 0.51 | 0.52 | 0.44 | 0.35 | 0.35 | 0.32 | 0.28 |
| range | 0.73 | 0.95 | 0.93 | 0.78 | 0.75 | 0.65 | 0.67 | 0.52 | 0.51 | 0.45 | 0.37 | 0.38 | 0.33 | 0.28 |

- Volatility falls by a factor of about 3.5 from the last weeks to seven
  months: the Samuelson effect.
- The two estimators agree, except in the last days before expiry. There the
  range (session only) is lower: VIX futures trade nearly around the clock,
  and the settle-to-settle return includes the overnight move.

- Adding the weekly contracts (all within 50 days of expiry) changes the
  bucket vols by up to about 10%.
- Beyond two weeks, the 2020–2025 vols are above the 2013–2019 ones at every
  maturity, mostly by 10–20%. Inside two weeks the two periods are within
  sampling error of each other.

**Mean-reversion fits (14 monthly buckets, 1–245 days).**

| period | factors | k₁ | k₂ | half-lives (days) | short vols | ρ | χ² |
|---|---|---|---|---|---|---|---|
| 2013–2025 | 1 | 1.88 | | 134 | 0.74 | | 99.3 |
| 2013–2025 | 2 | 2.32 | 2.40 | 109, 106 | 29.0, 29.6 | −1.00 | 23.1 |
| 2013–2019 | 1 | 1.88 | | 134 | 0.67 | | 71.0 |
| 2013–2019 | 2 | 0.91 | 12.6 | 278, 20 | 0.44, 0.61 | +0.70 | 19.2 |
| 2020–2025 | 1 | 1.82 | | 139 | 0.80 | | 47.6 |
| 2020–2025 | 2 | 1.33 | 1.38 | 190, 183 | 35.5, 36.1 | −1.00 | 22.3 |

- **One factor** gives a stable speed, k ≈ 1.85 a year (half-life about 135
  days), in both periods. It does not fit well (χ² of 48–99 on 12 degrees of
  freedom): it misses the extra volatility inside two months.
- **Two factors are not identified from futures alone.** In 2013–2019 the fit
  is Bergomi-like: a slow factor (half-life 9 months) and a fast one (20 days)
  with correlation 0.7. On the full sample and on 2020–2025 the fit
  degenerates: two nearly equal speeds with huge, perfectly anticorrelated
  loadings, which together make a τe^{−kτ} shape. It is chasing the hump at
  the short end (the 1–4 day vol is below the 4–15 day vol), which no
  positive combination of decaying exponentials can make.
- The hump is itself suspect: in the last four days the contract is pinned to
  the coming settlement (a special opening quotation of VIX), and few
  contracts sit there. For pricing, one factor with k ≈ 1.9, or the 2013–2019
  two-factor fit, are the usable outputs; the fast speed should come from
  options (the VIX smile term structure) rather than from futures.

**VVIX against realized volatility (147 monthly contracts, 30 days to
expiry).**

| realized vol (RMS) | VVIX (RMS) | ratio | months realized > VVIX |
|---|---|---|---|
| 0.87 | 1.00 | 0.87 | 26 of 147 (18%) |

- Over the last 30 days of a monthly contract, VVIX overstates the realized
  volatility of that contract by about 13% in volatility, 24% in variance:
  a volatility-of-volatility risk premium, like the VIX premium on the SPX.
- Realized beat VVIX in 18% of months, the large VIX spikes. The premium is
  earned in many quiet months and lost in a few violent ones.
- The comparison is not exact. VVIX measures the volatility of a 30-day VIX
  forward, which for a 30-day contract is nearly the same thing; VVIX comes
  from options on that future, so it also prices the jumps.

**Heston curve fits (σ = 0.6, 2,982 days).**

| | 10% | 25% | median | 75% | 90% |
|---|---|---|---|---|---|
| κ | 1.69 | 2.57 | 3.91 | 6.31 | 11.08 |
| 100√θ | 19.3 | 20.4 | 22.4 | 25.9 | 29.1 |
| 100√v₀ | 10.1 | 11.6 | 14.0 | 18.2 | 24.2 |
| RMSE (points) | 0.10 | 0.13 | 0.19 | 0.25 | 0.47 |

- A three-parameter Heston curve fits the futures and spot VIX to about 0.2
  points on a typical day.
- κ is poorly determined day to day: the middle 80% of days run from 1.7 to
  11. Futures prices alone can trade κ against θ.

## Verification

`test/test_vix_futures_history.f90` checks the following:

- **Buckets.** Exact variances, standard errors, Parkinson variances and
  counts on small known inputs, with days on the bucket edges.
- **Mean-reversion fits.** Exact two-factor variances with speeds on the
  search grid give back the speeds, loadings and correlation. A one-factor
  fit to the same data does worse. One-factor data is fitted exactly.
- **Heston curve.** Futures and spot VIX generated by Heston (v₀ = 0.02,
  κ = 4, θ = 0.05, σ = 0.6) give back the parameters to 1e−4 relative, from
  the default start and from a distant one.

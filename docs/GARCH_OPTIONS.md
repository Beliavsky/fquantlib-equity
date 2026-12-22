# GARCH SPX and VIX options under the pricing measure

`qf_garch_options` prices SPX options, VIX futures and VIX options with one
daily GARCH model specified under Q. The step is dt = 1/252, one trading day,
and maturities round to whole days.

    ln(S_t/S_{t-1}) = (r - q) dt - kappa(sqrt h_t) + sqrt(h_t) z_t
    NAGARCH:       h_{t+1} = omega + beta h_t + alpha h_t (z_t - theta)^2
    Heston-Nandi:  h_{t+1} = omega + beta h_t + alpha (z_t - gamma sqrt h_t)^2
    Realized GARCH (log-linear, Hansen-Huang-Shek; Tong-Huang under Q):
        log h_{t+1} = omega + beta log h_t + tau1 z_t + tau2 (z_t^2 - 1) + eta u_t

- **Realized GARCH.** Kind `garch_rg`; u is a second standard normal shock,
  independent of z, and eta = gamma sigma of the historical model (see
  [REALIZED_GARCH.md](REALIZED_GARCH.md)). The fields are reused: `omega`
  holds the log-scale intercept, `alpha` holds tau2, `asym` holds tau1, and
  `eta` is new (zero for the other kinds). The model is still Markov in h:
  each backward step of the VIX table first averages over u on a 161-node
  grid (±8 sd), then over z. The paths draw u as a second counter-based
  normal. Requires |beta| < 1, tau2 < 0.4 and eta ≥ 0.

- **Shocks.** z is standard normal, or standardized NIG with shape (a, b),
  which allows skew. kappa is its cumulant generating function, so S/F is a
  martingale. A Student t has no moment generating function, so it cannot be
  used.
- **State and asymmetry.** h1, the first day's variance in daily units, is the
  state. `asym` (theta or gamma) is the risk-neutral asymmetry: the
  historical one plus the price of risk under the Duan or Heston–Nandi
  measure change.
- **VIX.** VIX² = 1e4 (2/τ) Σ_{k=1}^{21} E[kappa(sqrt h_{t+k})], the
  log-contract definition. It reduces to Σ E[h]/τ for normal z. The model is
  Markov in h, so VIX is a function of the next day's variance. That function
  is tabulated once per parameter set by backward recursion over a 4001-point
  quadrature of the shock density, on 241 log-spaced variances (2% to 400%
  annual volatility).
- **Prices.** SPX options: Monte Carlo of ln(S_T/F) with S_T/F as control
  variate, so put–call parity is exact. VIX futures and options: the same
  paths give h after the last day, and VIX_T = VIX(h). Random numbers are
  counter-based with a fixed seed, so prices are smooth in the parameters.
- **Semi-closed form.** For normal Heston–Nandi, `garch_hn_price_strip`
  prices by the Lewis formula from E[(S_T/F)^φ] = exp(A + B h1), using the
  daily backward recursion for A and B given in the module header.

| routine | purpose |
|---|---|
| `garch_q_price_strip` | SPX option strip (Monte Carlo) |
| `garch_hn_price_strip` | normal Heston–Nandi strip (semi-closed form) |
| `garch_q_vix_table`, `garch_q_vix` | VIX as a function of next-day variance |
| `garch_q_vix_future`, `garch_q_vix_option_strip` | VIX futures and options |
| `garch_q_log_contract` | martingale and log-contract diagnostics |

## Joint SPX + VIX fit

`fit_garch_spx_vix` in `qf_vix_joint` fits the eight values (h1, ω, α, β,
asym, nig_alpha, nig_beta, eta). NAGARCH, Heston–Nandi or Realized GARCH is
chosen by `start%kind`; eta must be held at 0 except for Realized GARCH.

- **Held parameters.** A parameter with lower = upper is held. Hold
  nig_alpha = nig_beta = 0 for normal shocks.
- **Log scale.** Positive parameters move on a log scale.

The CLI modes are `nagarch` and `hn`, with seven values per start, lower and
upper line, and `rg`, with eight (h1 omega tau2 beta tau1 nig_alpha nig_beta
eta):

```sh
fpm run --profile release vix_joint_fit -- nagarch 8192 < quotes.txt
```

Each evaluation rebuilds the VIX table, which takes a fraction of a second,
and simulates every SPX and VIX expiry.

### Fits to the 2026-12-18 quotes

The quotes of [CALIBRATION_2026_12_18.md](CALIBRATION_2026_12_18.md): 27 SPX
options on three expiries, 4 VIX parity forwards, 20 VIX options. Normal
shocks, 8,192 paths, weights 1 1 1. RMSEs are in index points (SPX) and VIX
points (futures and options).

| model | SPX-only fit: SPX | futures | VIX options | joint fit: SPX | futures | VIX options | joint status |
|---|---|---|---|---|---|---|---|
| NAGARCH | 7.46 | 1.69 | 0.97 | 9.9 | 0.20 | 0.10 | converged, 72 iterations |
| Heston–Nandi | 5.06 | 2.73 | 0.94 | 14.0 | 0.24 | 0.35 | 100-iteration limit |
| Realized GARCH, eta = 0 | 1.47 | 2.04 | 1.24 | 26.4 | 0.25 | 0.30 | converged, 37 iterations |
| Realized GARCH, eta free | 1.47 | 2.05 | 1.25 | 38.8 | 0.30 | 0.23 | converged at bounds, 85 iterations |

- **NAGARCH gives the best joint fit.** Joint parameters h1 1.1e-5, ω 8.0e-6,
  α 0.198, β 0.615, θ 0.88 (persistence 0.97).
- **Realized GARCH fits SPX alone best** (1.5 points; τ1 −0.29, τ2 0.15,
  β 0.962), but like every model here it prices VIX futures about 2 points
  too low.
- **Jointly, Realized GARCH gives up SPX.** With eta = 0, τ1 goes to 0.01, so
  the leverage effect disappears and the 1-month 6600 put is 2.5 against 12.1.
- **The variance shock does not help.** With eta free, both a cold start and
  a start at the eta = 0 solution (eta 0.2) end at the same corner: eta at
  its lower bound 0.01, τ2 at its upper bound 0.35, τ1 +0.22 and h1 1.5e-6
  (spot vol 1.9%), with 1-month ATM SPX prices half the market's. The
  weighted objective is lower there, because SPX residuals are divided by
  spot (7300) and VIX residuals by the futures (about 20), so SPX barely
  counts. Each eta-free fit takes about 45 minutes; the others 10–15.

```
fpm run --profile release vix_joint_fit -- nagarch 8192 < fixtures\vix_joint_20261218_nagarch.txt
fpm run --profile release vix_joint_fit -- hn 8192 < fixtures\vix_joint_20261218_hn.txt
fpm run --profile release vix_joint_fit -- rg 8192 < fixtures\vix_joint_20261218_rg.txt
fpm run --profile release vix_joint_fit -- rg 8192 < fixtures\vix_joint_20261218_rg_eta0.txt
```

To compare with the history-driven PDV fit on the same quote file, run mode
`pdv` with a `history` line (see [PDV.md](PDV.md)).

## Verification

`test/test_garch_options.f90`:

| check | result |
|---|---|
| normal Heston–Nandi, Monte Carlo against semi-closed form, T = ¼ and 1, 9 strikes, 40,000 paths | within 2.5 standard errors |
| VIX table against the closed form Σ E[h], normal Heston–Nandi and NAGARCH | 7e−16 relative |
| NIG and normal NAGARCH: E[S/F] = 1, 800,000 paths | within 1 standard error |
| 21-day log contract (−ln S/F, and pathwise Σ kappa) against VIX²τ/2e4 from the table | within 1 standard error (0.1% relative, pathwise) |
| VIX future at 0 against spot VIX; VIX call − put parity | 1e−12; 1e−10 |
| joint recovery of a normal NAGARCH (5 free parameters, NIG held) from its own prices, 4,096 paths: 2 SPX expiries × 5 strikes, 3 futures, 5 VIX calls | 38 iterations, RMSE 3e−13, parameters to 1.4e−10 relative |
| Realized GARCH VIX table (eta 0.2) against the closed form Σ E[h] | 3.4e−4 relative (linear interpolation of a non-affine E[h'] in h; tolerance 1e−3) |
| Realized GARCH: E[S/F] = 1; log contract against the table | within 1 standard error |
| joint recovery of a normal Realized GARCH (6 free parameters, eta included), same design | 69 iterations, RMSE 9e−15, parameters to 1e−11 relative |

The NIG check was also verified in SciPy: standardized mean and variance,
the quadrature cumulant against the closed form to 1e−16, and E(z − θ)² =
1 + θ².

With NIG shocks (a = 1.5, b = −0.4, θ = 1.2), the 3-month VIX smile slopes
upward, with Black vols from 0.85 at 80% of spot VIX to 1.18 at 150%.

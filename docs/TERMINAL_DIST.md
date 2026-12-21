# Static terminal distributions

`qf_terminal_dist` prices European options when the terminal price, or its
log, has a fixed distribution, and fits one expiry's quotes. It is a Fortran
version of
[Non-lognormal-option-pricing](https://github.com/vivek-v-rao/Non-lognormal-option-pricing),
with five additions:

- closed-form prices in place of quadrature;
- a skew parameter that applies to every family;
- right truncation for the log families, which allows a log Student t;
- `log_t_ged`, a log price with a Student t left tail and a GED right tail;
- calibration to market smiles.

## Families

| Code | Family | Variable | Shape | Mean finite when |
|---|---|---|---|---|
| `normal` | normal | price | — | always |
| `student_t` | Student t | price | ν | ν > 1 |
| `logistic` | logistic | price | — | always |
| `hyperbolic_secant` | hyperbolic secant | price | — | always |
| `ged` | generalized error | price | power p | p > 0 |
| `lognormal` | normal | log price | — | always |
| `log_logistic` | logistic | log price | — | scale · skew < 1, or truncated |
| `log_hyperbolic_secant` | hyperbolic secant | log price | — | scale · skew < 1, or truncated |
| `log_ged` | generalized error | log price | power p | p > 1, or any p > 0 if truncated |
| `log_student_t` | Student t | log price | ν | only if truncated |
| `log_t_ged` | Student t left, GED right | log price | ν, power p (`shape2`) | p > 1, or p = 1 and scale · skew < 1 |

**The model**
- **Price families.** X = loc + scale · Z and S = max(X, 0). Mass below zero
  sits at zero, as in the Python program.
- **Log families.** S = exp(loc + scale · Z).
- **The standard Z** follows scipy's conventions:
  - logistic: G(z) = 1/(1 + e^{−z});
  - hyperbolic secant: G(z) = (2/π) atan(e^z);
  - GED density: p/(2Γ(1/p)) e^{−|z|^p}.
- **Skew.** Each family can be skewed by Fernández–Steel two-piece scaling
  with γ > 0. The density is 2/(γ + 1/γ) · g(z/γ) for z ≥ 0 and
  2/(γ + 1/γ) · g(γz) for z < 0. γ = 1 is symmetric, and γ < 1 gives a longer
  left tail.
- **Right truncation** (log families only). Z can be conditioned on Z ≤ u,
  the field `upper`; the default `huge` means no truncation. The terminal
  price is then capped at exp(loc + scale · u), and every moment and option
  price is finite. This makes three more cases usable:
  - a log Student t, whose untruncated mean is infinite;
  - a log GED with power p ≤ 1;
  - a log-logistic or log hyperbolic secant with scale · skew ≥ 1.
- **Soft right tail (`log_t_ged`).** Instead of a hard cap, the log price
  has a Student t kernel left of the mode and a GED kernel right of it,
  joined continuously:
  - f(z) = k · g_t(γz)/g_t(0) for z < 0 and k · g_p(z/γ)/g_p(0) for z ≥ 0,
    with k normalizing.
  - The right tail of the log price decays as exp(−|z/γ|^p). Calls are
    finite for p > 1. With p = 1 they are finite if scale · γ < 1, and the
    price then has a power tail with index 1/(scale · γ).
  - As p → ∞ the right piece tends to a flat density ending at z = γ, so the
    model contains a hard cap as a limit.
  - Parameters: scale, ν, p and γ, the same count as the skewed truncated
    log t. γ sets the ratio of the left and right widths.

## Closed forms

The price families need the stop-loss transform H(z) = E[(Z − z)+]:

| Z | H(z) for z ≥ 0 (H(z) = H(−z) − z) |
|---|---|
| normal | φ(z) − z Q(z) |
| Student t | (ν + z²)/(ν − 1) · g(z) − z Q(z), with Q from the incomplete beta |
| logistic | log(1 + e^{−z}) |
| hyperbolic secant | (2/π) Ti2(e^{−z}), Ti2 the inverse tangent integral |
| GED | [Γ(2/p) Q(2/p, z^p) − z Γ(1/p) Q(1/p, z^p)] / (2Γ(1/p)), Q the incomplete gamma ratio |

The log families need the tilted tail T(s, k) = E[e^{sZ}; Z > k]:

| Z | T(s, k) |
|---|---|
| normal | e^{s²/2} Q(k − s) |
| logistic | πs/sin(πs) · I_x(1 − s, 1 + s), x = 1/(1 + e^k) |
| hyperbolic secant | sec(πs/2) · I_x((1 − s)/2, (1 + s)/2), x = 1/(1 + e^{2k}) |
| GED, Student t (s < 0) | adaptive Gauss–Kronrod |

**Prices**
- **Price-family call:** C = scale · H_γ((K − loc)/scale).
- **Log-family call:** C = e^{loc} T_γ(scale, k) − K Q_γ(k), with
  k = (log K − loc)/scale.
- **Puts** use the same formulas on −Z, which is two-piece with skew 1/γ. This
  avoids the loss of accuracy that parity would cause for far out-of-the-money
  puts.
- **The two-piece versions** follow from the symmetric ones in closed form:
  H_γ, T_γ and Q_γ split at zero into pieces of H, T and Q at rescaled
  arguments. The split allows a different kernel and weight on each side,
  which is how `log_t_ged` is priced: Student t pieces on the left, GED
  pieces on the right. Puts use −Z, whose pieces are swapped.
- **Where quadrature is used.** Only the log GED, and a log-logistic or log
  hyperbolic secant tilt at or below −1 (strong left skew), use quadrature.
- **Truncated prices.** The truncated log families use
  J(s, a, c) = E[e^{sZ}; a < Z ≤ c]. With F_u = P(Z ≤ u):
  - call: C = [e^{loc} J_γ(scale, k, u) − K (Q_γ(k) − Q_γ(u))] / F_u, and 0
    for k ≥ u;
  - put: P = [K (1 − Q_γ(k)) − e^{loc} J_γ(scale, −∞, k)] / F_u.
- **Computing J.**
  - J(s, −∞, c) = T(−s, −c), by the symmetry of Z.
  - On finite intervals, J is the difference of the closed-form T where both
    terms are finite. Otherwise, as for the Student t and GED, it uses
    adaptive Gauss–Kronrod on [a, c].

**Supporting functions**
- The incomplete beta is computed by Lentz's continued fraction.
- The incomplete gamma ratios come from `qf_gamma_probability`.
- Ti2 uses 20-point Gauss–Legendre on [0, min(x, 1/x)], with
  Ti2(x) = Ti2(1/x) + (π/2) log x for x > 1.

**Other routines**
- `td_with_mean` sets loc so that E[S] equals a given forward. For log
  families this is closed form; for price families it is a Brent solve of
  scale · H_γ(−loc/scale) = F.
- `td_from_moments` reproduces the Python program's matching of mean and
  standard deviation.
- `td_moments` gives the mean, standard deviation, skewness and excess
  kurtosis of S.
- `td_quantile`, `td_cdf` and `td_pdf` give quantiles, the distribution
  function and the density.

## Calibration (`td_fit`)

- **What is fitted.** loc holds the mean at the forward. The scale is always
  fitted; the shape (ν or p) and the skew γ are fitted or held, as chosen.
  With `truncate` (always for the log Student t), the truncation point u is
  fitted too. It starts where the price cap is e^{0.5} and e^{1.5} times the
  forward. For `log_t_ged` the right power p is fitted in place of the
  truncation point, from starts p = 1.5 and 4.
- **Objective.** Vega-weighted price errors, which approximate implied-vol
  errors.
- **Search.** Nelder–Mead in log coordinates, run from the three best of up to
  54 starting points. The starts cover three scales around the at-the-money
  vol, three shapes, three skews, and two truncation points.
- **Reported errors.** The RMSE of Black implied vols on the forward, and of
  prices.
- **Status codes:**
  - 0: fitted;
  - 2: some model vols could not be inverted;
  - 3: a parameter is at its bound. The bounds are γ in [e^{−5}, e^5],
    ν > 1, log GED p > 1, and GED p in [0.1, 20]; when truncated, ν in
    [0.2, 500], p in [0.1, 20] and u in [0.5, 10⁴]; for `log_t_ged`, ν in
    [0.2, 500] and p in (1, 50].

## CLIs

### Reproducing the Python experiment

`terminal_dist_smile [mean std [skew [kmin kmax kstep [nu ged_power]]]]`

- Defaults: mean 100, std 10, strikes 80 to 120, ν = 5, GED power 1.5.
- Prints a summary of the nine untruncated families and Black implied vols by
  strike.
- Its Student t summary matches the README of the Python repo: standard
  deviation 9.9915, skewness 0.038, excess kurtosis 4.99.
- **One difference:** the README gives the Student t mean as 100.000634,
  which means that run did not re-solve loc after truncating at zero. Here the
  mean is exactly 100.

### Fitting market quotes

`terminal_dist_fit [detail] < input`

- **Input.** A `families all` line (or a list of names), an optional
  `truncate 0|1` line, `slices n`, then for each expiry a
  `maturity rate forward nstrikes` line followed by `side strike price` rows.
- **What it fits.** Every family, symmetric and skewed. With `truncate 1`
  (the default) each log family is also fitted with right truncation;
  `log_student_t` is always truncated and `log_t_ged` never is.
- **Output.**
  - per fit: parameters (`power` is the right-tail p of `log_t_ged`), the
    truncation point u (`upper`), the largest
    terminal price over the forward (`cap`), the moments of the fitted S,
    RMSE in vol points, price RMSE and status;
  - per slice: the best symmetric and best skewed family;
  - with `detail`: the option-by-option vols of those two fits.
- **Building inputs.** `tools/yahoo_terminal_fit_input.py` builds the input
  from a Yahoo chain. It uses parity forwards and out-of-the-money options,
  with filters on trade time, volume, price and strike band.

## Results on 2026-12-18 quotes

The data are the Yahoo chains of [CALIBRATION_2026_12_18.md](CALIBRATION_2026_12_18.md):

```
python tools\yahoo_terminal_fit_input.py fixtures\yahoo_spx_20261218.csv 2026-12-18 fixtures\terminal_dist_spx_20261218.txt --expiries 2027-01-15,2027-02-19,2027-03-19 --root SPX --am --strike-range 0.7 1.12 --min-volume 5
python tools\yahoo_terminal_fit_input.py fixtures\yahoo_vix_20261218.csv 2026-12-18 fixtures\terminal_dist_vix_20261218.txt --expiries 2027-01-20,2027-02-17,2027-03-17,2027-04-21 --am
fpm run --profile release terminal_dist_fit < fixtures\terminal_dist_spx_20261218.txt
fpm run --profile release terminal_dist_fit < fixtures\terminal_dist_vix_20261218.txt
```

- **SPX:** AM-settled SPX root, 335 options, strikes 0.70F to 1.12F, 6m10s
  with the truncated fits (1m54s without them, `truncate 0`).
- **VIX:** 87 options, strikes 0.75F to 2.5F, 3m08s (31 s without).
- **`log_t_ged`** was added later and fitted in a separate run with
  `families log_t_ged log_student_t student_t`: 4m01s on SPX and 1m12s on
  VIX for those three families. `families all` now includes it.

### Implied-vol RMSE in vol points

| Family | SPX Jan | SPX Feb | SPX Mar | VIX Jan | VIX Feb | VIX Mar | VIX Apr |
|---|---|---|---|---|---|---|---|
| normal | 8.49 | 7.46 | 7.10 | 57.9 | 43.2 | 37.1 | 36.8 |
| lognormal | 8.22 | 8.48 | 8.48 | 40.3 | 27.0 | 23.3 | 20.1 |
| Student t | 8.36 | 2.86 | 2.37 | 12.5 | 8.43 | 8.75 | 6.14 |
| GED | 9.50 | 3.06 | 2.37 | 14.6 | 9.15 | 9.61 | 6.32 |
| truncated log GED | 8.10† | 0.47 | 0.42 | 7.66 | 4.91 | 5.19 | 2.97 |
| truncated log Student t | 0.42† | 0.41† | 0.40 | 7.74 | 5.23 | 5.47 | 3.48 |
| log t–GED (γ = 1) | 0.45 | 0.34 | 0.33 | 14.5* | 10.5* | 9.18* | 6.38* |
| skewed hyperbolic secant | 3.38 | 1.70 | 1.44* | 24.2* | 20.5* | 18.4* | 17.3* |
| skewed lognormal | 8.05* | 5.05* | 4.84* | 22.5* | 16.7* | 14.2* | 11.8* |
| skewed log hyperbolic secant | 4.32 | 2.46* | 2.28* | 9.18* | 6.77* | 5.35* | 3.47* |
| skewed log GED (untruncated, p ≥ 1) | 3.90* | 2.14* | 1.97* | 7.94* | 5.41* | 3.97* | 2.30* |
| skewed truncated log GED | 0.75† | 0.50 | 0.39 | 2.08* | 1.20 | 0.67 | 0.65 |
| skewed GED | 1.20 | 0.49 | 0.37 | 4.79 | 5.28* | 2.41 | 1.43 |
| skewed Student t | **0.33** | 0.21 | 0.25 | 1.20 | 0.52 | 0.24 | 0.59 |
| skewed log t–GED | 0.36 | **0.16*** | **0.195*** | 7.83* | 5.41* | 3.97* | 2.30* |
| **skewed truncated log Student t** | 0.36 | 0.18 | 0.20 | **0.94** | **0.40** | **0.21** | **0.56** |

\* At a bound (status 3): the skew, the untruncated log GED power at 1, the
truncation point, or for the log t–GED the right power p at 1 (and on VIX
also ν at 500 or γ at e^5).
† Some model vols could not be inverted (status 2), so the RMSE omits those
options. Typically these are calls struck above the price cap, which the
model prices at zero.

### Best fits

| Market | Expiry | Model | ν | γ | Cap / forward | Price RMSE |
|---|---|---|---|---|---|---|
| SPX | Jan | skewed Student t | 3.37 | 0.61 | — | 1.30 |
| SPX | Feb | skewed log t–GED, p = 1 | 2.69 | 0.61 | — | 1.58 |
| SPX | Mar | skewed log t–GED, p = 1 | 2.62 | 0.60 | — | 2.46 |
| VIX | Jan | skewed truncated log t | 3.42 | 1.81 | 29.6 | 0.016 |
| VIX | Feb | skewed truncated log t | 3.44 | 2.12 | 29.5 | 0.011 |
| VIX | Mar | skewed truncated log t | 3.59 | 2.88 | 25.7 | 0.007 |
| VIX | Apr | skewed truncated log t | 3.04 | 2.01 | 11.8 | 0.024 |

### Findings

- **Truncation is a skew mechanism on SPX.** A symmetric log Student t cut on
  the right has a heavy left tail and a bounded right tail. It fits SPX to
  0.40–0.42 vol points with two parameters plus the cap, against 2.4–8.5
  points for every symmetric untruncated family. The fitted caps are 1.07,
  1.10 and 1.12 times the forward. Adding the skew moves the cap out (1.13,
  1.22, and not binding in March) and fits February and March to 0.18 and
  0.20 points.
- **SPX does not need a hard cap.** The log t–GED, with a Student t left
  tail and a right tail decaying as exp(−|z/γ|^p), fits SPX as well as the
  truncated log t, and every model vol is invertible:
  - symmetric (γ = 1, three parameters): 0.45, 0.34 and 0.33 points, with
    p = 1.73, 2.19 and 2.44, against 0.42, 0.41 and 0.40 for the truncated
    log t;
  - skewed: 0.36, 0.16 and 0.195, against 0.36, 0.18 and 0.20.
  - The skewed fits put p at its bound 1 in February and March, an
    exponential tail in log price. That is a power tail in price, with index
    1/(scale · γ) ≈ 46 and 38, so very thin. ν ≈ 2.6–2.7 on the left, as for
    the truncated log t.
  - The data want a thin right tail, not one that ends: p never grows
    towards the hard-cap limit.
- **VIX needs the heavy log right tail.** The log t–GED fails on VIX
  (2.3–14.5 points, against 0.2–0.9 for the skewed truncated log t). With
  finite-mean right tails (p ≥ 1), it cannot match the VIX call wing, which
  the truncated log t fits with a power tail in log price (ν ≈ 3–3.6) cut
  far out, 12–30 times the forward. The fits degenerate: p goes to 1, and
  either ν goes to 500 or γ to its bound, which collapses the left piece
  into a floor.
- **Truncated log GED with p < 1.** It fits SPX to 0.4–0.5 points in February
  and March (p ≈ 0.55–0.59, caps 1.11–1.15). Without truncation, the power
  stops at its bound p = 1 and the fit is 2–9 points.
- **VIX.** The skewed truncated log Student t is best on every expiry and
  improves on the skewed Student t by 6–23%. Its ν is about 3.0–3.6 in logs,
  against ν ≈ 2 on the price, and its cap is 12–30 times the forward.
- **VIX log GED fits barely use the truncation.** Their best fits put the
  truncation point near its bound of 10⁴ standardized units, where it hardly
  binds. The truncation is still needed mathematically: with p < 1 the
  untruncated mean is infinite.
- **The shapes without skew or truncation are poor.** The symmetric price
  families produce a smirk, as the Python README says, but miss SPX by 2–9
  vol points.
- **On VIX, the skew often runs to its bound.** For the logistic, hyperbolic
  secant, normal and log families the best fit becomes a half-distribution
  with a floor near loc (13–16 VIX points). The data want a lower bound on
  VIX, which the Student t's power tail matches without it.
- **Log versus price families.** On VIX the log families beat the price
  families with the same tail (symmetric lognormal 20–40 points against
  normal 37–58), because the log gives them right skew.
- **The 1-month SPX symmetric Student t fit is suspect.** It stopped at
  ν = 14.7 with 8.4 points, against ν ≈ 2.3–2.5 and 2.4–2.9 points for the
  later expiries. That is probably a local minimum of the fit.

## Verification (`test/test_terminal_dist.f90`)

| Check | Result |
|---|---|
| Calls and puts, 24 cases × 10 prices, against scipy quadrature: all nine families symmetric (the Python repo's parametrization), all nine skewed, and six truncated log cases (log Student t, skewed log Student t, log GED p = 0.7, log hyperbolic secant with scale · skew = 1.26, log-logistic, lognormal) | 6e−12 (truncated cases 1e−13) |
| Ti2 against mpmath | 1.4e−15 |
| Scale and loc from mean and std against the Python repo's functions | 4e−13 relative, 4e−11 |
| Mean, and log-family std, of the matched distributions | 1.3e−11 |
| Mean held at the forward; put–call parity | 7e−14; 1e−13 |
| Distribution function at quantiles | 3e−15 |
| `log_t_ged` calls and puts, 5 cases × 10 prices (ν 0.8–4, p 1–8, γ 0.6–1.8), against scipy quadrature of the piecewise density; its mean | 1.1e−15, 9e−16 relative to the mean |
| Fit recovery: skewed Student t, log GED, hyperbolic secant, log-logistic; truncated skewed log Student t and log GED p = 0.8, with u fitted; skewed `log_t_ged` (ν 3, p 2.5) | vol RMSE 3e−9, parameters 1.8e−7 |

**One reference was corrected.** The Python repo's log GED scale is off by
5e−9 relative, because scipy's `gennorm.expect` runs at its default
tolerance. The test compares against a tight solve, 0.11582223957, instead.

# Jumps in the Schwartz–Smith factors (Dempster, Medova and Tang)

[Back to features](FEATURES.md)

Dempster, Medova and Tang, "Latent jump diffusion factor estimation for
commodity futures" (SSRN 2637567), add jumps to both factors of the
Schwartz and Smith (2000) two-factor model. They estimate the model on
daily oil and copper futures and find that both factors jump several times
a year.

`qf_ss_jump` implements the model, and `commodity_ss_jump` fits it to a
futures panel. As a heavy-tailed alternative without jumps, it also fits a
two-state regime in the diffusion volatility.

## Model

    ln S = x + p
    Q:  dx = −(φ + κx) dt + σ_x dW_x + J_x dN_x
        dp = μ* dt        + σ_p dW_p + J_p dN_p,     dW_x dW_p = ρ dt

- **Drifts under P:** dx = −(c + κx) dt and dp = η dt, where
  c = λ_x E[J_x] compensates the short-term jumps.
- **Jump arrivals:** N_x and N_p are independent Poisson processes with
  intensities λ_x and λ_p, the same under P and Q (no jump risk premium, as
  in the paper).
- **Long-term jump sizes:** J_p ~ N(m_p, h_p²).
- **Short-term jump sizes:** J_x is either normal, N(m_x, h_x²), or the
  paper's double exponential (Kou 2002). An up-jump has probability ψ, and
  both sides decay at rate α.
- **Futures prices** are affine: ln F(t, t + τ) = e^{−κτ}x + p + C(τ). C has
  closed-form diffusion terms. The jump terms are λ_x∫₀^τ (M_x(e^{−κu}) − 1) du
  and λ_p τ (M_p(1) − 1), with M the jump-size moment generating function.
- **Seasonal (optional):** a delivery-month term (`--seasonal`).
- **Regime model (`r`):** no jumps, but the P diffusion is scaled by s > 1
  in a second state of a two-state Markov chain. This is a statistical
  device; prices use σ.

## Estimation

The paper uses an importance-sampled state-space form. We use a
Gaussian-sum filter instead (Kim 1994; generalized pseudo-Bayes of order 1),
which needs no simulation:

- **Branches:** at each date the filter runs every jump branch (none, an x
  jump, a p jump, both) for every pair of regimes. Each interval has at most
  one jump per factor, with probability 1 − e^{−λΔ} (Ball and Torous 1983,
  as in the paper).
- **Double-exponential jumps** are represented by four Gaussians per side.
  Each covers an equal-probability bin and has the bin's exact mean and
  variance.
- **Collapse:** the branch posteriors are combined by moments into one
  Gaussian per regime. This is the only approximation.
- **Output:** the likelihood is smooth, so it is maximized by BFGS with
  sandwich standard errors. The filter also gives posterior jump
  probabilities for every date.

**Bound on the intensities.** λ_x and λ_p are capped by `--lambda-max`
(default 50 a year, one jump every five trading days on average; 0 removes
the cap). The reason is in the Results section below.

## Tests

`fpm test test_ss_jump` (about 2 minutes):

- **Jump term in the futures price:** for double-exponential jumps the
  quadrature matches the paper's closed form to 3e-16.
- **No jumps, one regime:** the filter's log-likelihood matches `qf_kalman`
  to 1e-6.
- **Against a particle filter:** for Gaussian x and p jumps,
  double-exponential x jumps, and volatility regimes, the Gaussian-sum
  log-likelihood is within 0.1–0.7 of the particle filter (standard
  deviation 0.24–0.73).
- **Recovery from 12 simulated years** (λ_x = 6, λ_p = 4):
  - The estimates are κ 1.50 (true 1.50), σ_x 0.297 (0.30), σ_p 0.199
    (0.20), λ_x 5.1 (6) and λ_p 3.8 (4).
  - Among jumps larger than 3 standard deviations, it finds 21 of 24 x jumps
    and 16 of 19 p jumps, with one false date.
  - BFGS reports `converged F` because its line search stops. The
    log-likelihood at the estimate is still above the one at the truth
    (49312.9 against 49309.0).

## Results: oil and copper, January 2000 to June 2012

The panel matches the paper's: daily F1, F4, F7, F10 and F13, built from
the unadjusted contract files by `tools\futures_panel.py --tenors
1,4,7,10,13 --daily`. It has 3,133 dates. The short-term jumps are double
exponential.

    commodity_ss_jump c:\data\futures_panels\cl_dmt.txt --start 2000-01-01 --end 2012-06-30 --xjump dexp

### The intensities are not identified

- **Without a cap**, the oil fits put **530–570 jumps a year** in each
  factor, about two a trading day. That breaks the model's own approximation
  of at most one jump per interval. The "jumps" then work as a daily mixture
  of two variances: a heavy-tailed innovation, not a rare event.
- **With the cap of 50**, both intensities sit on the bound for oil and for
  copper. The paper reports λ_x = 28 and λ_p = 11 for oil, and 12 and 11 for
  copper. With our filter the likelihood rises steadily with the intensity.
  The paper's lower values may come from its estimation method.
- **The regime model fits oil better than any jump model.** Unbounded, it
  reaches 56,261.3 with 15 parameters, against 56,259.4 for the unbounded
  model with both jumps (18 parameters) and 56,184.4 with the cap. Daily
  heavy tails in oil look more like volatility clustering than like rare
  jumps.

### Oil (cap 50)

| | g | x | p | xp | paper, xp |
|---|---|---|---|---|---|
| κ | 0.938 | 0.941 | 0.938 | 0.944 | 1.064 |
| σ_x | 0.273 | 0.183 | 0.272 | 0.182 | 0.177 |
| σ_p | 0.267 | 0.269 | 0.209 | 0.213 | 0.215 |
| ρ | 0.141 | 0.225 | 0.155 | 0.256 | 0.235 |
| ψ (up-jump probability) | | 0.491 | | 0.502 | 0.505 |
| α (x jump rate) | | 29.4 | | 28.4 | 29.0 |
| m_p | | | −0.0027 | −0.0028 | −0.0049 |
| h_p | | | 0.0225 | 0.0222 | 0.0376 |
| log-likelihood | 55,695 | 56,054 | 55,823 | 56,184 | |

- **What matches the paper:** the jump sizes and the diffusion parameters.
  x jumps have a 3.5 percent mean absolute size (1/α) and are symmetric.
  Adding jumps lowers σ_x from 0.27 to 0.18, as in the paper's Table 3
  (0.247 to 0.177).
- **Likelihood ratios:**

  | test | ours | paper |
  |---|---|---|
  | xp against x | 261 | 520 |
  | xp against p | 723 | 1,166 |
  | xp against g | 979 | 1,762 |

  All are far beyond the 1 percent points of 11.3 and 16.8, as in the paper.
- **Dates:** the largest posterior jump probabilities include three of the
  paper's named events: 2001-09-24 (x), 2000-03-08 (p) and 2008-10-10 (p).
  Long-term jumps cluster in October and November 2008.

### Copper (cap 50)

| | g | x | p | xp | paper, xp |
|---|---|---|---|---|---|
| κ | 0.337 | 0.453 | 0.338 | 0.439 | 0.345 |
| σ_x | 0.243 | 0.097 | 0.242 | 0.098 | 0.153 |
| σ_p | 0.325 | 0.319 | 0.240 | 0.218 | 0.208 |
| ρ | −0.288 | 0.142 | −0.417 | 0.142 | 0.142 |
| ψ | | 0.555 | | 0.555 | 0.642 |
| α | | 45.0 | | 44.5 | 21.1 |
| h_p | | | 0.029 | 0.030 | 0.049 |
| log-likelihood | 36,445 | 37,093 | 36,682 | 37,340 | |

- **The correlation:** as in the paper, it changes sign once jumps are
  added. It is −0.29 without jumps, against the paper's −0.64, and 0.142
  with both jumps, the paper's value exactly.
- **Likelihood ratios:**

  | test | ours | paper |
  |---|---|---|
  | xp against x | 494 | 430 |
  | xp against p | 1,315 | 576 |
  | xp against g | 1,790 | 1,184 |

- **The short-term jumps look like data problems.** Many dates with a high
  posterior x-jump probability show a large move in x offset by p, with
  little change in the front contract. The copper back months were
  illiquid, and before the move to monthly listings F10 and F13 are missing
  on many dates. The long-term jumps fall on real market days (2008-10-10,
  2008-10-29, 2006-05-23).

## Caveats

- These are fits on futures alone. Jumps are not priced in any option here,
  and Hilliard–Reis jumps (in [MILTERSEN_SCHWARTZ](MILTERSEN_SCHWARTZ.md))
  sit in the spot price, not in these factors.
- The fit with all six models and standard errors takes over 10 minutes on
  the oil panel. Use `--models` to split it, and `--no-se` for a quick look.
- The Gaussian-sum filter and the paper's importance-sampled form have
  different likelihoods, so log-likelihood levels are not comparable with
  the paper's. Our sample also has fewer dates (3,133 against 3,259).

## References

- M. A. H. Dempster, E. Medova and K. Tang, Latent jump diffusion factor
  estimation for commodity futures, SSRN 2637567.
- E. Schwartz and J. E. Smith (2000), Short-term variations and long-term
  dynamics in commodity prices, *Management Science* 46(7), 893–911.
- C.-J. Kim (1994), Dynamic linear models with Markov-switching, *Journal of
  Econometrics* 60, 1–22.
- C. A. Ball and W. N. Torous (1983), A simplified jump process for common
  stock returns, *Journal of Financial and Quantitative Analysis* 18(1),
  53–65.
- S. G. Kou (2002), A jump-diffusion model for option pricing, *Management
  Science* 48(8), 1086–1101.

# Seasonal stochastic volatility (Arismendi, Back, Prokopczuk, Paschke and Rudolf)

[Back to features](FEATURES.md)

Arismendi, Back, Prokopczuk, Paschke and Rudolf, "Seasonal stochastic
volatility: implications for the pricing of commodity options" (SSRN
1879109), add a seasonal long-run level to Heston's variance process for
futures prices. They estimate it by MCMC on natural gas and corn futures for
1997–2006. They find a significant seasonal in both: variance peaks in the
autumn for gas and in June for corn. The seasonal model lowers option
pricing errors.

`qf_ssv` implements the model's option prices and a likelihood for daily
futures returns, with realized variance as an optional measurement of the
variance. `commodity_ssv` fits the model with and without the seasonal
term, tests the seasonal term, and prints the implied-volatility term
structures and smiles of both fits. No option prices are used: the fits
are under P only.

## Model

    dF/F = μ(t) dt + √V dW_F
    dV   = κ(θ(t) − V) dt + σ √V dW_V,      dW_F dW_V = ρ dt
    θ(t) = θ exp(η sin 2π(t + ζ))

- **Time** t is in years, so θ(t) has a one-year period. It peaks at
  t = 0.25 − ζ and bottoms half a year later (mod 1).
- **Coordinates:** the code uses θ exp(a sin 2πt + b cos 2πt), with
  η = hypot(a, b) and ζ = atan2(b, a)/2π mod 1. This removes the
  ambiguity in (η, ζ) near η = 0.
- **Under Q** the futures drift is zero and the variance drift is
  κθ(t) − (κ + λ)V, with λ the variance risk premium.
- **Drift under P:** μ(t) = μ + m_s sin 2πt + m_c cos 2πt.

## Option prices

The log-futures characteristic function is exp(A + B V₀):

- **B** is Heston's closed form in the "little trap" form. It does not
  depend on θ(t).
- **A(τ)** = ∫₀^τ κ θ(T − s) B(s) ds. This is not available in closed form,
  so it is integrated by 8-point Gauss–Legendre on half-month panels.
- **Prices** come from Lewis's single integral. Puts come from put–call
  parity.

`ssv_option(p, side, f, k, disc, v0, t0, tau)` prices a European option at
calendar time t0 with expiry t0 + τ. `ssv_expected_variance` gives the
expected integrated variance, so implied volatilities can be compared with
the seasonal mean.

## Estimation

- **Euler model:** the paper discretizes the model with Δ = 1/252 and
  correlated normal shocks. We take the same model as exact.
- **Grid filter:** V is filtered on 200 points, uniform in √V over
  [0.02, 2.2]. Given the day's return, the variance transition is normal
  with mean v + κ(θ(t) − v)Δ + σρ(r − μΔ) and standard deviation
  σ√(vΔ(1 − ρ²)). Each grid cell gets its probability under that normal.
  This gives the likelihood of the discretized model without simulation.
- **Grid error:** on 3,024 simulated days, 100 points give a
  log-likelihood of 7314.39, 200 give 7314.06, 400 give 7313.94 and 800
  give 7313.91.
- **Realized variance (optional):** ln RV_t = ln(V_{t−1}Δ) + c + e, with
  e ~ N(0, s²). The bias c absorbs the overnight gap and microstructure
  effects.
- **Fit:** the likelihood is smooth in the parameters, so it is maximized
  by BFGS. Standard errors are sandwich estimates. One likelihood over 12
  years of daily data takes about 0.06–0.09 s.

`commodity_ssv` reads either a futures panel (`--panel`, with a second
nearby contract so returns are taken on one contract across rolls) or a
daily realized-variance file (`--rv`). It fits the model without the
seasonal (SV), then with it (SSV) from two starts, and in RV mode it then
refits both with the realized variance.

## Tests

`test_ssv`:

- **η = 0:** the quadrature characteristic function matches Heston's
  closed form to 9e-16, and option prices match `qf_heston` to 1.3e-9.
  Put–call parity holds to 4e-15.
- **Strong seasonal** (a = 0.6, b = −0.4, τ = 0.75): prices against 200,000
  antithetic Monte Carlo paths of 1,000 steps:

  | strike | formula | Monte Carlo | s.e. | constant θ |
  |---|---|---|---|---|
  | 85 | 22.4134 | 22.4116 | 0.079 | 20.7206 |
  | 100 | 15.0211 | 15.0199 | 0.070 | 12.9980 |
  | 120 | 8.7375 | 8.7511 | 0.058 | 6.8618 |

- **Recovery from returns** on 3,024 simulated days (truth κ 4, θ 0.12,
  σ 0.6, ρ 0.3, η 0.430, ζ 0.151): estimates κ 4.79 (s.e. 1.40),
  θ 0.117, σ 0.622, ρ 0.240, η 0.378 and ζ 0.152. Every estimate is within
  one standard error of the truth. **The likelihood-ratio statistic for
  the seasonal is only 7.2,** though, so from returns alone even this large
  seasonal is barely significant over 12 years.
- **Recovery with realized variance** on the same days: κ 4.95, σ 0.646,
  ρ 0.294, η 0.433, ζ 0.123, c −0.189 (truth −0.2) and s 0.405
  (truth 0.4). The realized variance sharpens η and ρ.

## Results

### The paper's sample, 1997–2006

The paper uses the 6th-nearby gas contract and the 3rd-nearby corn
contract. We built the same series from the individual contracts
(`ng_ssv.txt`, `c_ssv.txt`, outside the repo), with returns on one
contract across each roll. The paper's numbers are posterior means from
MCMC.

| | gas SV | paper | gas SSV | paper | corn SV | paper | corn SSV | paper |
|---|---|---|---|---|---|---|---|---|
| κ | 3.57 | 6.776 | 3.64 | 2.659 | 14.31 | 9.117 | 20.52 | 11.384 |
| θ | 0.1007 | 0.1296 | 0.0998 | 0.2988 | 0.0382 | 0.0459 | 0.0369 | 0.0532 |
| σ | 0.536 | 0.7925 | 0.536 | 0.6464 | 0.672 | 0.5589 | 0.708 | 0.5541 |
| ρ | 0.393 | 0.304 | 0.391 | 0.3886 | 0.345 | 0.1196 | 0.355 | 0.2189 |
| η | | | 0.129 | 0.268 | | | 0.444 | 0.5184 |
| ζ | | | 0.261 | 0.4863 | | | 0.826 | 0.816 |
| log-likelihood | 6473.12 | | 6473.39 | | 7620.90 | | 7633.11 | |

- **Corn matches the paper's seasonal.** η is 0.44 against 0.52, and the
  timing is almost the same: ζ 0.826 against 0.816, a peak on June 4. The
  long-run volatility runs from 0.154 in early December to 0.240 in
  early June. The likelihood-ratio statistic for η = 0 is 24.4 (2 df,
  1 percent critical value 9.21). The SSV fit stopped on a line search
  (`converged F`).
- **Gas does not.** We find no seasonal: the likelihood-ratio statistic is
  0.54, and the insignificant point estimate peaks on December 27 rather
  than the paper's late September or early October. The paper's θ of
  0.299 with SSV is also about three times the sample variance of the returns
  (0.3118² = 0.097). Possible causes are a different contract series or
  roll, and their prior. We did not resolve this.
- **Mean reversion:** our corn κ is higher than the paper's and our gas κ
  in the SV fit is lower. κ is poorly determined from returns (s.e. 2–4).

### Realized variance, 2010–2024

Daily realized variance from intraday front-month bars (`c:\data\kibot_rv`,
outside the repo), from 2010 to December 2024. The Kibot series has
little intraday coverage before 2010.

| | gas returns | gas with RV | corn returns | corn with RV |
|---|---|---|---|---|
| κ | 2.22 | 3.42 | 11.24 | 12.73 |
| θ | 0.202 | 0.213 | 0.0568 | 0.0528 |
| σ | 0.627 | 0.750 | 0.649 | 0.594 |
| ρ | 0.194 | 0.114 | −0.102 | −0.081 |
| η | 0.849 | 0.493 | 0.468 | 0.373 |
| ζ | 0.415 | 0.386 | 0.826 | 0.824 |
| peak | Nov 1 | Nov 12 | Jun 4 | Jun 5 |
| LR for η = 0 | 14.10 | 10.77 | 24.30 | 24.24 |
| RV noise s | | 0.467 | | 0.508 |

- **Corn:** the June peak is the same as in 1997–2006 and the paper, with
  and without realized variance. The mean realized variance by month peaks
  in June (0.114) and July (0.100), against 0.035 in December.
- **Gas:** the front month has a significant winter seasonal. The mean
  realized variance by month is highest in January (0.372) and February
  (0.333) and lowest in August (0.177). The single sine puts the peak of
  θ(t) in November, ahead of the realized peak, because κ = 2–3 makes
  V lag θ(t) by a few months. The SSV fit with realized variance stopped
  on a line search.
- **Realized variance tightens the fit:** with the seasonal, the standard
  error of σ falls from 0.076 to 0.050 for gas and from 0.142 to 0.042 for
  corn, and ρ for gas falls from 0.19 to 0.11. The noise in log realized variance
  is large (s ≈ 0.47–0.51), so returns still carry much of the information.
- **Sign of ρ:** positive for gas (inverse leverage, as in the paper) and
  near zero or slightly negative for corn in 2010–2024. The paper's corn
  ρ is 0.22.

### Option implications

With λ = 0 and V₀ = θ(1 January), the SSV fits give at-the-money implied
volatilities on 1 January that follow the season:

- **Corn,** 2025: 0.193 at one month, rising to 0.241 at eight months
  (August expiries span the June peak), against a flat 0.231–0.232 under SV.
- **Gas,** 2025: 0.537 at one month, falling to 0.465 at nine months,
  against a flat 0.47 under SV.

These are model outputs only. Without option prices we cannot test the
paper's finding that the seasonal lowers pricing errors.

## Caveats

- **P measure only.** λ is not identified without options, and the option
  tables use λ = 0.
- **The seasonal is weakly identified from returns:** in simulation an
  η of 0.43 gave a likelihood-ratio statistic of only 7.2 over 12 years.
  Realized variance helps.
- **Run time:** each `commodity_ssv` run takes several minutes, and the RV
  runs fit four models. `--no-se` skips the standard errors.
- **The likelihoods differ from the paper's.** The paper reports MCMC
  posterior means, and our likelihood is for the same discretized model
  but maximized, so point estimates can differ when the likelihood is
  flat (κ in particular).

## References

- L. Arismendi, J. Back, M. Prokopczuk, R. Paschke and M. Rudolf, Seasonal
  stochastic volatility: implications for the pricing of commodity options,
  SSRN 1879109.
- S. L. Heston (1993), A closed-form solution for options with stochastic
  volatility with applications to bond and currency options, *Review of
  Financial Studies* 6(2), 327–343.
- A. L. Lewis (2001), A simple option formula for general jump-diffusion and
  other exponential Lévy processes, working paper.
- H. Albrecher, P. Mayer, W. Schoutens and J. Tistaert (2007), The little
  Heston trap, *Wilmott Magazine*, January, 83–92.

# The maximal convenience-yield model (Casassus and Collin-Dufresne)

[Back to features](FEATURES.md)

Casassus and Collin-Dufresne, "'Maximal' convenience yield model implied by
commodity futures" (SSRN 301555, November 2001), write down the most general
three-factor Gaussian model of the spot price, the convenience yield and the
short rate that is still identified from futures and bond prices. Its
point is that the convenience yield may depend on the spot price and the
interest rate, as the theory of storage predicts: when the price is high,
stocks are low and the convenience yield is high. The dependence makes the
spot price mean-revert under the pricing measure, at speed α_X. Risk
premia are "essentially affine" (Duffee 2002), so they may vary with the
state, and the reversion investors actually experience can differ from
the one the curve prices in. Schwartz (1997) model 3 is the special case
α_X = α_r = 0 with constant premia.

`qf_ccd` implements the model, `commodity_ccd` fits it to weekly futures
and Treasury yields, and `test_ccd` checks the pricing formulas.

## Model

State Z = (r, δ̂, X), with X the log spot price. Under the pricing measure

    dr = κ_r(θ_r − r) dt + σ_r dW_r
    dδ̂ = κ_δ(θ_δ − δ̂) dt + σ_δ dW_δ
    dX = (r − δ − σ_X²/2) dt + σ_X dW_X
    δ  = δ̂ + α_r r + α_X X

with correlations ρ₁ (X, δ̂), ρ₂ (δ̂, r) and ρ₃ (X, r). The physical drift
adds λ₀ + λ₁ Z, with λ₁ lower triangular apart from its first row:

    λ₁ = [[λ_rr, 0, 0], [0, λ_δδ, 0], [λ_Xr, λ_Xδ, λ_XX]]

so the spot reverts under P at κ_X^P = α_X − λ_XX. This is the paper's
{r, δ̂, X} representation (its eq. D.34 and Table 2).

- **Futures.** ln F(τ) = E_Q[X_τ] + Var_Q[X_τ]/2, with loadings
  ((1 − α_r) h(α_X, κ_r, τ), −h(α_X, κ_δ, τ), e^{−α_X τ}),
  h(k, c, τ) = (e^{−cτ} − e^{−kτ})/(k − c), evaluated stably as k → c. The
  variance is a sum of exponentials integrated term by term, or 24-point
  Gauss–Legendre quadrature when α_X is within 0.01 of κ_r or κ_δ.
- **Bonds.** Vasicek yields in r.
- **Transition.** The exact weekly mean and covariance under P, from the
  matrix exponential of the augmented drift and Van Loan's (1978) block
  exponential.
- **Estimation.** Kalman-filter likelihood with all series observed with
  independent errors, one standard deviation per series, each at least
  1e-4. The paper instead prices the 6-month bill and two futures exactly
  and inverts for the state (Chen and Scott 1993), so likelihood levels are
  not comparable.
  - The optimizer is BFGS with finite differences on transformed
    parameters, restarted while it improves. Standard errors are the
    sandwich of the numerical Hessian and the outer product of scores.
  - When a nested model reaches a higher likelihood than a model containing
    it, the larger model is refitted from the nested estimate.

### Identification of κ_δ and α_X

Futures prices depend on κ_δ and α_X only as a pair: the two are the
eigenvalues of the risk-neutral (δ̂, X) block, and swapping them gives the
same prices. The fit can land on either labelling, so the tables below
report the pair sorted ("risk-neutral speeds"). The paper's gold estimate
κ_δ = 0.000, α_X = 0.949 means only that one speed is zero.

## Data and use

    commodity_ccd panel.txt [--rates data/treasury_cmt.csv] [--start D] [--end D]
                  [--months 1,3,6,12,18] [--models full,const,noalpha,s97] [--max-iter N]

- **Futures.** Daily panels with up to 18 tenors from `tools/futures_panel.py`
  (`--daily`, built from Bloomberg contract files, not in the repository).
  Weekly data are the day of each week closest to Wednesday. Series F1 is
  the nearest contract. Series Fm for m > 1 is the contract with time to
  expiry nearest (m − 0.5)/12 years, within 1.5 months, with no contract
  used twice on a date. These match the paper's mean maturities (0.21,
  0.46, 0.96 and 1.46 years).
- **Yields.** `data/treasury_cmt.csv`: the Treasury's daily 3-month,
  6-month, 1-year and 5-year constant-maturity yields, 1990–2026 (public
  domain, from home.treasury.gov). They are converted to continuous
  compounding as 2 ln(1 + y/2).
- **Models.**
  - `full`: all 20 core parameters.
  - `const`: λ₁ = 0, constant premia.
  - `noalpha`: α_X = α_r = 0, no storage channel.
  - `s97`: both restrictions, Schwartz model 3 with a Vasicek rate.

Our copper, gold and silver panels list only the active delivery months
before 2007, so F3 is mostly missing for them; copper is fitted with
`--months 1,6,12,18`.

## Tests

`fpm test test_ccd`:

- The closed-form ln F matches the matrix-exponential moments within 4e-13.
- With α_X = α_r = 0 it reproduces `qf_schwartz97` model 3 to 4e-16.
- Vasicek yields match the moments of the integrated rate to 1e-17.
- The transition of r matches the Ornstein–Uhlenbeck closed form to 1e-15,
  and λ = 0 makes P equal Q.
- On 520 simulated weeks the fit recovers α_X = 0.512 (0.012) against 0.5
  and α_r = 0.386 (0.081) against 0.4. The likelihood-ratio statistic for
  α_X = α_r = 0 is 1282.

## The paper's sample, August 1995 to July 2001 (314 weeks)

| | risk-neutral speeds | paper | α_r (se) | paper | λ_XX (se) | paper | σ_X | paper | mean δ (sd) | paper |
|---|---|---|---|---|---|---|---|---|---|---|
| copper | 0.05, 0.88 | 0.14, 1.07 | 2.20 (0.36) | −45.4 (40.1) | −3.15 (0.95) | −2.26 (1.24) | 0.235 | 0.261 | 0.078 (0.112) | 0.050 (0.161) |
| WTI | 0.38, 1.37 | 0.37, 1.42 | 0.95 (0.31) | 2.65 (1.95) | −0.04 (0.44) | 0.05 (0.20) | 0.329 | 0.352 | 0.156 (0.245) | 0.099 (0.316) |
| gold | −0.01, 0.67 | 0.00, 0.95 | −0.19 (0.11) | 7.88 (1.70) | −1.00 (0.57) | −4.20 (2.99) | 0.131 | 0.133 | 0.010 (0.007) | 0.013 (0.008) |
| silver | −0.48, 0.18 | −0.43, 0.16 | 9.67 (5.80) | 0.11 (0.16) | −1.61 (0.43) | −2.73 (0.98) | 0.210 | 0.218 | 0.012 (0.020) | 0.010 (0.018) |

Our mean δ and sd are of the filtered convenience yield. The paper's are
unconditional moments from its Table 4.

Likelihood-ratio statistics against `full` (1% points: 9.21 for 2 df,
15.09 for 5, 18.48 for 7):

| | `const` (5 df) | `noalpha` (2 df) | `s97` (7 df) |
|---|---|---|---|
| copper | 18.3 | 47.2 | 64.8 |
| WTI | 13.8 | 670.6 | 687.5 |
| gold | 18.4 | 6.8 | 24.9 |
| silver | 11.4 | 192.6 | 204.9 |

- **Oil and silver replicate closely.** Our risk-neutral speeds are within
  0.05 of the paper's, with the labels swapped: our α_X is the paper's κ_δ.
- **Copper.** Spot reversion under P is 3.20 a year against the paper's 3.32,
  and λ_XX is close. The risk-neutral speeds are somewhat lower. The
  paper's α_r of −45 (se 40) is not significant; ours is 2.2.
- **The short rate is the same in all four fits:** κ_r 0.12–0.14, θ_r 0.073–0.076,
  σ_r 0.0063. The paper reports 0.14–0.16, 0.073–0.075 and 0.008.
- **Storage channel.** α_X = α_r = 0 is rejected at any level for oil,
  silver and copper. For gold the statistic is 6.8, significant at 5% but
  not at 1%.
  The paper's "significant" gold α_X is the label on the non-zero speed.
- **Time-varying premia.** Significant at 1% for copper and gold and at 5%
  for oil and silver. For the metals λ_XX < 0: prices revert faster in
  reality than the curve implies. For oil λ_XX is zero, as in the paper.
- **The α_r estimates differ most from the paper's.** They are imprecise
  in both, and α_r is the parameter most affected by how the bond and
  futures data are weighted.

## January 1990 to January 2026 (1882 weeks)

| | risk-neutral speeds | κ_X^P (half-life, yr) | λ_XX (se) | LR `const` | LR `noalpha` | LR `s97` | mean δ (sd) | F1 RMSE |
|---|---|---|---|---|---|---|---|---|
| WTI | 0.03, 1.12 | 1.98 (0.35) | −0.86 (0.64) | 11.8 | 355.6 | 369.5 | 0.044 (0.199) | 2.0% |
| copper | 0.04, 0.47 | 0.61 (1.14) | −0.14 (0.16) | 8.3 | 246.7 | 255.1 | 0.043 (0.098) | 0.7% |
| gold | 0.07, 0.08 | 1.14 (0.61) | −1.06 (0.31) | 24.5 | 729.9 | 739.1 | −0.001 (0.010) | 0.09% |
| silver | −0.42, 0.00 | 0.67 (1.03) | −1.10 (0.34) | 39.1 | 909.3 | 940.1 | −0.004 (0.011) | 0.16% |

For oil and copper the long sample keeps the storage channel and
weakens the risk premia. Oil's `const` statistic of 11.8 has p ≈ 4%;
copper's 8.3 is not significant, and neither λ_XX differs from zero.

Gold and silver need care:

- **Gold.** The full model first converged at a log-likelihood 35 points
  below `noalpha`. Refitted from that estimate it rose 400 points, but to
  a corner:
  - ρ₂ = −0.9998, κ_δ ≈ κ_r and α_r = 122 ≈ σ_δ/σ_r.
  - So δ̂ + α_r r is almost deterministic, and the state covariance is
    nearly singular.
  - The large `noalpha` statistic comes from this degenerate fit, not from
    a storage channel. The gold convenience yield (the lease rate) is
    small and steady, which leaves the third factor nothing to explain.
- **Silver.** κ_δ goes to 0 and ρ₁ to 0.99, so δ̂ is a random walk moving
  with the price and θ_δ is not identified. One risk-neutral speed is
  negative (−0.42), as in the paper's sample (−0.43).

## Comparison with the mean-reversion study

[COMMODITY_MEANREV](COMMODITY_MEANREV.md) finds the following:

- The curve prices reversion with a half-life of 2–3 years for oil, 7 for
  copper and none for gold.
- No excess-return index rejects a unit root.

This model's two risk-neutral speeds bracket those half-lives: oil 0.03 and
1.12 a year, copper 0.04 and 0.47.

Where the two disagree is the physical reversion. The real-world speeds
above (oil 1.98, copper 0.61 a year) come almost entirely from λ_XX.
Over 1990–2026 λ_XX is insignificant for oil and copper, which is
consistent with the absence of reversion in excess returns. For gold and
silver λ_XX ≈ −1.1 is significant, but those fits sit at the corners
described above.

## Caveats

- **Estimation differs from the paper's.** We use all series with errors;
  the paper prices three exactly. Our panels' contract choice differs for
  the metals before 2007.
- **Corners.** Several fits stop with the optimizer's convergence flag
  false after improving by less than 1e-9. The gold and silver long-sample
  fits are at the corners above.
- **Restricted dynamics.** The model is Gaussian: the convenience yield
  can be negative, and its variance does not rise with its level, which
  [COMMODITY_CY_HET](COMMODITY_CY_HET.md) finds for copper, the grains and
  pre-2006 oil.
- **Runtime.** Each long-sample model takes tens of minutes; a full run of
  four models takes one to two hours.

## References

- K. J. Casassus and P. Collin-Dufresne (2001), "Maximal" convenience yield
  model implied by commodity futures, working paper, SSRN 301555. Published
  as Stochastic convenience yield implied from commodity futures and
  interest rates, *Journal of Finance* 60(5), 2283–2331, 2005.
- G. R. Duffee (2002), Term premia and interest rate forecasts in affine
  models, *Journal of Finance* 57(1), 405–443.
- Q. Dai and K. J. Singleton (2000), Specification analysis of affine term
  structure models, *Journal of Finance* 55(5), 1943–1978.
- E. S. Schwartz (1997), The stochastic behavior of commodity prices:
  implications for valuation and hedging, *Journal of Finance* 52(3),
  923–973.
- R.-R. Chen and L. Scott (1993), Maximum likelihood estimation for a
  multifactor equilibrium model of the term structure of interest rates,
  *Journal of Fixed Income* 3(3), 14–31.
- C. F. Van Loan (1978), Computing integrals involving the matrix
  exponential, *IEEE Transactions on Automatic Control* 23(3), 395–404.
- O. Vasicek (1977), An equilibrium characterization of the term structure,
  *Journal of Financial Economics* 5(2), 177–188.

# Two-commodity futures model

`qf_commodity_pair` and `commodity_pair_fit` fit two futures curves jointly
with a Gaussian factor model, by Kalman filter. The idea follows Paschke
and Prokopczuk (2009). The filter is `qf_kalman`, and the panels come from
`tools/futures_panel.py`, as in [SCHWARTZ_1997](SCHWARTZ_1997.md) and
[COMMODITY_NFACTOR](COMMODITY_NFACTOR.md).

## Model

**Factors.** Each factor x_k is either a random walk with drift μ, or an
Ornstein–Uhlenbeck (OU) process with speed κ_k. All factors are correlated.
Under the risk-neutral measure Q, each drift is reduced by λ_k.

**Prices.** Commodity c (A or B) has

    ln S_c = c_c + s_c(t) + Σ_k w_ck x_k
    ln F_c(t, T) = c_c + s_c(t_del) + Σ_k w_ck e^{−κ_k τ} x_k
                 + Σ_k w_ck (μ_k τ − λ_k B_{κ_k}(τ))
                 + ½ Σ_kl w_ck w_cl σ_k σ_l ρ_kl B_{κ_k+κ_l}(τ)

**Two specifications** for the loadings w:

- **`separate`:** each commodity has its own random walk plus NA−1 (or
  NB−1) OU factors, and loads 1 on its own factors and 0 on the other's.
  - With N factors per commodity, this is two
    [N-factor models](COMMODITY_NFACTOR.md) linked only by correlations.
  - ln S_B − ln S_A keeps a random-walk part with variance
    σ_A² + σ_B² − 2ρσ_Aσ_B. The pair is correlated but not cointegrated.
- **`common`:** one random walk is shared, with loading 1 on A and b on B,
  plus NA−1 OU factors for A and NB−1 for B. B also gets a level c_B.
  - ln S_B − b ln S_A is then stationary: the pair is cointegrated.

**Seasonal.** `--seasonal-a` and `--seasonal-b` add a monthly seasonal in the
delivery month to a commodity. Its values sum to zero over the months in
which that commodity delivers.

**Data and output.**
- The two panels are joined on their common dates.
- `--holdout` takes columns of the joined panel (A's first) and prices them
  out of sample.
- The report compares, for each matched pair of tenors, the model
  correlation of weekly log-futures changes with the sample correlation. The
  sample uses only weeks in which neither contract rolled.

**Estimation.**
- As in `qf_commodity_nf`: BFGS on the log-likelihood.
- Speeds are increasing within each commodity's OU factors.
- Correlations come from a normalized Cholesky factor.
- Standard errors are both sandwich and inverse Hessian.

## Data

Panels built with contracts 1, 3, 5, 7, 9 and 12, weekly, from 1990:

    python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\CL.csv c:\data\futures_panels\cl_pair.txt --tenors 1,3,5,7,9,12 --rates c:\data\futures_panels\irx.csv --start 1990-01-01

Do the same for CO (Brent) and HO (heating oil).

**Brent expiry.** Brent's last trading day changed with the March 2016
contract:
- from then on, the last business day of the second month before delivery;
- before then, the business day before the 15th day before the delivery
  month.

`futures_panel.py` now applies both rules. With the new rule alone, 463
pre-2016 contracts were wrongly dropped as expired.

## Results, weekly 1990–2026

### WTI (A) and Brent (B), 1,872 common dates, 6 + 6 contracts

| specification | factors | log-likelihood | parameters | BIC | pricing RMSE (%) |
|---|---|---|---|---|---|
| separate 2 + 2 | 4 | 77,781 | 30 | −155,262 | CL 0–0.7, CO 0.1–0.5; front month 2.8 / 1.9 |
| common 2 + 2 | 3 | 71,335 | 26 | −142,410 | up to 1.2; front month 3.1 / 2.7 |
| common 3 + 3 | 5 | 82,817 | 39 | −165,245 | 0.1–0.5; front month 1.7 / 1.2 |

**Separate 2 + 2.**
- Each curve looks like its own Schwartz Model 2:
  - CL: σ_1 0.21, σ_2 0.29, κ 1.22;
  - CO: σ_1 0.20, σ_2 0.26, κ 1.04.
- Correlations between the two curves:

  | factors | ρ |
  |---|---|
  | the two random walks | 0.946 |
  | the two OU factors | 0.939 |
  | each random walk with the other's OU factor | 0.15–0.23 |

- The Brent–WTI spread therefore has a random-walk part of 6.9% a year.
- The model correlation of weekly changes is 0.968–0.973 at every tenor.
  The sample correlation is 0.944 for the front month and 0.967–0.971
  further out.

**Common trend.**
- With one OU factor per commodity, it loses 6,446 points: three factors
  cannot fit two curves.
- With two OU factors per commodity it has the highest likelihood, but the
  cointegration is spurious:
  - one OU factor of each commodity has a half-life of 10.6 and 12.5 years
    and σ of 1.7–1.9;
  - those two are correlated 0.999 with each other and −0.99 with the
    shared trend.
- That is, the model rebuilds a second random walk for each commodity out of
  near-unit-root OU factors.
- Over 1990–2026, which includes the 2011–14 Cushing glut when WTI traded up
  to $25 under Brent, the data do not show a stationary spread.
- A separate 3 + 3 fit (6 factors, 45 parameters, roughly 30 minutes) would
  be the like-for-like comparison with the common 3 + 3; it was not run.

### WTI (A) and heating oil (B), the crack spread, 1,882 dates; HO with a monthly seasonal

| specification | log-likelihood | parameters | pricing RMSE (%) |
|---|---|---|---|
| separate 2 + 2, HO seasonal | 69,823 | 41 | CL 0–0.7; HO 0–2.3 (front month 2.6) |

- HO's own factors: σ_1 0.20, σ_2 0.26, κ 1.36 (half-life 0.51 years).
- Correlations with CL:

  | factors | ρ |
  |---|---|
  | the two random walks | 0.893 |
  | the two OU factors | 0.659 |
  | CL's OU factor with HO's random walk | 0.377 |

  Both are lower than for Brent. The crack spread's random-walk part is
  9.6% a year.
- HO seasonal (ln, delivery month):

  | Jan | Feb | Mar | May | Jun | Jul | Aug | Nov | Dec |
  |---|---|---|---|---|---|---|---|---|
  | +2.5% | +2.3% | +1.1% | −1.8% | −2.3% | −2.3% | −1.6% | +1.1% | +2.0% |

- Weekly-change correlations, model against sample:
  - front month: 0.894 against 0.848;
  - beyond: 0.917–0.952 against 0.918–0.941.
- **Caveats.**
  - BFGS stopped after 88 iterations without meeting the gradient tolerance.
  - HO's 2.3% error at contract 12 suggests that, like NG, heating oil needs
    a stochastic seasonal ([COMMODITY_NFACTOR](COMMODITY_NFACTOR.md)). This
    module does not have one yet.
- Run time: 7 minutes. Brent–WTI took 5 minutes for 2 + 2 and 25 minutes for
  common 3 + 3.

## Verification (`test/test_commodity_pair.f90`)

| check | result |
|---|---|
| separate specification, no cross-correlation: joint log-likelihood equals the sum of two `qf_commodity_nf` fits | 1.4e-12 |
| common trend, two OU factors: F_B = E^Q[S_B(T)] by Euler Monte Carlo, 100,000 paths | z −0.08 |
| `cp_return_cov` against z_Aᵀ Q z_B / Δt, Δt = 1e-7 | 3.4e-8 relative |
| cointegrated pair (common trend + one OU factor each): recovery from 1,500 simulated weeks, 5 + 5 contracts, 26 parameters | converged; largest \|estimate − truth\|/se 1.78 |

## Next

- A stochastic seasonal for the HO side, as in `qf_commodity_nf`.
- Separate 3 + 3 for Brent–WTI, to compare with common 3 + 3.
- Spread options on the joint factor model. The model gives the covariance
  of the two log futures at any pair of maturities (`cp_return_cov`), which
  is what Kirk-type spread pricing needs.

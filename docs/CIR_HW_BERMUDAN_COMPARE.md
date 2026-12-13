# Same-curve CIR and Hull–White Bermudans

This is a **qf-equity extension**, not a new QuantLib port. It adds
a shared-exercise-date comparison to the
[European CIR/Hull–White workflow](CIR_HW_COMPARE.md).
Both models use the same CIR time-zero discount at every exercise date
and at expiry. Hull–White uses **one fixed rate volatility** matched
to the variance of the CIR rate integral under the final-expiry forward
measure. There is no recalibration across exercise dates. As in the
European comparison, at nonzero correlation the match is of rate
variance, not total equity variance.

CIR uses the existing two-state finite-difference engine. Hull–White
uses exact Gaussian transitions between exercise dates, with the curve
entering as ratios of time-zero discounts in the integrated drift and
conditional discount bond. It uses analytic European continuation as a control variate. With one early
decision, the exercise decision is evaluated exactly on each simulated
path. With two through eight early decisions the primary comparison
uses deterministic Gaussian quadrature rollback for Hull–White, while
also showing a separately trained and priced Monte Carlo policy.
For longer schedules only the policy estimate is reported.
The reported standard error belongs to the Monte Carlo policy,
**not** its bias, the deterministic rollback or the CIR grid.
The `hw_grid_used` column marks deterministic rows.

A premium is each model's Bermudan minus **its own** European price.
This is not the difference between the models' total Bermudan prices.
For a no-dividend call under CIR, the premium is exactly zero
because its conditional discount bond never exceeds one.
The comparison uses this exact result for calls with nonpositive
continuous dividend yield. It does not use it for Hull–White:
a Gaussian short rate can produce a conditional bond above one,
making exercise worthwhile in sufficiently in-the-money states.
See [Battauz and Rotondi](https://link.springer.com/article/10.1007/s10287-022-00427-x).

## Use the benchmark

```sh
fpm run --profile release cir_hw_bermudan_compare < fixtures/cir_hw_bermudan_compare.txt
fpm run --profile release cir_hw_bermudan_compare < fixtures/cir_hw_bermudan_7y.txt
fpm test --profile release test_cir_hw_bermudan_compare
python tools/check_cir_hw_bermudan.py PATH_TO_CIR_HW_BERMUDAN_COMPARE
```

The header is
`S T q vol r0 kappa theta eta rho NX NR NT scale NTRAIN NPATH seed NE N`.
When `NE>0`, give the positive early exercise times (time zero is also
permitted) on the next line; expiry is automatic. Supply one
`side strike/forward` line per contract, with side −1 for put and 1
for call. The report gives the model-wise premiums, a separate fitted
Hull–White policy premium and standard error, and pricing statuses. There is no file
or runtime dependency outside Fortran for the CLI. The optional
Python verifier uses NumPy, SciPy, mpmath and QuantLib 1.41 (the
last is imported by a shared CIR verification module).

The pure `compare_cir_hw_bermudan_strip` API takes conformable arrays of
sides and actual strikes, a common `cir_hw_match` and an exercise
schedule. Alternatively, `bsm_hw_bermudan_strip` accepts optional
`discounts` for a different initial curve. Supply one positive
discount factor per strictly positive early exercise date plus
expiry, in order; omit time zero's unit factor. These factors take
precedence over the scalar flat-rate argument. No interpolation is
needed because the Gaussian transitions depend on curve ratios only
at these dates.

## Checks

The one-decision reference integrates the exercise advantage under the
exercise-date forward measure by two-dimensional Gaussian quadrature.
Expiry-only reproduces the corresponding European values, the
deterministic-rate curve agrees with independent integration, and an
unsplit two-state PDE checks signed CIR ATM put premiums.
For three early decisions, an independent Gaussian quadrature rollback
checks the Hull–White regression policy in the seven-year sample; use
`python tools/check_cir_hw_bermudan_7y.py NEGATIVE.csv POSITIVE.csv`
with the demo outputs at correlation −0.6 and +0.6 respectively.
These price comparisons are synthetic, not a general model ordering.

For the seven-year curve (exercise at 1.75, 3.5 and 5.25 years), the
synthetic forward-strike premiums in dollars per share are:

| Equity–rate correlation | Option | CIR | Hull–White Gaussian rollback |
| ---: | :--- | ---: | ---: |
| −0.6 | Put | 4.953 | 5.150 |
| −0.6 | Call | 0.348 | 0.811 |
| +0.6 | Put | 1.137 | 1.503 |
| +0.6 | Call | 0.057 | 0.026 |

The call difference changes sign, even though both models have the
same initial curve. In a separate seven-year test with zero dividends,
zero stock–rate correlation, and only the 3.5-year early decision,
CIR's call premium is zero. Independent Hull–White quadrature gives
about $0.01644 per share at strike 100, despite the same positive
initial rate curve.

The [three-date verification table](cir_hw_bermudan_7y_checks.csv)
shows independent quadrature agreement within $0.013 per share for
those four Hull–White premiums; the native CIR negative-correlation
premiums moved less than $0.0004 on the next stock/rate/time grid.
The [one-date table](cir_hw_bermudan_checks.csv) includes Gaussian
references for the dividend-free calls and the two-year put cases.

## Fixed cash dividends (0.142.0)

The same-curve comparison also accepts fixed cash dividends strictly
before expiry. Both engines use the spot-jump convention
`S_after = max(S_before - dividend, 0)`. At a coincident exercise date,
continuation always starts at the post-dividend stock; `before_cash`
chooses which stock the exercise payoff sees. The flag applies to all
coincident dates in the strip. Each model's exercise premium uses
that model's **cash-adjusted** European price.

With cash, Hull–White uses the same fixed rate volatility and exact
conditional Gaussian law, now including the discount at every cash
date. It integrates a single event directly. Otherwise it rolls back
both values on a log-stock/rate grid and tracks the absorbing-zero
value separately, so a zero-stock put need not exercise in a negative
rate state. The cash path supports up to eight distinct pre-expiry nodes
counting both cash and exercise dates (coincident dates count once).
It does not substitute the no-cash Monte Carlo control: the LSM
premium and standard error are explicitly unavailable (`NaN`).
The training/pricing counts and seed do not affect this path.
A zero-amount cash schedule reproduces the prior no-cash path.

```sh
fpm run --profile release cir_hw_bermudan_compare -- --cash < fixtures/cir_hw_bermudan_cash.txt
fpm test --profile release test_cir_hw_bermudan_cash
python tools/check_cir_hw_bermudan_cash.py PATH_TO_CIR_HW_BERMUDAN_COMPARE
```

With `--cash`, insert `NC BEFORE` after the exercise-times line (or
immediately after the header if `NE=0`), then `NC` rows of
`time cash_amount` before the strikes. `BEFORE=1` exercises before
the drop; `0` exercises after. Strikes are still entered as multiples
of the **no-cash** forward, printed in the header; this keeps strikes
the same across the two models and both exercise conventions. The API
instead takes actual strikes and optional `dividends=` and
`before_cash=` values; exercise before the drop is the default.

In the seven-year sample with a $12 dividend and strike $100, the
cash-adjusted early-exercise premium is:

| Option | CIR before | CIR after | Hull–White before | Hull–White after |
| :--- | ---: | ---: | ---: | ---: |
| Call | $0.351 | $0.000 | $0.382 | $0.012 |
| Put | $0.256 | $2.339 | $0.272 | $2.590 |

The independent one-event reference prices the remaining interval
analytically, then integrates under the dividend-date forward measure.
A two-dividend deterministic rate panel checks both engines against a
dense one-dimensional rollback; a stochastic-rate panel checks
Hull–White against scrambled Sobol integration of the exact
risk-neutral transition. The $70 dividend test also checks put–call
parity with the absorbing floor. Subtracting the full nominal dividend
rather than the capped payout would miss a $2.29-per-share shortfall
correction in the Hull–White example.

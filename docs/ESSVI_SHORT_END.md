# eSSVI before the first fitted expiry

This is a **qf-equity extension**, not a QuantLib port. The default
`essvi_local_vol` query is unchanged. Opt in by supplying
`short_end_clock=0.0_dp`. With first expiry `T1`, first smile `w1(k)`
and log-forward moneyness `k = log(K/F(t))`, a zero clock parameter gives
`w(t,k) = (t/T1) * w1(k)`, following [Cohort, Corbetta,
Martini and Laachir, section 7.2](https://arxiv.org/abs/1804.04924).
The formula scales the entire first smile in total variance, not its IV
or local volatility. It preserves static arbitrage bounds under the
paper's slice conditions.

For sensitivity, set the parameter to `a` strictly between -1 and +1
and replace `t/T1` with `u * (1 + a * (1-u))`, where `u=t/T1`.
Its derivative is positive. All such clocks anchor the same first
smile and leave later times unchanged. A positive `a` shifts variance
earlier; a negative one shifts it later. These alternatives are not
calibrated from time buckets without quotes.

At time zero the query uses the analytic right limit without dividing
by zero total variance. At the first expiry, `knot_side=-1` selects the
short-end derivative; omitting it still selects the later derivative.
The early interval uses the first smile's declared strike range.
The later interval still requires the overlap of adjacent smile
ranges. No strike-wing extrapolation or automatic market-grid
completion is added. A nonpositive or weak density factor is still rejected.

## Verification

Run `fpm run --profile release essvi_short_end_demo`. A synthetic
two-expiry skewed smile is calibrated from normalized call prices. The
coefficient grid covers the known synthetic domain; it is not inferred
from quote coverage. The coefficient is interpolated separately on
each side of the first expiry. Both finite-difference meshes align to
that knot. Worst per-share errors across 12 European calls/puts:

| Earlier variance | Linear | Later variance | Mesh size per axis |
|---:|---:|---:|---:|
| $0.00662 | $0.00608 | $0.00662 | 240 |
| $0.00236 | $0.00219 | $0.00235 | 720 |

A separate flat-smile witness uses spot and put strike 100, rate 8%,
zero dividends, expiry 0.75 years, and total expiry variance 0.0675.
The Bermudan can exercise once at 0.375 years before expiry. The
independent benchmark integrates the greater of immediate exercise
and the discounted remaining Black–Scholes put over the exact
lognormal stock distribution at the exercise date.

| Earlier variance | Linear | Later variance | Benchmark |
|---:|---:|---:|:---|
| $7.387837 | $7.387837 | $7.387837 | European |
| $8.031754 | $7.712688 | $7.480262 | Bermudan |

The finite-difference witness agrees with the independent prices to
within $0.002 per share. The Bermudan differences are choices about
unobserved variance timing, not numerical errors or market estimates.
This does not supply a market-calibrated American pricing workflow.

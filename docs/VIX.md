# VIX from option quotes

`qf_vix` implements the Cboe VIX calculation: a model-free variance for each
of two expiries, computed from call and put bid/ask quotes, then interpolated
to a constant maturity. It follows sections 3(a) and 3(b) of the *Cboe
Volatility Index Mathematics Methodology* and the worked example in the *Cboe
VIX Index* white paper (version 6.0, February 2026).

```sh
fpm run --profile release vix < fixtures/vix_cboe_example.txt
```

The fixture contains the complete near- and next-term SPX quote tables from
the white paper's Appendix 4 (trade date 2022-09-27, 10:45:15 ET). The run
gives the published values:

| | near term | next term |
|---|---|---|
| minutes to expiry | 34,484 | 44,954 |
| ATM strike, F | 1965, 1962.89996 | 1960, 1962.40006 |
| K0 | 1960 | 1960 |
| sum of contributions | 0.0006320516 | 0.0008314016 |
| (1/T)(F/K0 − 1)² | 0.00003337 | 0.00001753 |
| σ² | 0.019233906 | 0.019423884 |

The 30-day interpolation gives **VIX = 13.927842** (published 13.93). Every
per-strike contribution printed in Appendix 5 is reproduced within its
10-decimal rounding.

## Interfaces

- `vix_term(maturity, rate, strike, call_bid, call_ask, put_bid, put_ask)`
  returns a `vix_term_result`: forward, ATM strike, K0, the strike sum, the
  forward correction, σ², the single-term index 100σ, and the number of
  selected puts and calls. Strikes must strictly increase. Each strike has
  one call quote and one put quote.
- `vix_term_contributions(..., contribution, delta_k, res)` does the same
  calculation and also returns the ΔK and contribution of each strike. Both are
  zero for strikes that are not selected. At K0 the value is the combined
  put/call contribution.
- `vix_constant_maturity(t1, variance1, t2, variance2, t_cm)` returns the
  interpolated annualized variance and the index. Pass `vix_term_30d` for the
  VIX. Other horizons give the related indices (9 days for VIX9D, three months for
  VIX3M).
- `vix_years(minutes)` rounds down to whole minutes and divides by 525,600.

`rate` is the continuously compounded rate R in e^{RT}, as a decimal
(0.00031664 for 0.031664%). Quotes are prices per index point.

The CLI reads the constant-maturity minutes, then for each of the two terms a
header `minutes rate nstrikes` followed by rows
`strike call_bid call_ask put_bid put_ask`. A null quote is written as `NaN`.
The output is a CSV with one row for each term and a `constant` row.

## Rules implemented

1. **Forward.** Use the bid/ask midpoints. The ATM strike has the smallest
   |C − P| among strikes where both quotes are non-null and uncrossed
   (bid ≤ ask). Ties go to the lowest strike. F = K_ATM + e^{RT}(C − P).
2. **K0** is the highest strike at or below F. A null or crossed quote on
   either option at K0 means the index cannot be calculated.
3. **Strike selection.** Null quotes are removed from their own series first,
   so they neither count as zero quotes nor break a run of them. Moving down
   from K0 through the puts, skip any option with a zero bid or zero ask, and
   stop after two such options in a row. Calls are treated the same way
   moving up. At K0, Q is the average of the put and call midpoints. If no
   out-of-the-money put, or no out-of-the-money call, survives, the index
   cannot be calculated.
4. **Strike interval.** ΔK is half the distance between the neighbouring
   *selected* strikes, and the one-sided distance at each end. A strike
   excluded in step 3 therefore widens its neighbours' intervals. For example,
   the near-term 2100 call has ΔK = 15 because the 2120 call is skipped.
5. σ² = (2/T) Σ ΔK/K² e^{RT} Q(K) − (1/T)(F/K0 − 1)².
6. **Constant maturity.**
   σ²_CM = [T1σ1² (T2 − T_CM) + T2σ2² (T_CM − T1)] / [(T2 − T1) T_CM].
   This is the published minute-count formula with every count divided by
   525,600. If T_CM lies outside [T1, T2] the formula extrapolates. That
   happens under Cboe's bracket rule when no expiry is at or under 30 days.

Status `qf_invalid` (1) is used for "cannot be calculated" and for malformed
input: unsorted or duplicate strikes, negative or infinite quotes, fewer than
three strikes, or nonpositive T. The variance and index are then NaN, but
the forward, K0 and counts are kept when they were reached. `qf_outside_bounds` (2) reports a
negative variance and leaves the index NaN. Crossed quotes away from K0 are
not rejected. Cboe's text disqualifies them only as ATM or K0 candidates.

## Not included

- **Choosing the two terms.** The caller supplies them. For the VIX, Cboe uses
  standard AM-settled SPX options (expiring 9:30 ET) and PM-settled SPXW
  weeklies (expiring 16:00 ET). The near term is the latest expiry at or under
  30 days, and the next term is the expiry after it.
- **Treasury rate interpolation.** Cboe derives R from CMT yields with a
  bounded natural cubic spline, then converts BEY to APY and then to a
  continuously compounded rate. The time units in the published description
  are ambiguous, and a direct implementation did not reproduce the example's
  R1 = 0.031664% and R2 = 0.028797%, so R is an input here.
- **The index-level filtering algorithm**, and the Special Opening Quotation
  used for settlement, which uses opening trade prices over a Cboe-announced
  strike range.

## VIX futures

[VIX_FUTURES.md](VIX_FUTURES.md) uses these term variances to build the SPX forward
variance for model-free VIX futures pricing, and adds a Heston benchmark.

## Relation to variance-swap replication

[`qf_variance_swap`](VARIANCE_SWAP.md) values the same log contract, but with
QuantLib's piecewise-linear secant weights on premiums you supply. `qf_vix`
uses Cboe's rectangle rule on midpoints that it selects from bid/ask quotes. On
a fine, wide strip the two agree to discretization error. On real quote strips
they differ through strike selection and wing treatment.

## Verification

`test/test_vix.f90` checks the white-paper example end to end, including T, F,
K0, the sums, σ² for both terms, the index, and selected per-strike values. It
also checks the selection cases the paper calls out: the 1350 and 1355 puts
and the 2225 call are dropped despite nonzero bids, and the single zero-bid
2120 call is skipped. Further checks:

- A flat 25% Black smile on a 2000–6000 strip in 20-point steps recovers
  about 25.00, and the put-call parity forward matches the model forward.
- Rounding far out-of-the-money bids to zero truncates both wings.
- Null quotes are skipped, ATM ties go to the lowest strike, and bad input is
  rejected.
- The constant-maturity weights are exact at the bracket ends, and a negative
  extrapolated variance is flagged.

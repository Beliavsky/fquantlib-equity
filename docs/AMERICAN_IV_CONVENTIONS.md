# Exercise and variance conventions in American bid–ask IV

**qf-equity extension, not a QuantLib port.** This uses the existing
native finite-difference inversion, one option at a time. The same
pricing convention is used for the zero-volatility value, bracket
probes, root solve, volatility bump, and refined-grid comparison.
The quote-batch cache is local to one contract and convention; no
prices are shared between clocks or exercise policies.

## Run the dated chain

```sh
fpm run american_chain --profile release -- fixtures/example_iv_conventions_chain.csv fixtures/example_iv_conventions_cash.csv 512 768 --valuation-date=2026-07-02 --bid-ask --concentrated
```

Append any of these extra options:

- `--daily-exercise`: for A rows, allow exercise only at one decision
  per open business date plus expiry. E rows stay European.
- `--include-valuation-exercise`: also allow today's decision if
  today is open. Requires `--daily-exercise`; without it, today's
  decision is treated as passed.
- `--closed-dates=fixtures/example_iv_conventions_closures.csv`: a
  single `date` column of ordered ISO dates (unique, strictly
  increasing). These are in addition to Saturdays and Sundays. The
  list is optional and is not inferred from an exchange calendar.
- `--closed-variance-weight=.25`: a closed civil day accrues one
  quarter of the variance of an open civil day. Allowed weights
  are 1e-6 through 1. Discounting and carry still use calendar time.
- `--keep-total-variance`: rescale the weights at each expiry so the
  variance integral matches the calendar clock at the same volatility
  parameter. Without it, weekday volatility stays fixed instead.
- `--refine`: still compares the midpoint at the doubled grid using
  the same model. It is not a two-grid check of the bid and ask.

Exercise and variance calendar flags require the dated form with
`--valuation-date`. The chain's A/E labels, input/output schemas,
and behavior without these flags are unchanged. Calendar dates in
the chain are modeled at one common decision time (16:00 for
variance-clock day boundaries). If an exercise decision and the cash
jump coincide, exercise uses the **post-dividend** stock spot. To
model a specific intraday cutoff or a pre-jump exercise time, use
explicit times in the Fortran API rather than assuming the CSV models
a broker's exercise workflow.

The pure APIs `fd_implied_vol`, `fd_implied_vol_batch`,
`fd_bid_ask_iv`, `fd_quote_iv_triplet`, `fd_iv_grid_check`, and the dated
curve wrappers accept optional `exercise=` and `variance_clock=`.
With a schedule, omit `american=` for Bermudan; explicit true/false
means continuous American/European, respectively. Without a schedule
the prior default is continuous American.

## Same quotes, different IV bands

Synthetic examples only. Percent figures below are the quoted model
volatility *parameter*, not an estimate of actual market variance.
The settings use the same 512×768 nominal dimensions.

| Convention | Near-strike put bid–ask IV | Pre-dividend call bid–ask IV |
|---|---:|---:|
| Continuous American, calendar variance | 24.49–25.41% | 19.65–25.30% |
| Daily exercise, calendar variance | 24.57–25.48% | 42.21–43.77% |
| Daily, 25% closed-day weight, same weekday vol | 33.20–34.42% | 53.50–55.47% |
| Daily, 25% closed-day weight, same total variance | 24.62–25.53% | 42.29–43.86% |

The pre-dividend call has spot 104, strike 100, a $1 payment, and a
$4.08–$4.15 quote. With valuation-day exercise unavailable and no
eligible *pre-jump* business day before the payment, the exercise
convention changes which prices are reachable at a given volatility.
For the European control, normalizing to the same expiry variance
restores endpoint IVs to within 2e-5 in volatility units at this grid.
Without normalization, fitting the same European prices requires a
higher volatility parameter because it must restore the same terminal variance.

### Interpret unavailable or weak endpoints

- `outside_bounds`: the quote violates a loose payoff bound, such as
  being below intrinsic when immediate exercise is available.
- `below_zero_vol_price`: with an explicit convention, the quote is
  below its deterministic price after the usual monotonicity screen.
  This floor can be below today's intrinsic if exercise is unavailable.
- `flat_at_zero_vol_price`: the quote meets the zero-volatility price
  but the price is flat over the lower probe interval. No unique IV is
  supplied.
- `unbracketed_volatility`: no root found under the attempted volatility
  cap; not a claim that the quote is an arbitrage.
- `ill_conditioned`: a numerical trial reprices the quote, but a small
  price change implies too large an IV change. Its trial IV can be
  shown with the status; it does not define a reliable band width.

The bid and ask can fail separately; a partial, trial or unavailable
band has no width. The midpoint uses the half spread as its price
tolerance, while the endpoints use a smaller numerical tolerance, so a
midpoint can be ill-conditioned even with two solvable endpoints.

## Verification

An analytic European test, with separate discount and variance knots,
recovered known bid/ask volatility inputs within **4.24e-5**
volatility units. A cash-dividend Bermudan option using the independent
one-date Gaussian quadrature fixture recovered volatility within
**4.67e-6**. Additional tests cover below-floor quotes, above-cap asks,
a locked quote on an exercise plateau, ill-conditioned trial bands,
and identical conventions through grid refinement.

```sh
fpm test test_fd_iv_conventions --profile release
python tools/test_american_iv_conventions.py --profile release
```

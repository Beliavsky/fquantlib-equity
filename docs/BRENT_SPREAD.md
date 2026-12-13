# Listed Brent calendar-spread options (ICE BRM)

This is a **qf-equity extension**, not a port of QuantLib's
Ornstein–Uhlenbeck engine. It adds signed Bachelier prices and Greeks,
normal implied volatility, and a bid–ask calibration for a single expiry.
QuantLib is used as a numerical reference, not a runtime dependency.

## Contract and modeling conventions

[ICE BRM](https://www.ice.com/products/28881205/Crude-Future-Brent-1-Month-Calendar-Spread-Options)
is an equity-style European option on *nearby Brent futures minus next
consecutive Brent futures*. A call pays `max(F_near - F_next - K, 0)`;
a put reverses that difference. Prices and strikes are in USD per barrel
and one lot is 1,000 barrels. Trade premium and final cash payment are paid
on different days. The fixing for the option is not the nearby future's
expiration. Use [the option's ICE expiry calendar](https://www.ice.com/products/28881205/Crude-Future-Brent-1-Month-Calendar-Spread-Options/expiry)
and provide the premium-payment and final-payment dates explicitly.
The code does not derive exchange holidays, DST, or intraday fixing timestamps.

With deterministic discounting, the quoted spread of the fixed futures pair
is used as the model's conditional mean at expiry. Bachelier assumes an
additive Gaussian spread shock, with terminal standard deviation
`normal_vol * sqrt(ACT/365F(asof,fixing))`. Normal volatility is in
USD/barrel per square root of year, **not percent**. No spot drift,
dividends, volatility smile, exercise policy, or leg correlation is
estimated by this one-factor model. Negative spreads and strikes are fine.
The pricer treats the payoff as continuous; it does not simulate minimum
exercise ticks, discrete settlement rounding, or bid/ask size.

For a flat continuously compounded rate, today's PV is the expected
fixing payoff times `DF(final payment)`. To fit the premium quoted
for settlement on the premium-payment date, use the ratio
`DF(final payment) / DF(premium payment)`. The generic pricing and fitting
interfaces accept a supplied discount factor directly; the bundled
BRM CLI derives it from a flat rate. A date-only valuation on the fixing
day has zero variance; use a separate intraday clock if needed.

## Run the synthetic panel

```sh
fpm run --profile release brent_spread_quotes -- fixtures/brent_brm_synthetic.csv
fpm run --profile release brent_spread_quotes -- fixtures/brent_brm_conflict_synthetic.csv
```

The first CSV row is a market header, followed by one market record and
a quote header; then one option per line (up to 4096):

```csv
asof,fixing,premium,payment,near_month,next_month,near_price,next_price,rate
2026-12-09,2026-12-29,2026-12-10,2026-12-31,2027-02,2027-03,72.30,72.65,0.04
side,strike,bid,ask
C,-0.35,0.16,0.18
P,-0.35,0.16,0.18
```

Only the Dec. 29 fixing for the Feb./Mar. 2027 pair was taken from the
official calendar. **Futures prices, option quotes and rate are synthetic.**
For live use, each panel must contain option bid and ask prices and the
two actual underlying futures prices from the same snapshot, with no
roll, units, or quote-side mixing. Official settlement marks are not
executable bid–ask quotes. This package does not fetch ICE data. See the
[ICE Report Center](https://www.ice.com/report-center) for available
reports and subscriptions; no verified synchronized real chain is
included here.

The first output record gives the common normal-vol band if one exists
and the volatility selected for the strip. Each option reports its
own band, fitted premium (USD/bbl at premium settlement), present value
in USD per contract, and the two PV deltas per barrel. Multiply deltas by
1,000 for each contract's dollar sensitivity to a $1/bbl leg move.

## Fit, diagnostics, and Fortran interfaces

- `qf_bachelier`: `normal_price(side,f,k,t,df,vol)` returns the premium,
  forward delta, gamma, and vega. Deltas for the two legs are opposite in
  sign. Greeks are not reported at zero standard deviation.
- `normal_iv` inverts a premium. Below-intrinsic prices are outside
  bounds; equality to intrinsic is the zero-volatility boundary (a
  rounded quote there need not identify economic volatility). There is
  no finite normal-model upper price bound. Time values use a tail-safe
  scaled normal formula, and inversion works in total standard deviation.
- `normal_quote_band` uses the bid/ask range for each option. A bid
  below intrinsic does not disqualify a row if its ask reaches intrinsic.
  An ask below intrinsic is flagged and kept in the inconsistency
  calculation. Crossed or negative quote bands are malformed and excluded;
  always check the valid-row count and per-row status.
- `fit_normal_quote_strip` intersects the row intervals. If they overlap,
  it selects the midpoint in volatility space. If they do not, it
  keeps the original intersection empty and reports the **minimum
  uniform per-side widening**, in dollars per barrel, needed by this
  single-vol model. The reported minimizing volatility is a diagnostic,
  not a fit within the original quotes. The tool does not edit the quotes.
- `brm_market_from_dates` in `qf_brent_spread` computes the market
  inputs, requires consecutive `YYYY-MM` contracts (including Dec./Jan.),
  and keeps the fixing and cash dates distinct.

## Verification

On the 14 synthetic quotes with a −$0.35/bbl spread, the feasible common
normal volatility band was $1.7273–$1.9319/bbl/√yr. Raising only the ATM call
bid and ask by $0.08/bbl destroyed the overlap. The minimum widening was
$0.03/bbl per side ($30 per lot); no original common band is reported.

The native formula matched **1,600** signed-strike/forward QuantLib 1.44
prices within $1.78e−15/bbl; inverse prices survived 904 informative
volatility round trips. An independent Gaussian integral checked seven
OTM tail values, and an independent minimization checked the conflicted
strip. See [verification output](../benchmarks/brent_spread.json).

To reproduce the tests, run `fpm test --profile release test_brent_spread`.
The Python cross-check uses QuantLib 1.44, NumPy, and SciPy, plus these
two compiled Fortran executables from the repository root:

```sh
fpm build --profile release
gfortran -std=f2018 -O3 -J /tmp src/qf_brent.f90 src/qf_equity.f90 \
    src/qf_bachelier.f90 tools/normal_bachelier_driver.f90 -o /tmp/normal_bachelier_driver
python tools/check_brent_spread.py /path/to/built/brent_spread_quotes /tmp/normal_bachelier_driver
```

The native build and runtime do not require Python. Linux verified;
no native Windows test.

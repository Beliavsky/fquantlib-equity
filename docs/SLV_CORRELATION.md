# Heston SLV correlation at matched European prices

This is a **qf-equity benchmark extension**, not a new QuantLib port. It
sweeps the stock–variance shock correlation through −0.6, 0 and +0.5,
**recalibrating leverage** at each value. It does not sweep correlation
while keeping the leverage surface fixed. The synthetic local-volatility
target, initial variance 0.04, mean reversion 1.7, long-run variance 0.045
and vol-of-vol 0.35 are unchanged.

The [previous experiment](SLV_EXERCISE_COMPARE.md) defines the synthetic
target and carry panels. Spot is 100; the strike strip is 93, 100, 107;
expiry is day 365 and early exercise is offered on days 91, 182 and 274.
Each carry panel is a separate scenario, not a common market for puts and
calls. The fit uses the supplied local-volatility grid, not option quotes.
The benchmark prices the corresponding Europeans on all four dates with
QuantLib 1.41's independent one-dimensional local-volatility engine.

The main outputs are European errors against that external reference,
the local-volatility exercise premium and each SLV exercise premium
(Bermudan less its own European). For each contract, the CSV also reports
the change relative to correlation −0.6. The comparison uses common seeds
at each rho. It repeats with a coarser pricing grid and an independent
particle seed, and separately doubles the calibration steps and increases the path count
at the two endpoints. All prices and price differences are per share.

## Reproduce

Build the two native executables with `fpm build --profile release`.
These benchmark scripts need Python 3.10+ and the QuantLib 1.41 Python
package, but the Fortran project itself does not. Use the paths to the
two release executables under FPM's build directory.

```sh
python tools/check_slv_correlation.py PATH_TO_SLV_EXERCISE_COMPARE
python tools/check_slv_correlation_projection.py dates PATH_TO_HESTON_SLV_CALIBRATE
python tools/check_slv_correlation_projection.py tilt PATH_TO_HESTON_SLV_CALIBRATE
python tools/check_slv_correlation_refinement.py PATH_TO_SLV_EXERCISE_COMPARE
```

- [Correlation sweep](slv_correlation_results.csv): all three strikes
  and correlations on both panels. Pricing-grid and seed movements are
  absolute; premium changes are signed.
- [European checks at the three exercise dates](slv_correlation_dates.csv):
  one finer-grid run per correlation and panel. These checks supplement
  the expiry checks; they do not establish exact replication of the full
  European surface.
- [First leverage slice sign check](slv_correlation_tilt.csv):
  for a flat local-vol target, positive correlation increases conditional
  variance at higher spot ranks and decreases the fitted leverage there.
  The sign reverses under negative correlation; the variance differences
  roughly halve when the time step is quartered. The Gaussian calculation
  is a leading-order benchmark for the actual first-step QE simulation,
  not a claim that the two transition laws coincide.
- [Calibration refinement](slv_correlation_refinement.csv): the base fit
  uses 120 steps and 65,536 particles, the refinement 240 and 81,920,
  both with 64 bins. The pricing grid is fixed for this check.

These are model sensitivities of a synthetic example, not a calibration
of a traded American option or a universal ranking. Similar vanilla
prices leave the evolution of the state conditional on earlier spot and
variance largely undetermined, and that evolution affects continuation.

## What changed

In the main fine-grid runs, the maximum European pricing error was
$0.01042 at expiry and $0.01230 across the earlier exercise dates. The
endpoint correlation change (−0.6 to +0.5) moved the put premium by
−$0.0662, −$0.1252 and −$0.1822 at strikes 93, 100 and 107. In the separate
call panel the changes were +$0.1814, +$0.1360 and +$0.0811. The ATM put
premium fell from $0.4949 to $0.3696; the ATM call premium rose from
$0.3867 to $0.5227. In both panels the results at zero correlation
fell between those at the endpoints.

The largest change in a correlation contrast across all three levels
was $0.00036 under pricing-grid refinement and $0.00352 under a seed
change. The European errors are reported separately rather than
attributed to differences in early exercise.

Increasing the calibration from 120 steps and 65,536 particles to
240 steps and 81,920 particles moved the endpoint contrasts by at most
$0.00363 per share and did not change any of their signs.

# LPP3 warm start for Heston calibration

This is a **qf-equity extension**, using the previously ported QuantLib LPP3
pricer to find parameters for a full COS fit. It neither changes the current
Fourier-based `fit_heston_prices` default nor changes Bates calibration.

## Use

```text
fpm run --profile release heston_calibrate_staged -- fixtures/heston_staged_noisy_skew.txt 3
```

The CLI accepts the existing Heston panel format, with optional timed
repetitions, and compares each requested start in all three modes.
The library interface is
`fit_heston_prices_staged(slices,start,lower,upper,mode[,max_iterations,warm_iterations])`
from `qf_heston_calibration`. The result reports the final fit, whether the
warm seed was promoted, whether it retried cold, and strip/evaluation
counts by stage.

- `heston_cal_cos`: full COS from the original start.
- `heston_cal_mixed`: warm on all training quotes, with LPP3 for strikes
  near forward on short expiries and COS for the remainder.
- `heston_cal_short`: warm on a small panel of short, near-forward quotes.
  No pricing of entire omitted expiries during approximate iterations.

Warm eligibility is maturity ≤ 0.25 years and
`abs(log(strike/forward)) <= log(1.05)`. At least two distinct maturities
are required; the short-panel mode also needs at least five rows.
Warm stages default to eight accepted optimizer iterations at most. A
floored or failed LPP3 price sends that strip to COS (only the selected
rows in the short-panel mode). The candidate must improve the complete
weighted COS training objective before it replaces the initial start.
All modes use the same full training quotes, weights, and stopping
criteria for the final fit, with Fourier fallback when COS cannot
resolve a strip. A failed warm-started final solve can retry cold. This
does not guarantee both starts converge to the same local optimum.

## Benchmark

Two synthetic panels use five calibration expiries, 55 quotes with lighter
wing weights, three fixed starts, and 22 held-out quotes (2.25 and 4 years,
including wings). One panel is clean; the strong-skew panel has deterministic
training-quote perturbations of up to $0.009/share. Both panels are generated
and evaluated with the Fourier engine; no held-out rows enter the fit. CPU
times include the warm stage, the exact promotion checks, and final
optimization. They exclude reporting and held-out repricing.

On the tested Linux workload, the short-panel stage was roughly even (1.06×)
on the clean panel and 4× on the noisy panel by median paired speedup. The
mixed version was slower on both by median paired speedup. It still had
to initialize COS for the residual wings, and the optimizer sometimes
visited expensive trial parameters. Short-panel warming did not
materially change final COS scores or Fourier holdout errors: across the
six paired starts its held-out RMSE changed by under $0.0000001/share.
This is a small synthetic study, not a general speed guarantee.

See `benchmarks/heston_staged_timing.csv` for each start, including warm
and final COS strip counts and characteristic-function evaluations.
Use `python tools/benchmark_heston_staged.py <staged-executable>` to
reproduce; optionally add `--pricer <heston_expansion_strip>` to regenerate
the fixtures. Native compilation requires no Python dependency.

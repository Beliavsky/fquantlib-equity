# Historical SPXW check of the LPP3 calibration warm start

This is an evaluation of the qf-equity staged calibration extension, not
a QuantLib port. Fortran pricing and optimizer code are unchanged from
0.149.0. The new runner applies the three existing staged modes to the
same historical train/test splits.

## Design

- Source: the same HistoricalData.net H2 2022 daily option sample as
  [the archive benchmarks](SPXW_FULL_ARCHIVE.md). The runner verifies
  the archive hash for the report and daily CSV checksums when reading.
- Select PM-settled European SPXW pairs using the existing archive
  selector: as many as six eligible expiries near the published maturity
  targets, 25 strikes per expiry. This universe is screened on quote
  availability and spread. Neither the held-out bids nor asks enter the
  parity fits or the calibration residual.
- Withhold one entire interior expiry (rank 3, zero-based). Fit forwards
  from paired training quotes, and interpolate the withheld forward in
  log-forward versus maturity using training expiries only. Use the
  same external Treasury-curve discount approximation for every method.
- Fit the OTM mids selected by these shared forwards, weighting each
  residual by the inverse half-spread with a 0.25-point floor. Test on
  the omitted expiry's OTM mids using Fourier. This is a paired comparison
  of initialization strategies, not a claim that the interpolation or
  quote midpoints are true prices.
- Match all three initial parameter vectors and bounds. All modes finish
  on the same full, weighted COS objective. CPU time includes warm-up,
  promotion, final fit, and any cold retry, but excludes data preparation
  and holdout repricing. Time ratios are COS-only / alternative; values
  below 1 mean slower. First compare paired starts, then model a full
  multistart run by summing times and selecting the converged fit with
  the lowest training error (no access to holdouts). The report separates
  pairs whose fits both converged from pairs that merely returned prices.

## Result

All 127 sessions had priceable held-out panels (25 strikes per session)
and at least one converged start per mode. The 381 matched starts and
the 127 multistart runs give the following paired results:

| Mode | Per-start median speed vs COS | Multistart median speed vs COS | Faster dates | Individually converged starts | Multistart holdout RMSE |
|---|---:|---:|---:|---:|---:|
| COS only | 1.000× | 1.000× | baseline | 368/381 | 2.1426344 |
| Mixed LPP3 + COS | 0.627× | 0.638× | 22/127 | 377/381 | 2.1426350 |
| Short-panel LPP3 | 0.941× | 0.905× | 53/127 | 378/381 | 2.1426342 |

Short-panel warming made more individual starts converge, but COS-only
already converged on every day using three starts. Out-of-sample accuracy
was effectively unchanged. The six-date serial replay and six-date
alternate expiry holdout also had no median speed gain. The synthetic
speedup did not carry over, so **keep COS-only as the default**. The JSON
reports per-start timings and convergence counts; treat extremely small
differences in holdout error as numerical, not economic.

## Reproduce

```text
fpm build --profile release
python tools/benchmark_spx_heston_staged.py ARCHIVE.zip STAGED_EXE PARITY_EXE --dates all --jobs 4 --output replay.json
python tools/test_spx_heston_staged.py
```

`STAGED_EXE` is `heston_calibrate_staged`; `PARITY_EXE` is
`european_parity_chain`. With no `--dates` the runner uses the original
six pilot dates. Use `--rank 2` for the alternate held-out expiry.
The checkpoint contains no input quotes, fitted parameters, or
strike-level output, only the archive digest and fit- and date-level
aggregates. Timing is machine- and load-dependent.

# American option price blend and fixed-point benchmark

**qf-equity validation extension, not a QuantLib port.** The blend is exactly
0.5 × Barone–Adesi–Whaley (BAW) plus 0.5 × Bjerksund–Stensland (BS).
The weight was fixed in advance; no boundary, implied volatility, or Greek
is inferred from it. The blend remains benchmark-only; existing APIs and
defaults are unchanged.

## Results

Same 272 synthetic Black–Scholes–Merton contracts as the earlier comparison:
136 calls and 136 puts, including 32 spots close to the **BAW** exercise
trigger. These probes are not asserted to bracket the exact boundary.
Strike is 100, and inputs have flat rates, continuous yields and constant
volatility. Errors are in option-price units relative to the raw
[QuantLib 1.41 fixed-point](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/qdfpamericanengine.hpp)
high-precision preset (Auto equation).

| Cohort | N | BAW RMSE | BS RMSE | Blend RMSE | BAW max | BS max | Blend max |
|---|---:|---:|---:|---:|---:|---:|---:|
| All | 272 | 0.03703 | 0.03849 | **0.02471** | 0.21799 | **0.12263** | 0.12407 |
| Calls | 136 | 0.03120 | 0.03109 | **0.01783** | 0.16440 | 0.12134 | **0.07466** |
| Puts | 136 | 0.04205 | 0.04469 | **0.03006** | 0.21799 | **0.12263** | 0.12407 |
| Near BAW trigger | 32 | **0.01399** | 0.02039 | 0.01711 | **0.04486** | 0.06452 | 0.05469 |

The blend cut overall RMSE by 33% vs BAW and 36% vs BS, but did not
improve the best observed maximum error overall. Both components
underpriced its worst case, a two-year put at spot 70, rate 2.5%,
zero dividend yield and volatility 30%: 31.48252 and 31.48965
versus 31.61016 using fixed point. Averaging cannot remove shared bias.

### Exercise and reference checks

- BAW, BS and the blend respect the immediate-exercise lower bound on
  these cases. This is not the same as correctly identifying when to
  exercise.
- 36 in-the-money rows had baseline FD within 1e-8 of intrinsic; QdFp
  high-precision and accurate prices were also within 1e-6 and 4e-5 of
  intrinsic, respectively. Four of those rows (259, 263, 267, 271;
  data-row indices start at 1) had blend premiums above 1e-8; the largest
  was 7.46e-5. All four remained at intrinsic on both finer FD grids.
  BAW caused the four premiums; BS had none in this numerical consensus
  group. Do not use the blend as an exercise decision rule.
- The QdFp presets differed by at most 3.16e-5 over all 272 contracts.
  Neither is an exact oracle: recorded maximum raw shortfalls below
  intrinsic were 2.95e-5 (accurate) and 5.35e-7 (high precision). The
  benchmark reports those shortfalls and does not silently clamp the
  references. Independently, the high-precision values for the 40
  no-dividend calls matched analytic European prices to 4.3e-14.
- All 272 rows use a concentrated FD grid of 1024 space × 1536 time
  steps as an independent check. The eight largest FD/high-precision
  disagreements and eight largest preset disagreements, plus the four
  blend exercise flags (20 distinct rows), were repeated at 2048×3072
  and 4096×6144. On these rows the worst FD discrepancy fell from
  0.002079 to 0.001075 to 0.000549. These are observed grid differences,
  not certified error bounds.

### Speed

Representative Linux CPU microseconds per price. The native blend
evaluates both formulas, so it costs roughly their sum. QuantLib times
below include Python-binding dispatch but exclude option/setup costs
and force recalculation rather than reading cached prices. The timings
do not predict the exact performance of a hypothetical native port.

| Cohort | Native BAW | Native BS | Native blend | QdFp accurate | QdFp high precision |
|---|---:|---:|---:|---:|---:|
| All | 0.46 | 0.38 | 0.85 | 158 | 4800 |
| Calls | 0.38 | 0.28 | 0.64 | 133 | 3831 |
| Puts | 0.49 | 0.44 | 0.92 | 192 | 5797 |
| Near BAW trigger | 0.53 | 0.30 | 0.92 | 191 | 6082 |

For fast batch prices this blend is worth considering when aggregate
error matters more than boundary accuracy. For a future direct port,
the accurate QdFp preset looks like the better first target on this
panel: nearly the same prices as high precision at about 1/30 the
observed cost. That would be a separate milestone.

## Reproduce

Run from the source root. The Fortran benchmark uses the included
fixture and does not depend on Python or QuantLib at runtime.

```sh
fpm run american_qdfp_benchmark --profile release
```

Generate the fixture with the Python bindings for QuantLib **1.41**:

```sh
python tools/generate_qdfp_fixture.py fixtures/american_approx_quantlib_141.csv fixtures/american_qdfp_quantlib_141.csv
```

Append `--timing` to also time the two reference presets. Both timings
and strict opposite-sign counts for roundoff-level errors can vary across
systems; compare price-level differences with a tolerance.

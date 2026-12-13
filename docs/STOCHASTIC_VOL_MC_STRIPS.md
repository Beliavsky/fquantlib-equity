# Shared-path Heston and Bates Bermudan Monte Carlo strips

This is a **qf-equity extension**, not a new QuantLib port.
Use `heston_bermudan_mc_strip` from `qf_heston_lsm` or
`bates_bermudan_mc_strip` from `qf_bates_lsm`. The first and third
arguments are equal-length arrays of rights and strikes. All contracts
share the rest of the input, including spot, expiry, rate and yield,
model parameters, exercise dates, and simulation settings. The
result array follows input order. Calls, puts, repeated strikes, and
repeated contracts are supported. An invalid right or strike returns
an invalid status just for that row.

The engine simulates one training panel and streams the held-out paths
once. Each contract fits its own exercise policy, gets its own payoff,
exercise fraction, standard error and optional terminal-stock control.
Exercise decisions or stopping boundaries are not imposed across
strikes. Memory is one shared training panel plus one small policy per
contract and exercise date. There is no held-out path panel. The scalar
APIs still use the same algorithm with one contract.

The flat constant-variance, no-jump shortcut and the no-cash
expiry-only route continue to use the scalar engines per contract and
do not get the same speedup. Cash schedule and curve handling is the
same as for scalar Bermudan Monte Carlo. The terminal-stock control
does not support positive cash dividends.

## CLI

```sh
fpm run --profile release --target sv_bermudan_strip -- 100 1 .05 .06 .035 1.4 .05 .50 -.65 --exercise=.23 --exercise=.50 --exercise=.74 --contract=C:95 --contract=P:95 --contract=C:105 --contract=P:105 --bates=.85:-.11:.20 --stock-control
```

The nine positional fields are spot, maturity in years, rate, yield,
initial variance, mean reversion, long-run variance, vol-of-vol, and
spot/variance correlation. Omit `--bates=INTENSITY:LOG_MEAN:LOG_SD`
for Heston. Use one `--contract=C:STRIKE` or `--contract=P:STRIKE`
per row and one `--exercise=TIME` per early decision, ordered by time.
Expiry is automatic. `--train`, `--price`, `--steps`, and `--seed`
have the same defaults as the scalar commands. Dated curve and cash
flags, including the pre/post-cash convention, are also accepted.
CSV rows share the same paths, so their sampling errors are correlated.
Do not combine their individual standard errors as though independent.

## Verification

`test_sv_mc_strip` tests exact scalar equality including diagnostics
with controls and cash/dated curves, duplicates, permutations,
immediate exercise, invalid contract isolation, and shortcut branches.
The script below times end-to-end CLI calls and compares every
printed price and diagnostic at the same seed. On Linux it also reports
the maximum observed per-child VmHWM from procfs; RSS includes process
startup and cannot resolve small policy-storage differences.

```sh
python tools/benchmark_sv_mc_strip.py path/to/sv_bermudan_strip path/to/heston_bermudan path/to/bates_bermudan
```

### Measured on Linux

Median wall time over three repeated runs, GNU Fortran release build,
seed 21, 4,096 training paths, 8,192 pricing paths, 64 nominal steps and
the stock control enabled. Each strike is priced as both a call and a
put, so 50 contracts means 25 distinct strikes. All 140 contract rows
matched the scalar CLI exactly.

| Model | Contracts | Sequential | Strip | Speedup | Sequential / strip peak RSS |
|---|---:|---:|---:|---:|---:|
| Heston | 20 | 1.942 s | 0.142 s | 13.7x | 2,104 / 2,144 KiB |
| Heston | 50 | 4.741 s | 0.153 s | 31.1x | 2,128 / 2,160 KiB |
| Bates | 20 | 1.966 s | 0.132 s | 14.9x | 2,128 / 2,132 KiB |
| Bates | 50 | 4.664 s | 0.138 s | 33.8x | 2,124 / 2,160 KiB |

The sequential RSS is the peak among its child runs, not their sum.
The speedup includes avoiding separate process startup for each
contract. Larger samples or more exercise dates can change the
timing and memory costs.

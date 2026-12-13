# Bates Bermudan options with time-varying jump arrivals

**qf-equity extension, not a QuantLib port.** The European
[Bates deterministic-intensity ports](BATES_DET_JUMP.md) require only the
total arrival mass. Bermudan pricing needs the arrival mass on each
interval. This release supports normal log jumps. The double-exponential
deterministic-intensity engine remains European-only.

## CLI

```text
fpm run --profile release bates_bermudan -- P 100 100 1 .06 .06 .04 1.3 .04 0 -.65 4 -.12 .18 .5 --jump-intensity=4:.3 --stock-control --train=65536 --price=262144
```

With `--jump-intensity=MEAN_REVERSION:LONG_RUN`, the positional
`lambda` is the **initial** annual intensity. Without the flag, it is
the flat annual intensity as before. Exercise times and jump intensity
use the pricer's calendar-time year fractions. Deterministic cash dates
split the jump clock as well: the elapsed interval's jump occurs before
the cash is subtracted, and the pre/post-cash exercise convention is unchanged.

## Fortran API

Import `bates_jump_intensity` from `qf_bates_lsm` (also available in
`qf_bates`). Set the trailing optional keyword
`jump_intensity=bates_jump_intensity(initial,mean_reversion,long_run)`
on `bates_bermudan_mc`, `bates_bermudan_mc_strip`, or
`bates_bermudan_mc_position`. This overrides only the intensity in
`bates_jumps`, not its log-jump mean or standard deviation. Flat
profiles use the original constant-intensity code, including when mean
reversion is zero. `bates_interval_intensity(first,last,profile)`
returns the integrated expected count, or NaN for invalid input.

At each event the Poisson arrival mean is
`mass = integral(first:last, lambda(t) dt)`, with
`lambda(t) = long_run + (initial-long_run)*exp(-mean_reversion*t)`.
Conditional on the arrival count `N`, the aggregate log jump is
`N*mu + sqrt(N)*sd*Z - mass*(exp(mu+sd**2/2)-1)`. The same mass
drives arrivals and the risk-neutral drift. The clock is evaluated as a
shifted integral, avoiding subtraction of nearly equal cumulative
intensities. With no exercise or cash between today and expiry, the
existing European Monte Carlo path uses the maturity-average intensity.
This shortcut is exact for the jump component; it does not eliminate
any existing Heston simulation discretization error.

## Verification and scope

`benchmarks/bates_det_jump_bermudan.csv` compares the Fortran CLI against
Poisson sums and normal quadrature for three strikes, both option sides,
and two intensity profiles. In the paired example the profiles have the
same one-year expected count (1.2081), but by midyear expect 0.9498 and
0.4792 jumps. European values agree, while single-midyear-exercise
premiums differ: at strike 100, the put premium is $0.1622 versus
$0.0818, and the call premium is $0.0684 versus $0.0133. Across all
12 comparisons the CLI differed from quadrature by at most $0.033/share.
Reproduce it with SciPy (not a native dependency):

```text
python tools/check_bates_det_jump_bermudan.py <path-to-bates_bermudan>
```

Longstaff–Schwartz results retain both sampling noise and exercise-policy
error. The printed confidence interval is conditional on the trained
policy; it does not measure model, time-discretization, or policy error.
Existing limits on Monte Carlo paths, Poisson count mass, and jump mark
sizes are unchanged. The default is still a constant arrival rate.

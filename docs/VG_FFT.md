# FFT Variance Gamma

This is a **targeted QuantLib 1.44 port** of the
[experimental Variance Gamma transform](https://github.com/lballabio/QuantLib/blob/v1.44/ql/experimental/variancegamma/fftvariancegammaengine.cpp)
and [shared Carr–Madan FFT](https://github.com/lballabio/QuantLib/blob/v1.44/ql/experimental/variancegamma/fftengine.cpp).
It prices European puts and calls on one expiry. It is not an early-exercise
engine, and it does not model discrete dividends. It uses deterministic
discount factors from valuation to expiry, including those obtained from
nonflat funding and continuous dividend-yield curves. Native Fortran;
no FFT library or external runtime dependency.

## Interfaces

Use `qf_vg_fft` and `vg_parameters(sigma,nu,theta)` /
`vg_result` from `qf_variance_gamma`.

- `call variance_gamma_fft_strip(side,s,k,t,r,q,model,out,info,price_tol)`
  accepts flat continuously compounded rates.
- `call variance_gamma_fft_discount_strip(side,s,k,t,df,qdf,model,out,info,price_tol)`
  accepts the risk-free and dividend discount factors.
- `call variance_gamma_fft_grid(side,s,k,t,df,qdf,model,spacing,n,out)`
  is a fixed-grid research interface. It skips the cross-grid error check
  and never falls back. `qf_ok` here means the transform ran, not that its
  premiums are suitable for use. Raw output can violate price bounds.

Use aligned side/strike arrays (1 = call, -1 = put), up to 4096 rows in
input order; repeated or unsorted strikes are fine. `out` has one result
per strike, and invalid rows are marked individually when the shared
market is valid. `price_tol` is absolute, per share, default 0.001.
The returned price error is an estimate, not a certified error bound.
For a fallback, inspect the underlying quadrature status as well: the
fallback itself can report no convergence, including when its error estimate
misses the requested tolerance.

| `info%route` | Meaning |
| --- | --- |
| 0 `vg_fft_used` | All valid rows satisfied the FFT checks |
| 1 `vg_fft_degenerate` | Boundary or small-clock case delegated to existing quadrature/limits |
| 2 `vg_fft_moment` | Damped moment unavailable or too close to zero; use quadrature |
| 3 `vg_fft_grid_error` | FFT grid outside supported range or accuracy/bounds check failed; use quadrature |
| 4 `vg_fft_bad_input` | Invalid shared input or no valid rows |

`info%transforms` counts work attempted, including grids tried before a fallback.
`vg_result%evaluations` keeps its quadrature meaning and is zero for the FFT.
Ordinary `variance_gamma_price` and `variance_gamma_strip` are unchanged;
quadrature remains the default.

## Numerics

The implementation prices the call transform with damping **alpha = 1.25**,
QuantLib's Simpson weights, strike-space linear interpolation, and put–call
parity. It centers the log-strike grid on the forward to make the
algorithm invariant to price units. The normalized grid works with
`log(K/F)`; the output is scaled by spot times the dividend discount.
The fixed-grid comparison sets the forward to one so the same nodes
can be compared directly to QuantLib's absolute log-strike grid.

Let `D(p) = 1 - nu*(theta*p + 0.5*sigma**2*p**2)`. A risk-neutral VG
spot needs `D(1) > 0`, but this contour also needs `D(2.25) > 0`.
The guarded path sends requests with `D(2.25) <= 1e-6` straight to
quadrature. Do not interpret finite outputs on an inadmissible contour
as prices. For example, at sigma = .40, nu = 1.5, theta = .25,
`D(1) = .505` but `D(2.25) = -.45125`.

The guarded path runs grids (4096, .004), (8192, .004), (16384, .002).
The first change widens the log-price range at the same frequency
cutoff; the second increases the frequency cutoff while holding the wider
range fixed. The error indicator is twice the sum of the successive
absolute price changes plus a roundoff allowance. It checks basic price
bounds without clipping material violations. If any requested valid row
fails the checks, pass the whole strip to the existing shared quadrature.
This is a convergence screen, not a proof against aliasing or
interpolation bias; particularly short expiries with non-smooth prices
are difficult. There is no automatic tuning of the damping contour.

## Run and reproduce

```sh
fpm run --profile release vg_fft_strip < fixtures/vg_fft_demo.txt
fpm test --profile release test_vg_fft
# Against a compiled vg_fft_strip executable; Python dependencies for this check only:
python tools/check_vg_fft.py /path/to/vg_fft_strip
```

Each CLI batch begins with
`count reps method grid_size spot time rate_df yield_df sigma nu theta control`,
then `count` lines with side and strike. For method 0, control is the absolute
price tolerance, method 1 is quadrature at the same tolerance, and method 2
uses control for log-strike spacing and grid_size for the radix-two grid.
The output includes route, transform count, CPU seconds per strip, and
per-option status, price, error estimate, and quadrature evaluation count.
Do not use CLI benchmark repetitions in production.

## Linux reference and timings

The fixed-grid port matched 684 QuantLib 1.44 premiums to within
2.31e-13 per unit of forward. Independent tilted-gamma integration
checked another 108 prices, with a maximum guarded error of
0.00053 per share. On a separate 240-strip seeded stress grid with a
one-cent target, 195 strips used the transform, 36 fell back after
grid checks, and 9 skipped it because of the required moment. The
largest accepted difference from tight quadrature was $0.00251.

Matched **maximum error budget** of $0.01 per share versus tight
quadrature; timings in milliseconds per full strip (Linux, one
thread, including refinements and any fallback, excluding CSV I/O).
Both methods were within the budget. The quadrature result was
usually more accurate than the budget required.

| Days | Contracts | Guarded FFT | Quadrature | Guard route |
| ---: | ---: | ---: | ---: | --- |
| 1 | 802 | 18.09 | 18.09 | Fallback |
| 30 | 202 | 2.03 | 2.61 | FFT |
| 30 | 802 | 11.92 | 11.47 | Fallback |
| 365 | 42 | 1.85 | 0.58 | FFT |
| 365 | 802 | 2.08 | 11.79 | FFT |
| 730 | 802 | 2.43 | 14.20 | FFT |

At a $0.001/per-share budget, the guarded routine fell back on all
strips in the timing panel. The unchecked fixed grid was quicker on
some strips but missed the tight budget on the denser one-day strips.
Keep quadrature as the default, especially for sparse panels or near
expiry. Results and complete timings are in
[benchmarks/vg_fft.json](../benchmarks/vg_fft.json).
Windows was not natively tested.

# Same-grid Heston–Hull–White Greeks

The three-factor finite-difference pricer supports `greeks=.true.` on all four
entry points: `heston_hw_fd_price`, `heston_hw_fd_price_strip`,
`heston_hw_fd_dated_price`, and `heston_hw_fd_dated_strip`.
This works for European, Bermudan, and American calls and puts, including
dated rate/yield curves and scheduled cash dividends.

```fortran
call heston_hw_fd_dated_strip(qf_call, spot, strikes, expiry, rates, yields, &
    heston, hw, stock_rate_corr, results, greeks=.true.)
! results(:)%price, %delta, %gamma, %initial_vol_vega, %greeks_status
```

- **Targeted QuantLib 1.44 port:** Delta and gamma use the symmetric 1% spot
  bump in `FdHestonHullWhiteVanillaEngine`, sampling the same solved grid
  for both bumps. The native grid, interpolation and cash-event rules are
  retained. Gamma is per unit of spot squared; the spot bump is fixed.
- **qf-equity extension:** Initial-volatility vega is
  `dPrice/d(sqrt(v0))`, holding long-run variance, vol-of-vol, curves and
  the other inputs fixed. It differentiates the same price interpolation
  in initial variance and multiplies by `2*sqrt(v0)`. Multiply the result
  by 0.01 for a one-percentage-point quote. This is not Black implied-vol
  vega, nor the result of bumping all model volatilities. A vega of zero
  at `v0=0` follows from the finite-grid interpolation in variance.
- No additional rollback for any of these Greeks. Without active cash,
  a strip still shares a grid across strikes for each option side. Fixed
  dollar cash breaks spot/strike homogeneity; these strips still solve
  one grid per strike, as in the price-only implementation.
- `status` continues to describe the price. When Greeks are requested,
  `greeks_status=qf_ok` means the samples were computed, not that smooth
  derivatives have been certified. `qf_no_convergence` with a good price
  means a spot bump fell outside the supported interior; the three
  Greek fields stay NaN. If expiry is today, the status is `qf_expired`,
  vega is zero, and delta and gamma follow the intrinsic payoff away from
  the strike; both are NaN at the strike. With Greeks disabled or for an
  invalid price the Greek fields are NaN.
- An immediate exercise floor is applied at each spot sample. Vega is
  zero when that floor strictly raises the interpolated price. At an
  exercise/expiry kink, or if a bump straddles an exercise boundary,
  delta and gamma represent the stated bump convention, not pointwise
  derivatives. Vega uses the derivative of the locally selected variance
  interpolation stencil. Repeat fine-grid checks before using sensitivities
  near decisions or ex-dates.

Demo: `fpm run --profile release heston_hw_fd_greeks_demo`.

Upstream reference: [QuantLib 1.44 finite-difference engine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/fdhestonhullwhitevanillaengine.cpp).
See the project notices and license for the existing three-factor solver.

## Cash-dividend sensitivity check

In a synthetic constant-equity-volatility case, spot is $100, the call strike is
$99, expiry is in 45 days, and the single Bermudan decision falls on tomorrow's
$12 ex-date. Benchmark the same 1% spot bumps against an independent conditional
Gaussian integration, and the vega against a symmetric 0.02-volatility-point
bump of that integration.

| Exercise allowed | Delta, coarse / fine | Gamma, coarse / fine | Vega per volatility point, coarse / fine |
|---|---:|---:|---:|
| Before the drop | 0.787962 / 0.785269 | 0.245100 / 0.245606 | $0.018619 / $0.018044 |
| After the drop | 0.057852 / 0.057779 | 0.018274 / 0.018422 | $0.035517 / $0.035469 |

The fine-grid pre-drop delta and gamma differ from the integration by 0.00047
and 0.00062, respectively. The associated vega differs by $0.00014 per point.
The former exercise convention is not interchangeable with the latter.
The coarser-to-finer change is larger for the pre-drop contract in all three
Greeks. These are spot bump sensitivities on specific grids, not error
bounds for other contracts.

The native tests also cover Greek parity, homogeneity, immediate American
exercise, the expiry kink, and the valid-price/unsupported-Greeks case.
In a stochastic-variance European check with independent rate shocks,
initial-volatility vega was $0.23530 per point on the grid and $0.23517
from the independent Fourier price engine.

## Benchmark summary

The two native grids use (stock, variance, rate, time) node counts
(129, 37, 21, 96) and (241, 51, 27, 170) before event alignment.
Fine-grid maximum absolute differences:

| Reference | Contracts | Price | Delta | Gamma | Vega per vol point |
|---|---:|---:|---:|---:|---:|
| QuantLib 1.44, no cash, European/Bermudan/American | 18 | $0.006352 | 0.000299 | 0.0000211 | Not provided |
| Independent Gaussian, six-month cash decision | 4 | $0.004551 | 0.0000813 | 0.0000143 | $0.000274 |
| Independent Gaussian, next-day cash decision | 4 | $0.000580 | 0.000471 | 0.000617 | $0.000141 |

QuantLib used a separate (175, 45, 24, 150) grid, two damping steps, and
no control variate; refinement need not
reduce the gap against a fixed different reference grid. The
[benchmark JSON](../benchmarks/heston_hw_fd_greeks.json) includes both native
grids and each reference. Cash cases do not use the upstream cash engine
because of the terminal-cash discrepancy explained in [the cash notes](HESTON_HW_FD_CASH.md).

To reproduce, compile `tools/verify_heston_hw_fd_greeks.f90` against the FPM
library and call `python tools/compare_heston_hw_fd_greeks.py --executable ./bench_greeks`
with QuantLib 1.44 and SciPy installed. Neither is required to build or run
the Fortran library.

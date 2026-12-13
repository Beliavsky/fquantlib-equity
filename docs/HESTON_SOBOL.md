# Scrambled Sobol and Brownian bridge for Heston European strips

**Targeted QuantLib 1.44 port** of
[Burley2020SobolRsg](https://github.com/lballabio/QuantLib/blob/v1.44/ql/math/randomnumbers/burley2020sobolrsg.cpp)
and the [Steps ordering of the Brownian generator](https://github.com/lballabio/QuantLib/blob/v1.44/ql/models/marketmodels/browniangenerators/sobolbrowniangenerator.cpp).
The shared-strike Heston comparison is a **qf-equity extension** using
the existing Andersen QE-M transition (not a new Heston model).
No external library or random-number package is required at runtime.
See [attribution](../licenses/quantlib-sobol.txt).

## Use

```sh
fpm run --profile release heston_sobol_strip < fixtures/heston_sobol_demo.txt
fpm test --profile release test_heston_sobol
```

Each batch has one header:

```text
count paths_per_replicate steps replicates seed method spot years rate yield v0 kappa theta vol_of_vol rho
```

Then give `count` rows with side (1 call, -1 put) and strike.
Methods are 0 = Philox, 1 = scrambled Sobol without the bridge,
2 = scrambled Sobol with the bridge. Pricing shares the terminal stock
path across all requested strikes and gives a standard error from the
replicate estimates. The CLI also prints the analytic/COS Heston
reference and timed CPU seconds (excluding reference pricing and I/O).
Philox remains the unchanged default in existing pricing APIs.

The pure native interface is
`qf_heston_rqmc:heston_mc_shared_strip(side,s,k,t,r,q,m,paths,steps,reps,seed,mode,out[,replicate_prices])`.
The optional output matrix is (contract, replicate).
This first integration supports **European-only vanilla**, flat rate and
continuous yield, no cash dividends, and up to 256 equal time steps
or 512 Sobol dimensions. At least two replicates are required.
Sobol uses complete power-of-two batches per replicate. The nonzero
unsigned 32-bit seed specifies the first scramble, and each replicate
uses a separately seeded scramble. A zero scramble seed is rejected
because QuantLib treats it as an auto-seed. Existing random streams and
early-exercise engines are unchanged.

## Method and verification

- The implementation fixes QuantLib's JoeKuoD7 direction table (first 512
  dimensions) and reproduces its input-index permutation, coordinate
  scrambles, first MT19937 words, and half-unit open-interval mapping.
  All modular arithmetic avoids relying on signed overflows. A byte
  lookup accelerates random access; a point is indexed without traversing
  earlier points. Reproduce the table with
  `python tools/generate_sobol_directions.py` (QuantLib 1.44).
- The bridge first places the Brownian endpoint, then fills intermediate
  dates using the pinned QuantLib bridge order. Steps ordering interleaves
  the two factors in the bridge column order. The normal inverse uses the
  package's existing Acklam/Halley routine. The bridge maps independent
  Gaussian factors; the existing QE-M update applies the Heston structure
  exactly as it does for Philox. Simulation stays in normal coordinates
  for both variance branches.
- In the benchmark all methods use the *same* resolution and QE-M
  discretization within each scenario. A separate refined-step bridge
  check is included. Changing the sampler reduces sampling error, not
  QE-M time-step bias. The reported standard error is derived across
  independent replicate means, not by treating points inside one
  scrambled net as independent observations.
- The Python verification checks compiled QuantLib word equality, compares
  bridge increments against QuantLib BrownianBridge using SciPy's inverse
  normal, and times the full native strips:
  `python tools/check_heston_sobol.py /path/to/heston_sobol_strip /path/to/sobol_words_driver`.
  The driver is `tools/sobol_words_driver.f90`; compile it with
  `src/qf_brent.f90`, `src/qf_equity.f90`, `src/qf_sobol_directions.f90`,
  and `src/qf_sobol_bridge.f90`, in that order.

### Linux benchmark: 42 prices per strip

Synthetic Heston parameters, not calibrated to market data.
Sixteen replicates with 8,192 paths each for both Sobol variants, and
independently seeded Philox replicates given as close to the bridge
CPU time as feasible. Dollar estimates are per share of a $100 spot.
The table reports root-mean-square standard errors across contracts,
not a claim that any one contract's error fell by the same factor.

| Panel | Bridge CPU | Matched Philox CPU | Bridge strip SE | Philox strip SE | Philox/bridge OTM SE |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 year, 32 QE-M steps | 0.703 s | 0.757 s | $0.00390 | $0.02312 | 3.90x |
| 1 year, high vol-of-vol, 48 steps | 0.988 s | 1.015 s | $0.00855 | $0.01878 | 2.67x |
| 30 days, 24 steps | 0.523 s | 0.533 s | $0.00022 | $0.00751 | 12.52x |

The full-strip one-year ratios are 5.9x and 2.2x respectively. Gains
are smaller on the high-vol-of-vol panel with many QE exponential/
zero-atom transitions. On all three panels, the bridge reduced replicate
sampling error versus chronological Sobol at the same number of paths.
The high-vol-of-vol base bridge run differed from COS by 0.58¢ RMS;
its doubled-step confirmation differed by 1.26¢ RMS with another set
of scrambles. That is a noisy two-grid comparison, not evidence of
growing bias or a guarantee of sub-cent accuracy.

The validation matched **181,436** scrambled 32-bit words to QuantLib
exactly and **19,688** Gaussian bridge increments within 1.1e−14.
See [benchmark output](../benchmarks/heston_sobol.json) for actual
matched-time budgets, raw error versus COS, OTM and all-strike SEs,
and the doubled-step pass. Windows was not natively tested.

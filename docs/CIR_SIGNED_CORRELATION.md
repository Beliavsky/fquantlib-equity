# Independent signed-correlation CIR check

This is a **qf-equity validation extension**, not a new QuantLib port
or a change to the native solver. It benchmarks the European CIR side
of the [same-curve CIR/Hull–White comparison](CIR_HW_COMPARE.md).
The CIR and Hull–White prices use the same exact CIR discount curve.
Hull–White's rate volatility matches the variance of the rate integral
under the expiry-forward measure, which is not a match of total equity
variance at signed correlation.

## Independent reference

Write `x = log(S)` and transform in `x` first. For a complex power
`z`, the discounted stock moment separates into the known constant
equity contribution and a complex-valued function `g(t,r)` with
initial value one. The remaining one-dimensional generator is

```text
0.5 eta^2 r * g_rr
+ [kappa (theta - r) + z rho sigma eta sqrt(r)] * g_r
+ (z - 1) r * g .
```

This removes both the stock mesh and the split two-dimensional
rollback used by the Fortran pricer. The Python reference solves
independent tridiagonal systems using Crank–Nicolson, a differently
spaced rate mesh, and cubically interpolated rate modes. Then it
uses [damped Fourier inversion](https://engineering.nyu.edu/sites/default/files/2018-08/CarrMadan2_0.pdf)
to price calls at every strike from the same set of modes, and parity
for puts. At zero rates, diffusion and its covariance vanish; the
reference uses inward drift. The upper rate cap is moved as part of
the reference check.

Checks include the zero-order (bond) and first-order (prepaid
stock) moments at every correlation, exact zero-correlation
Fourier inversion, and comparison against a coarser reference
with different rate and Fourier meshes, time step, damping,
and rate cap. The coarse–fine difference is a convergence check,
not a rigorous bound on discretization error.
There is no exercise, cash dividend, local volatility, or market
calibration in this benchmark.

## Reproduce

With SciPy, NumPy and mpmath installed:

```sh
fpm build --profile release
python tools/check_cir_signed_fourier.py PATH_TO_CIR_HW_COMPARE
```

Two synthetic panels are included: a two-year Feller case (zero rates
are inaccessible from a positive initial rate) and a seven-year
non-Feller case (zero can be reached). Both use correlation −0.6,
0 and +0.6; each correlation has five European strikes. The
reported price differences are per share.

## What the extra wing strike shows

In the seven-year panel, the ATM comparison alone is misleading.
At correlation +0.6 the forward-strike call differs by less than a
cent, but the call struck at 1.60 times the forward costs about $0.88
more under CIR. At correlation −0.6 the CIR premium is roughly $0.52
at the forward and $0.57 at 1.60 times the forward. These differences
are specific to the synthetic model parameters, not general price bounds.

A supplementary check moved the rate cap to 1.48 and used 450 rate
intervals, 550 time steps, 360 Fourier intervals up to 32 with damping
0.6. For correlation −0.6 this gave CIR prices 18.59568 (ATM) and
6.02959 (1.60 times the forward); for +0.6 they were 24.34146 and
12.12283. The matching Hull–White values were 18.07391/5.45537 and
24.33416/11.24505 respectively. This is another discretization check;
no results here imply a ranking for American or Bermudan options.

The [full benchmark table](cir_signed_correlation_checks.csv) includes
all 30 native/reference prices and the refinement differences.

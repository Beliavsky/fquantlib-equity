# Lifted rough Heston

`qf_lifted_heston` implements the rough Heston model of El Euch and
Rosenbaum (2019) in the multi-factor Markov ("lifted") form of Abi Jaber
(2019):

    dS/S = (r − q) dt + √V dB,   d⟨B, W⟩ = ρ dt,
    V_t = g0(t) + Σᵢ cᵢ Uᵢ,   dUᵢ = (−xᵢUᵢ − λV) dt + ν√V dW,   Uᵢ(0) = 0,
    g0(t) = v0 + λθ ∫₀ᵗ K,   K(t) = Σᵢ cᵢ e^{−xᵢt}.

- **The lift.** It approximates V = v0 + ∫K(t − s)[λ(θ − V)ds + ν√V dW],
  with the rough kernel t^{H−½}/Γ(H + ½) as a sum of exponentials. The
  factors (cᵢ, xᵢ) come from `qf_rough_kernel`, shared with
  [quadratic rough Heston](QRHESTON.md) and [rough Bergomi](RBERGOMI.md)
  (12 factors by default).
- **H = ½ is Heston.** The model then has one factor (c = 1, x = 0) and is
  the Heston model exactly, with κ = λ and σ = ν.
- **No Monte Carlo.** The model is affine, so SPX options, VIX futures and
  VIX options all come from Fourier transforms. Prices are deterministic,
  and so is the joint fit.

Parameters: `lrh_parameters(rho, h, nu, lambda, theta, v0, factors=12)`.

## The transform

For complex p and a starting vector ψ(0),

    ln E[exp(p ln(S_T/F_T) + ψ(0)·U_T)] = ∫₀ᵀ g0(T − τ) R(ψ(τ)) dτ,
    ψᵢ′ = −xᵢψᵢ + cᵢ R(ψ),
    R = (p² − p)/2 + (ρνp − λ)S + ν²S²/2,   S = Σᵢ ψᵢ.

The fast factors (rates up to 2000 a year) make this system stiff.

- **Integrator.** ETDRK4 (Cox and Matthews, 2002) integrates each decay
  e^{−xᵢt} exactly against its forcing cᵢR, so the fast rates set no step
  size. Its coefficients are contour means (Kassam and Trefethen, 2005), so
  small xh is stable too.
- **Why not simpler schemes.** Plain RK4 needed thousands of steps per
  transform. The integrating-factor (Lawson) form of RK4 avoids those, but
  weights the forcing of a fast factor by h/6 instead of 1/x. That made the
  first moment wrong by 2e−5; ETDRK4 brought it to 1.5e−6.
- **Adaptive steps.** A high COS term of VIX starts ψ at a large imaginary
  value. S then decays like 1/(ν²Σc·τ), a fast transient at the start. Each
  step is the largest T/(n·2ʲ) that resolves R at the current S, so steps
  grow geometrically through the transient. The ETDRK4 coefficients are
  computed once for each j.

## SPX options

The Lewis formula,

    C = df·(F − √(FK)/π ∫₀^∞ Re(e^{iuk} φ(u − i/2))/(u² + ¼) du),   k = ln(F/K),

by Gauss–Legendre on 32 panels graded toward u = 0, up to u = 15/√w for
total variance w (the integrand is then below e^{−100}). Puts come by parity,
which is exact.

## VIX

E[V_{T+s} | F_T] is affine in U_T, so VIX² at expiry is too:

    VIX_T² = α_T + β·U_T,

with β and α_T from linear ODEs (`lrh_vix_affine`).

- **Transform.** L = β·U_T has the transform above with p = 0 and
  ψ(0) = iωβ (complex) or −sβ (real).
- **Futures** use the Laplace identity

      E[VIX] = π^{−½} ∫₀^∞ E[X e^{−sX}] s^{−½} ds,   X = VIX_T²,

  with E[X e^{−sX}] = e^{−sα_T + Λ(s)}(α_T − Λ′(s)), where Λ(s) =
  ln E e^{−sβ·U_T}. The real arguments make the transform smooth. Λ′ is
  exact, from one complex-step evaluation Λ(s + iε). In y = ln(s·E[X]) the
  integrand decays at both ends and is analytic in a strip of half-width π/2.
  So the trapezoid rule with step 0.3 converges geometrically: about 170
  transforms, against 2048 for COS.
  - **Accuracy.** Against the exact Heston future (H = ½): 1e−10 at 0.05
    years, 5e−8 at 0.25 and 7e−7 at 1.
  - **The first version** used (1 − E e^{−sX})s^{−3/2}, whose integrand does
    not decay at the upper end. There the trapezoid rule is only second
    order: 5e−5 off.
- **Options: density.** A cosine (COS) expansion on [a, b] gives the
  density of L. The
  range is the mean ± 12 standard deviations (from the cumulants), cut at
  −α_T, where VIX = 0. Terms are added until 16 in a row have |φ| < 1e−10,
  up to 2048.
- **Payoffs.** The payoffs of VIX = √(α_T + L) are integrated in v = VIX by
  Gauss–Legendre, on panels equally spaced in L with breakpoints at the
  strikes. The cosine sum uses Clenshaw's recurrence.
- **Parity.** Puts come from parity on the strip's own (COS) future, so
  parity is exact. That future differs from `lrh_vix_future`'s by the COS
  error.
- **COS accuracy.** The COS error is about 1e−5 relative, and comes from the
  truncated coefficients. The Heston density is singular at its lower end
  when the Feller condition fails, and its coefficients then decay only like
  a power; the rough density's decay faster.

```fortran
type(lrh_parameters) :: m
m = lrh_parameters(rho=-0.7_dp, h=0.1_dp, nu=0.3_dp, lambda=0.3_dp, theta=0.04_dp, v0=0.03_dp)
f = lrh_vix_future(m, 0.1_dp)                              ! f%future, f%expected_square
call lrh_vix_option_strip(side, m, strike, 0.1_dp, r, o)   ! present values
call lrh_price_strip(side, spot, strike, t, r, q, m, out)  ! SPX
```

## Joint SPX + VIX fit

`fit_lrh_spx_vix(spx, futures_maturity, futures_price, vix, start, lower,
upper, weights, max_iterations)` in `qf_vix_joint` fits six parameters
(ρ, H, ν, λ, θ, v0); ν, λ, θ and v0 move on a log scale. There is no Monte
Carlo, so the fit is deterministic. The CLI mode is `lheston`:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- lheston < fixtures/vix_joint_skewed_lheston.txt
```

H may reach ½, where the model switches to its one-factor Heston form.

On the skewed market of [VIX_JOINT.md](VIX_JOINT.md) (24 minutes on a
heavily loaded machine):

| fit | ρ | H | ν | λ | θ | v0 | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|---|---|---|---|
| SPX only | −0.700 | 0.5* | 0.700 | 2.50 | 0.0450 | 0.0500 | 4.1e−9 | 5.8e−8 | 0.042 |
| joint | −0.601 | 0.01* | 0.285 | 0.554 | 0.0034 | 0.0551 | 1.3e−3 | 5.1e−3 | 0.013 |

\* at a bound.

- **SPX only.** The fit finds exactly the Heston model that generated the
  fixture's SPX prices and futures (κ = λ = 2.5, σ = ν = 0.7). H goes to ½,
  where the model is Heston. Its VIX-option error, 0.042, is Heston's.
- **Joint.** The fit goes the other way, to the roughest H allowed, 0.01.
  - **The VIX smile slopes up,** which Heston's cannot. Its level is too
    high, though.
  - **VIX-option error 0.013:** between rough Bergomi (0.014) and the 3/2
    model (0.0089). Quadratic rough Heston has the lowest (0.0077).

| K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|
| quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| joint lifted rough Heston | 0.97 | 1.15 | 1.24 | 1.28 | 1.31 |
| joint Heston | 1.13 | 1.07 | 1.01 | 0.96 | 0.91 |

**Speed.** Most of the time goes to the VIX option strips: up to 2048 COS
terms, each a Riccati solve. That is a few seconds per strip, so the fit is
slower than its "no Monte Carlo" suggests. It is still faster than the Monte
Carlo models at their default path counts, and its prices carry no
simulation noise.

## Verification

`test/test_lifted_heston.f90` checks:

- **H = ½ against the Heston pricers.**
  - SPX calls and puts at 0.05, 0.25 and 1 year match to 1e−8 relative to
    the spot.
  - VIX futures match to 1e−6 (7e−7 at 1 year).
  - VIX calls and puts at 0.8 to 1.5 times the future match to 5e−5 of the
    future (the COS limit; σ = 0.6 violates the Feller condition).
- **Rough model, H = 0.1.**
  - E[VIX²] matches the integral of E[V] to 1e−8.
  - The transform at p = 1 is 1 (the martingale condition).
  - Its derivative in the VIX direction gives E[VIX²] to 1e−6.
  - VIX put-call parity holds to 1e−12.
  - The Laplace future and the COS future agree to 2e−5.
  - The future is below √E[VIX²].
- **Rough model against Monte Carlo.** 20000 paths of the lifted factors,
  with exact-OU-weight steps of 1/20000 and V⁺ in the coefficients, and
  VIX² = α + β·U_T at expiry. All agree within 2 standard errors:
  - the VIX future at 0.1 years: 16.338, against 16.280 ± 0.046;
  - VIX calls at 0.9, 1.1 and 1.4 times the future;
  - SPX calls at 3800, 4000 and 4200 (spot 4000).
- **Joint fit.** A small market priced by the rough model gives zero
  residuals at the truth. From a perturbed start (ρ −0.6, H 0.13, ν 0.25,
  λ 0.4, θ 0.035, v0 0.033), the fit converges in 7 iterations to RMSE
  2.5e−15 and recovers every parameter.

The test takes 2 to 15 minutes, depending on machine load, almost all of it
in the joint fit.

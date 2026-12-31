# Options on commodity futures with stochastic rates (Miltersen and Schwartz)

[Back to features](FEATURES.md)

Miltersen and Schwartz (1998), "Pricing of options on commodity futures
with stochastic term structures of convenience yields and interest rates",
build a Gaussian Heath–Jarrow–Morton model of forward interest rates and
forward convenience yields. Their main result is a closed form for a
European option that expires at t on a futures contract maturing at T ≥ t.
It differs from Black (1976) in two ways:

- **The variance** is that of the futures price over the option's life.
  Mean reversion lowers it.
- **A correction α** appears because rates are stochastic and futures are
  marked to market daily.

`qf_ms_options` implements the formula for Schwartz (1997) model 3, in
closed form, and for the Casassus–Collin-Dufresne model of
[COMMODITY_CCD](COMMODITY_CCD.md), by quadrature. `test_ms_options`
reproduces the paper's Tables 1–3, and `commodity_ms_options` applies the
formula to our fitted models.

## Formulas

A call with strike K is worth (their eq. 16)

    C = P(0, t) [G e^α N(d₁) − K N(d₂)],   d₁,₂ = (ln(G/K) + α ± σ²/2)/σ

- σ² = ∫₀ᵗ |σ_G(u)|² du is the variance of ln G(t, T), with σ_G the
  futures' instantaneous volatility vector.
- α = ∫₀ᵗ σ_P,t(u)·σ_G(u) du is the covariance of the futures return with
  the return of the bond maturing at t. It is the drift of ln G under the
  t-forward measure.

The same model gives two more results:

- **Options on forwards** (their eq. 24): the call on F(t, T) uses F(0, T)
  and β = ∫₀ᵗ (σ_P,t − σ_P,T)·σ_G du in place of G and α.
- **Forward/futures ratio** (eqs. 21–22): F(t, T) = G(t, T) H(t, T), with
  H(0, T) = exp(∫₀ᵀ σ_P,T·σ_G du). H is deterministic in a Gaussian model.

With deterministic rates α = β = 0, H = 1, and the formula is Black with the
model's variance, which is what [COMMODITY_OPTIONS](COMMODITY_OPTIONS.md)
does for the N-factor models.

**Schwartz model 3** (their eqs. 26–31). The three shocks are those of the
spot price, the convenience yield and the forward rate, with correlations
ρ_Sε, ρ_Sf, ρ_εf. Then

    σ_G(u) = (σ_S, −σ_ε B_κε(T − u), σ_f B_κf(T − u))
    σ_P,x(u) = (0, 0, −σ_f B_κf(x − u))

with B_k(v) = (1 − e^{−kv})/k. `ms_s97_moments` integrates these exactly.
`ms_s97_from_params` maps `qf_schwartz97` model 3 onto them: σ₁, σ₂ with κ,
σ₃ with a, ρ, ρ₁₃, ρ₂₃.

**Casassus–Collin-Dufresne.** σ_G(u) is the vector of futures loadings
z(T − u) on (r, δ̂, X) from `ccd_futures_coef`. The bond loading is
(−B_κr(x − u), 0, 0), and both are combined with the state covariance.
`ms_ccd_moments` integrates by 16 panels of 16-point Gauss–Legendre.

## Tests

`fpm test test_ms_options`:

- **Closed form against quadrature:** σ², α, β and ln H agree to 6e-17.
- **Nesting:** the CCD quadrature with α_X = α_r = 0 matches the model 3
  closed form to 6e-17.
- **Deterministic rates:** σ_f = 0 gives α = β = ln H = 0.
- **Monte Carlo under Q** (σ_f = 0.05, ρ_Sf = 0.5, t = 2, T = 3, 200,000
  antithetic paths): the futures call is 10.142 (se 0.039) against 10.153
  from eq. 16. Black with the same variance but no α gives 10.863, 18 se
  away. The forward call is 9.994 against 10.005.
- **Tables 1–3** (Schwartz's copper estimates, G(0, T) = 95,
  P(0, t) = e^{−0.05t}): all 72 prices of Models M1, M2 and M3 match the
  paper to the cent.
  - M1 is Black with the spot volatility σ_S.
  - M2 is eq. 16.
  - M3 is Black with the futures' instantaneous volatility at maturity T.
  - The "six weeks" between option and futures expiry in Tables 1–2 is
    1.5 months (1/8 year). With 6/52 of a year, the M2 prices come out
    2–3 cents high.

## Fitted models

    commodity_ms_options [--ccd ccd_cl_full.out] [--rate 0.04] [--lag 0.125]

At-the-money calls on G = 100, with options expiring 1/8 year before the
futures:

| model | t (yr) | vol of G | α | eq. 16 | without α | Black, spot vol (M1) |
|---|---|---|---|---|---|---|
| copper, Schwartz (1997) | 1 | 0.194 | −0.00007 | 7.353 | 7.357 | 10.065 |
| copper, Schwartz (1997) | 2 | 0.178 | −0.00026 | 9.058 | 9.070 | 13.500 |
| WTI, CCD 1990–2026 | 1 | 0.281 | −0.00011 | 10.716 | 10.722 | 14.877 |
| WTI, CCD 1990–2026 | 2 | 0.251 | −0.00037 | 12.981 | 13.001 | 20.087 |
| copper, CCD 1990–2026 | 2 | 0.221 | −0.00024 | 11.437 | 11.449 | 13.250 |
| WTI, CCD 1995–2001 | 2 | 0.178 | −0.00005 | 9.072 | 9.075 | 16.655 |

- **α is negligible.** It is at most 0.0004 in absolute value, which moves a
  two-year at-the-money call by 2 cents in 13 (0.15%). The paper reaches
  the same conclusion for copper. The rate volatility (σ_r ≈ 0.006–0.011)
  and its correlation with the futures are too small for it to matter.
  β and H are just as small.
- **Mean reversion is not negligible.** Black with the spot volatility
  overprices two-year at-the-money calls by 15% (copper since 1990) to 84%
  (oil in 1995–2001). The futures' volatility falls with maturity because
  the convenience yield moves with the price (ρ₁ = 0.6–0.8).
  [COMMODITY_OPTIONS](COMMODITY_OPTIONS.md) already captures this for the
  N-factor models.
- **The gap between option and futures expiry** matters through the same
  channel: a later contract has lower volatility. At one year the
  futures-implied volatility falls from 0.194 to 0.162 for copper as the
  contract moves from 1/8 to 1 year beyond the option.

## Caveats

- These are European prices; traded options on futures are American.
- No commodity option quotes are used, so there is no market test. The
  comparison is between models, as in the paper.
- The gold and silver CCD fits are at degenerate corners
  ([COMMODITY_CCD](COMMODITY_CCD.md)) and are not shown.

## References

- K. R. Miltersen and E. S. Schwartz (1998), Pricing of options on
  commodity futures with stochastic term structures of convenience yields
  and interest rates, *Journal of Financial and Quantitative Analysis*
  33(1), 33–59.
- E. S. Schwartz (1997), The stochastic behavior of commodity prices:
  implications for valuation and hedging, *Journal of Finance* 52(3),
  923–973.
- F. Black (1976), The pricing of commodity contracts, *Journal of
  Financial Economics* 3, 167–179.

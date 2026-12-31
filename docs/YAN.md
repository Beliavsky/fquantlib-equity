# Commodity futures options with stochastic volatility, rates, convenience yield and jumps (Yan 2002)

[Back to features](FEATURES.md)

X. Yan, "Valuation of commodity derivatives in a new multi-factor model",
*Review of Derivatives Research* 5 (2002), 251–271, combines four pieces in
one affine model under Q:

- Schwartz's (1997) three-factor model, with a CIR short rate;
- Heston variance;
- jumps that hit the price and its variance at the same time.

He gives closed forms for futures, forwards and European futures options.

`qf_yan` implements the futures, forward, bond and futures-option prices.
It is a pricing module only. Volatility and jumps do not enter the futures
price, so Yan's own estimation plan takes them from option prices, and we
have no commodity option data.

## Model

    dS/S   = (r − δ − λμ_J) dt + σ_S dw₁ + √V dw₂ + J dq
    dr     = (θ_r − κ_r r) dt + σ_r √r dw_r
    dδ     = (θ_δ − κ_δ δ) dt + σ_δ dw_δ,                dw₁ dw_δ = ρ₁ dt
    dV     = (θ_V − κ_V V) dt + σ_V √V dw_V + J_V dq,    dw₂ dw_V = ρ₂ dt

- **Price jumps:** ln(1 + J) ~ N(ln(1 + μ_J) − σ_J²/2, σ_J²), arriving at
  rate λ.
- **Variance jumps:** at each price jump the variance jumps up by
  J_V ~ exponential with mean θ_J (Yan's θ).
- **Correlations:** all other Brownian correlations are zero.

## Prices

- **Futures:** ln H(t, s) = ln S + β₀(s) + β_r(s) r + β_δ(s) δ. It does not
  depend on V or the jumps.
  - The loadings solve β_r′ = σ_r²β_r²/2 − κ_r β_r + 1 and β_δ′ = −1 − κ_δβ_δ.
  - β₀ is integrated from Yan's Appendix 1 ODE by Gauss–Legendre.
- **Bond and forward:** the CIR bond, and the forward E[e^{−∫r} S(T)]/B, both
  from the same characteristic function.
- **Futures options:** f(φ) = E[e^{−∫r} e^{iφ ln H(T, s)}] is
  exp(ψ₀ + ψ_r r + ψ_δ δ + ψ_V V + iφ ln S).
  - **ψ_r and ψ_V** are Riccati equations, solved in closed form. ψ_r starts
    from iφβ_r(s).
  - **ψ_δ** = iφβ_δ(s + τ).
  - **ψ₀** is integrated by Gauss–Legendre. It includes the jump term
    λ(M(φ)/(1 − θ_J ψ_V) − 1).
  - **The call** combines Yan's two Π integrals (eq. 29) into one:
    C = (f(−i) − K f(0))/2 + (1/π)∫₀^∞ Re[e^{−iφ ln K}(f(φ − i) − K f(φ))/(iφ)] dφ.
  - **The put** comes from parity: C − P = G − KB, where G = f(−i).

`yan_futures`, `yan_loadings`, `yan_bond`, `yan_forward`, `yan_cf`,
`yan_option` and `yan_futures_variance` take a `yan_params` (Yan's Section
1.7 values by default) and a `yan_state` (S, r, δ, V).

## Errors in the paper

1. **ξ_r in eq. 13 has the wrong sign under the root.** The paper prints
   √(κ_r² + 2σ_r²). That gives the CIR bond loading, which does not solve
   Yan's own ODE for β_r; the solution needs √(κ_r² − 2σ_r²) (the test shows
   an ODE residual of 0.16 for the printed form, 1e-10 for ours).
   - **Effect on β₀:** its rate part becomes minus the bond exponent,
     −θ_r∫β_r instead of +θ_r∫β_r.
   - **Effect on prices:** the printed futures price is too low by about a
     factor exp(−θ_r s²), and the error carries into every option through
     β₀(s), where s is the futures maturity remaining at the option's expiry.
     At s = 0.25 that is 0.09 in Yan's call prices, at s = 0.05 under a cent.
2. **The futures variance (eq. 15)** lacks the factor 2 on the ρ₁β_δσ_Sσ_δ
   term. `yan_futures_variance` includes it.
3. **The closed form for ϑ₀ (Appendix 2)** writes iφ(1 + β_δ) where ϑ_δ in
   eq. 28 has iφ(1 + κ_δβ_δ). The two agree only for κ_δ = 1, the value in
   Yan's examples.
4. **Eq. 23 writes H(t, τ̃)** for H(t + τ, τ̃ − τ). The text after it has the
   right argument.

The transcription in `comm_equations.tex` has two further slips. The paper
itself has −σ_δ²φ²β_δ²/2 (not σ_r, β_r) in ϑ₀′ and in the τ coefficient of
ϑ₀, and the factor (ξ_V* + κ_V − σ_Vρ₂iφ) multiplies both of the first two
jump terms of ϑ₀. With those read from the page images and ξ_r corrected,
Yan's closed form agrees with our quadrature to 1e-14 (κ_δ = 1).

## Tests

`test_yan` (about 30 seconds):

- **Tables 1 and 2, Model 1:** with Yan's printed β₀, all 42 prices of the
  full model match within 0.0051, rounding.
  - **Misprints:** three entries print a 5 for a 2: 21.59 for 21.29, 1.54
    for 1.24 and 1.57 for 1.27.
  - **Our prices** agree with the printed ones to under a cent where the
    futures has 0.05 years left at expiry. Where it has 0.25 years left,
    ours are 0.05–0.09 higher, the effect of error 1.
- **Model 2** (no jumps) matches within 0.0063, with one more misprint
  (21.51 for 21.21).
  - **Its definition:** footnote 5 says the jump variance is moved into V
    (V 0.0425, θ_V 0.085). The table is reproduced instead by moving it
    into σ_S², keeping V at 0.04 and θ_V at 0.08, and dropping the variance
    jumps.
- **Models 3–5 are printed but not tested.** In Model 3 V is constant, in
  Model 4 r is also constant, and in Model 5 δ is constant too. Yan's
  prices for them sit below ours by an amount that grows with expiry, 0.17
  at one year, even for deep in-the-money calls. Those depend only on
  G − KB, which Models 2 and 3 share, so this is an inconsistency in the
  paper, not a different reading of the models (Yan's deep in-the-money
  Model 2 and Model 3 prices differ by 0.14 at one year; ours are equal). His Model 5 prices are not
  consistent with Black at any single futures level and volatility (RMS
  error 0.03–0.10 per block). His Model 5 price of 1.56 at strike 110, for
  τ = 0.2 and τ̃ = 0.45, is a misprint (we get 1.27).
- **Closed form:** Yan's closed form for f, transcribed and corrected as
  above, against the quadrature: largest log difference 1.4e-14, at default
  parameters and with large jumps and correlated variance.
- **β_r** satisfies its ODE to 1e-10. The printed form misses it by 0.16.
- **Heston limit** (σ_S = 0, no jumps, constant r and δ): agrees with
  `qf_heston` to 2e-12. Put–call parity holds to 6e-14.
- **Gaussian limit** (no jumps or stochastic variance, deterministic r away
  from its mean): agrees with Black, using the futures variance
  ∫[σ_S² + V + σ_δ²β_δ² + 2ρ₁σ_Sσ_δβ_δ], to 5e-11.
- **Monte Carlo,** with every factor stochastic, large jumps (λ 2, σ_J 0.12,
  θ_J 0.05) and ρ₂ = −0.5 (200,000 Euler paths):
  - G = E[e^{−∫r}H] is 99.310 by the formula and 99.340 simulated (s.e. 0.052).
  - With G as a control variate, the calls at 85, 100 and 120 agree within
    0.35 standard errors (s.e. 0.012–0.016).

## Not implemented

- **Geometric Asian options (Section 2.1).** The paper's PDE (42) drops r, δ
  and V from the drifts, and γ_V has η_r where η_V belongs, so the printed
  formula cannot be used as it stands. There are no numbers to test against.
- **Commodity-linked bonds (eq. 44).** These are a bond plus a call.
- **Estimation.** Yan proposes a two-step method: futures by the Kalman
  filter, then volatility and jumps from option prices. The first step is
  Schwartz 1997 with a CIR rate (see [SCHWARTZ_1997](SCHWARTZ_1997.md)). The
  second needs option data.

## References

- X. Yan (2002), Valuation of commodity derivatives in a new multi-factor
  model, *Review of Derivatives Research* 5, 251–271.
- E. S. Schwartz (1997), The stochastic behavior of commodity prices:
  implications for valuation and hedging, *Journal of Finance* 52(3),
  923–973.
- S. L. Heston (1993), A closed-form solution for options with stochastic
  volatility with applications to bond and currency options, *Review of
  Financial Studies* 6(2), 327–343.
- D. S. Bates (1996), Jumps and stochastic volatility: exchange rate
  processes implicit in Deutsche mark options, *Review of Financial
  Studies* 9(1), 69–107.
- G. Bakshi and D. Madan (2000), Spanning and derivative-security
  valuation, *Journal of Financial Economics* 55, 205–238.
- J. C. Cox, J. E. Ingersoll and S. A. Ross (1985), A theory of the term
  structure of interest rates, *Econometrica* 53(2), 385–407.

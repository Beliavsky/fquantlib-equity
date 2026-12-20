# Review: "A joint framework for SPX, VIX and VXX"

Grasselli, Stanghellini and Svaluto-Ferro, arXiv
[2611.25047](https://arxiv.org/abs/2611.25047) (November 2026). Code:
<https://github.com/andreastanghellini/Joint-calibration-SPX-VIX-VXX>.

**Verdict:** not worth a full implementation now. The useful idea, adding VXX
options to the joint calibration, can be had more cheaply (see the last
section).

## The model

- **VIX first.** VIX is a linear functional of the truncated signature of a
  time-extended polynomial diffusion. The examples use three OU factors, or
  two OU and one CIR.
- **SPX variance recovered from VIX.** The variance is chosen so that its
  30-day risk-neutral expected average equals VIX² exactly. This takes one
  matrix inversion (Theorem 3.14):

      sigma^2 = Delta (l ⧢ l)^T A^{-1} sig,   A = ∫_0^Delta e^{sG} ds,

  where G represents the dual generator. A must be invertible; Lemma 3.17
  gives a spectral criterion.
- **Explicit futures.** VIX futures are linear in the signature, through a
  matrix exponential, so the VXX roll is explicit along a path (Prop. 3.4).
- **True martingale.** "Leverage saturation" (Prop. 3.11) makes the SPX price
  a true martingale without capping volatility. It does this by attenuating
  the price–factor correlation when volatility exceeds a level L.

## Strengths

- One model is consistent across SPX, VIX and VXX. Lu (2023), cited in the
  paper, finds that VXX options carry information VIX options do not.
- The public code can serve as a reference to check a port against, the way
  the R scripts served for `qf_cf_models`.

## Weaknesses

1. **Thin evidence.** The calibration uses one date (24 February 2026) and
   one maturity per market: SPX, VIX at 22 days, and VXX. It fits 21–25 VIX
   coefficients plus 3 correlations to three smiles.
2. **Signs of ill-conditioning.** Some fitted coefficients are large
   (−155.2 and −5.4 in the enriched three-OU fit).
3. **Imperfect fit despite many parameters.** With 23 coefficients the VIX
   upper wing is still too flat, and the highest strike lies below the
   bid–ask band.
4. **Nonnegativity is not built in.** The recovered variance is not
   guaranteed nonnegative. The authors calibrate a regularized proxy system,
   with the raw variance floored at 1e−6 on grid points, and bound the proxy
   error by Monte Carlo (Corollary 3.29). The calibrated object is the proxy,
   not the exact model.
5. **No speed advantage.** SPX, VIX and VXX options are all priced by Monte
   Carlo (10,000 paths, 4 steps a day, in calibration). That is no cheaper
   than the PDV or quintic OU fits already in the library.
6. **Large implementation.** A port needs tensor algebra and shuffle
   products, the dual-generator matrix, and a matrix exponential and its
   integral. The library has no general matrix exponential: its `expm`
   matches are scalar `expm1`. It also needs generator-invariant subspace
   selection (their enriched case runs in 216 dimensions instead of the
   5,461 of the full level-six signature), plus regularization and error
   bounds. A rough estimate is 1,500 lines or more.
7. **Overlap with existing code.** The quintic OU model is already here, and
   the paper itself compares its approach with it as a close relative.
   `qf_vxx` already prices VXX options consistently with VIX options.

## Better use of effort

- **Add a VXX block to the joint fit.** Make VXX options a fourth residual
  block in `qf_vix_joint`, using the paper's exact roll representation
  (Prop. 3.4). It would apply to every model that simulates VIX futures
  paths: GARCH, DMR, PDV, Cont–Kokholm and two-factor Bergomi. That captures
  the paper's main point, three-market calibration, for the existing models.
- **Port only if needed.** If that shows the existing models cannot match
  all three markets, port the level-2 three-OU specification and check it
  against the authors' code. Its shuffle square reaches only level 4, which
  is 341 coordinates.

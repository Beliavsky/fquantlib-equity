# Do related commodities or implied volatility indices predict a commodity's volatility?

[Back to features](FEATURES.md)

**The question.** Soybean meal and oil are crushed from soybeans, and
gasoline and heating oil are refined from crude. Does the recent volatility
of a related, often more liquid, market predict a commodity's volatility
beyond the commodity's own recent returns?

The base model is deliberately simple: RiskMetrics on front-contract
returns. The study is an in-sample fit diagnostic, like the other-months
study in [COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md).

```
fpm run related_vol -- c:\data\futures_panels\cl_daily.txt c:\data\futures_panels\co_daily.txt
fpm run related_vol -- c:\data\futures_panels\cl_daily.txt --iv asset_class_implied_vols.csv OVX --iv-lag 1 --ohlc c:\data\futures_panels\cl_ohlc.txt --fit-lambda
```

A second study, [below](#implied-volatility-indices), uses CBOE implied
volatility indices instead of a related commodity.

## Model (`app/related_vol.f90`)

**Data.** The panels come from `tools/futures_panel.py --daily` (tenors 1,
2, 3, 6, 12), built from the Bloomberg contract files, which stay outside
the repository. The new panels are:
- SM (soybean meal), BO (soybean oil), CO (Brent);
- XB (RBOB gasoline, since 2005), HU (unleaded gasoline, 1986–2006).

**Returns.** Each commodity's daily return is that of its front contract:
the nearest contract with at least 0.02 years (about a week) to its last
trading day. The return compares that contract's price with its own price
on the previous date, so the series rolls about a week before expiry with no
roll jump.

**Variances.** v_f and v_L are the RiskMetrics EWMA variances (λ = 0.94)
of the follower and the leader, through the previous date. The leader is
matched by date.

**Models.** With Student-t errors of variance h (m_f and m_L are the sample
means of the logs):
- M0 RiskMetrics: h = v_f;
- M1 own, calibrated: log h = c + a (log v_f − m_f);
- M2 own + leader: log h = c + a (log v_f − m_f) + b (log v_L − m_L);
- M3 leader only: log h = c + b (log v_L − m_L).

M2 against M1 is the test. The program reports AIC and a sandwich t
statistic for b. The soy complex settles together at the CBOT, and CL, HO,
RBOB and Brent settle within minutes of each other, so the leader's EWMA
carries no stale-price lead.

## Results

Full samples: soy 1972–2026, CL/HO 1986–2026, Brent 1988–2026, RBOB
2005–2026. ΔAIC(M2 − M1) is negative when the leader helps.

| follower ← leader | corr(log v) | a (M2) | b (M2) | t(b) | ΔAIC(M2 − M1) |
|---|---|---|---|---|---|
| SM ← S | 0.91 | 0.94 | −0.04 | −0.96 | +1.1 |
| BO ← S | 0.72 | 0.82 | 0.07 | 2.57 | −4.6 |
| S ← SM | 0.91 | 0.65 | 0.24 | **5.93** | **−30.2** |
| S ← BO | 0.72 | 0.82 | 0.08 | 2.76 | −5.7 |
| SM ← BO | 0.65 | 0.86 | 0.07 | 2.63 | −5.0 |
| BO ← SM | 0.65 | 0.78 | 0.12 | **5.34** | **−26.4** |
| HO ← CL | 0.90 | 0.77 | 0.05 | 1.20 | +0.6 |
| XB ← CL | 0.93 | 0.73 | 0.11 | 1.35 | +0.2 |
| HU ← CL | 0.86 | 0.80 | −0.01 | −0.13 | +2.0 |
| CL ← HO | 0.90 | 0.74 | 0.10 | 1.89 | −1.7 |
| CL ← XB | 0.93 | 0.56 | 0.34 | **3.80** | **−12.7** |
| XB ← HO | 0.92 | 0.71 | 0.13 | 1.69 | −1.0 |
| HO ← XB | 0.92 | 0.71 | 0.15 | 2.02 | −2.1 |
| CO ← CL | 0.97 | 0.74 | 0.10 | 1.10 | +0.8 |
| CL ← CO | 0.97 | 0.37 | 0.47 | **4.90** | **−26.1** |

**Robustness.** The t statistic of b, starting in 2000, and with the front
contract rolled at 0.1 years (about 5 weeks) before expiry:

| follower ← leader | from 2000 | roll at 0.1 years |
|---|---|---|
| CL ← CO | 4.85 | 5.10 |
| CL ← XB | 3.80 | 2.84 |
| S ← SM | 2.71 | 5.87 |
| BO ← SM | 2.36 | 5.37 |
| CO ← CL | −1.16 | 0.95 |
| SM ← S | 1.19 | −0.91 |
| HO ← CL | 0.29 | 1.72 |
| XB ← CL | 1.35 | 1.28 |

**Findings.**
- **The liquid "parent" does not help its products.** Soybeans add nothing
  to meal (t −1.0) and little to oil (t 2.6). Crude adds nothing to heating
  oil, RBOB or unleaded (t −0.1 to 1.4), and WTI adds nothing to Brent.
- **The direction runs the other way.**
  - WTI's volatility is predicted by Brent's (t 4.9, ΔAIC −26) and by
    RBOB's (t 3.8). With Brent included, WTI's own EWMA gets the smaller
    loading (0.37 against 0.47).
  - Soybeans are predicted by meal (t 5.9, ΔAIC −30), and oil by meal
    (t 5.3).

  Each holds from 2000 and with the earlier roll.
- **Interpretation.** WTI's front contract carries shocks specific to its
  delivery point: Cushing storage, expiry squeezes and the 2020 episode.
  These shocks are large but short-lived, so they inflate WTI's own EWMA
  without predicting its later volatility. Brent and RBOB share WTI's
  persistent, global component without those local shocks, so their EWMAs
  measure it with less noise. Soybeans' front contract has old-crop and
  new-crop and delivery effects of the same kind. Meal reflects the
  persistent crush-demand component. As with gold in the other-months
  study, the related market helps when it gives a cleaner estimate of the
  common volatility, not because it leads in time.
- **Calibrating RiskMetrics matters more than any leader.** M1 beats raw
  RiskMetrics by 20–50 log-likelihood points for every commodity, with
  a = 0.80–0.90 < 1: the EWMA overreacts, and log variance mean-reverts
  toward its average. The best leader adds at most 16 more.
- **Caveat.** λ is fixed at 0.94 for both series. Part of a leader's gain
  could be a second decay rate, which would make it act like the two-speed
  range and close EWMAs of the OHLC study.

## Implied volatility indices

**Data.** `asset_class_implied_vols.csv`, in the repository root, holds
daily closes of the four indices from Yahoo Finance (^VIX, ^GVZ, ^OVX,
^MOVE): Date, VIX, GVZ, OVX, MOVE in percent, empty where an index has no
value. It runs from 1990-01-02 to 2026-12-24.

| index | underlying | from | tested for |
|---|---|---|---|
| OVX | options on the USO oil ETF | 2007-05 | CL, Brent, HO, RBOB |
| GVZ | options on the GLD gold ETF | 2008-06 | gold, copper |
| VIX | S&P 500 options | 1990 | all ten |
| MOVE | Treasury options | 2002-11 | all ten |

There is no grain or natural gas index in the file.

**Model.**
- **Base:** the historical model is strengthened to M1r: the commodity's own
  close EWMA plus its own range EWMA (squared overnight return +
  Parkinson). Both decays are estimated (`--fit-lambda`).
- **Index term:** the index enters as b log((IV/100)²/252). The free c and
  b absorb the variance risk premium and the 30-day horizon.
- **Timing:** the indices close at 4:15 pm ET, after the futures settle. An
  index level from day t − 1 has therefore seen part of the interval of
  day t's settlement-to-settlement return. Lag 0 uses the index at t − 1.
  Lag 1 uses t − 2, which removes that edge.

**Results.**
- Δll is the log-likelihood gain of M2 (own + range + index) over M1r.
- "index alone" is M3's log-likelihood minus M1r's: positive when the index
  alone beats both historical measures.
- t(b) is the robust t statistic.

| target ← index | n | Δll lag 0 | t(b) lag 0 | Δll lag 1 | t(b) lag 1 | index alone, lag 0 / 1 |
|---|---|---|---|---|---|---|
| CL ← OVX | 4703 | **49.6** | 9.70 | **32.3** | 8.33 | +30.8 / +8.6 |
| CO ← OVX | 4703 | 33.7 | 8.65 | 21.5 | 6.85 | +5.6 / −10.7 |
| XB ← OVX | 4703 | 29.4 | 5.60 | 19.1 | 5.01 | −4.8 / −23.9 |
| HO ← OVX | 4703 | 16.5 | 5.81 | 10.2 | 4.75 | −33.9 / −50.2 |
| GC ← GVZ | 4436 | **44.8** | 11.15 | **38.8** | 10.49 | +24.8 / +19.7 |
| HG ← GVZ | 4435 | 21.3 | 6.19 | 21.8 | 6.28 | −65.6 / −63.4 |
| CL ← VIX | 9052 | 15.8 | 5.69 | 14.6 | 5.45 | |
| CO ← VIX | 9006 | 16.2 | 5.73 | 11.9 | 4.92 | |
| HO ← VIX | 9052 | 11.2 | 4.74 | 8.5 | 4.15 | |
| XB ← VIX | 5044 | 7.5 | 3.82 | 5.1 | 3.20 | |
| HG ← VIX | 9053 | 17.0 | 3.78 | 16.1 | 3.67 | |
| GC ← VIX | 9053 | 6.2 | 3.48 | 5.7 | 3.34 | |
| NG ← VIX | 8928 | 1.0 | 1.43 | 1.3 | 1.62 | |
| C, W, S ← VIX | 9072 | 0.1–1.3 | 0.4–1.6 | 0.1–1.4 | 0.4–1.7 | |
| CL, CO, HO, XB ← MOVE | 5723 | 6.2–7.8 | 3.5–4.0 | 4.5–6.5 | 3.1–3.7 | |
| HG ← MOVE | 5723 | 9.5 | 4.25 | 10.9 | 4.36 | |
| GC ← MOVE | 5724 | 6.0 | 3.44 | 5.7 | 3.35 | |
| S ← MOVE | 5729 | 4.7 | 3.05 | 4.7 | 2.99 | |
| NG, C, W ← MOVE | 5723 | 0.0–1.2 | 0.2–1.5 | 0.0–0.9 | 0.2–1.4 | |

For comparison, within the same runs the own range EWMA adds 25–98
log-likelihood points over the close EWMA alone. Calibrating RiskMetrics
(M1 over M0) adds 17–50.

**Findings.**
- **The market's own implied vol adds the most.**
  - OVX adds 50 log-likelihood points to WTI's own close and range EWMAs
    (t 9.7), and GVZ adds 45 to gold's (t 11.2).
  - For WTI and gold, the index alone beats both historical measures
    combined.
  - The range still adds beyond the index. M2 beats M3 for every
    commodity, and the range loading stays significant: 0.37–0.88, t
    3.9–7.7.
  - Given the index and the range, the own close EWMA's loading turns
    negative (−0.19 to −0.56, t −1.4 to −4.2). The index then sets the
    level, and range minus close measures how far recent ranges have moved
    away from the slower close-return volatility.
- **The timing edge is real but not the whole story.** Lagging OVX one day
  removes a third of its gain for the energy complex: from 50 to 32 for WTI,
  and from 17 to 10 for HO. It stays at t 4.8–8.3. GVZ and the cross-asset
  indices barely change when lagged. They work as slow-moving measures of
  the volatility regime, not as same-day news.
- **The fit follows the contract underlying the index.** OVX is on a WTI
  ETF and helps WTI most, Brent and RBOB less, and heating oil least.
  Heating oil's distillate-specific volatility is not in a crude index.
- **Cross-asset spillover is real for energy and metals, not for
  agriculture.**
  - VIX adds 11–17 points for crude, products and copper (t 3.7–5.7) and
    6 for gold. MOVE adds 5–11 for energy and metals.
  - Grains and natural gas get nothing from either (t < 1.7), except a
    small MOVE effect for soybeans (t 3.0). Their volatility is driven by
    weather and storage, not by financial risk appetite.
  - GVZ helps copper (t 6.2), probably as a metals and dollar volatility
    factor.
- **Caveat.** The VIX and MOVE samples are longer (from 1990 and 2002) than
  those of OVX and GVZ (from 2007–2008), so their gains are not directly
  comparable. These are in-sample fits. Whether the index improves
  out-of-sample forecasts belongs in the private forecasting study.

## Next steps

- Add the leader's EWMA, or the leader's range EWMA, to the level model with
  ranges and NAGARCH, to see whether it survives there.
- Estimate λ (`--fit-lambda`) in the related-commodity runs, to separate a
  cleaner measurement from a second decay rate.
- Add OVX and GVZ to the level model with NAGARCH and ranges
  ([COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md)).

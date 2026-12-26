# Does a related commodity predict a commodity's volatility?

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
```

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

## Next steps

- Add the leader's EWMA, or the leader's range EWMA, to the level model with
  ranges and NAGARCH, to see whether it survives there.
- Estimate λ, to separate a cleaner measurement from a second decay rate.

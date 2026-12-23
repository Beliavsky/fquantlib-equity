# Calibrations to market prices of 2026-12-18

RISVIX and Heston fitted to Friday 2026-12-18 SPX and VIX option prices.

## Data

- **Source.** Chains came from
  [Yahoo-Option-Prices](https://github.com/vivek-v-rao/Yahoo-Option-Prices)
  (`xget_option_prices.py "^VIX"` and `"^SPX" --expiry 20270115:20270430`),
  downloaded on Sunday 2026-12-20. Index levels came from yfinance.
- **Prices are last trades.** On a weekend Yahoo returns zero bid and ask.
  The fits use last trades made on 2026-12-18 after 20:00 UTC, the last 75
  minutes of trading, so prices across strikes are not quite simultaneous.
- **VIX futures are parity forwards.** Yahoo has no VIX futures, so the
  forwards come from VIX put–call parity: F = K + (C − P)e^{rT}, the median
  over the four strikes where C − P is smallest.

| Expiry | 2027-01-20 | 2027-02-17 | 2027-03-17 | 2027-04-21 |
|---|---|---|---|---|
| Parity forward | 19.652 | 20.437 | 20.879 | 21.519 |

- **Index levels.** VIX9D, VIX, VIX3M and VIX6M closed at 14.29, 17.39,
  20.29 and 22.32. SPX closed at 7301.33.
- **Rate.** 4.3%, from the 13-week T-bill index (^IRX).
- **Maturities.** VIX options settle in the morning, so their maturity is
  (days − 0.3)/365. SPX maturity is days/365.

## RISVIX on VIX options (`risvix_vix_options`)

**Setup**
- α = 0.751 and κ = 2.32 come from the 2025-07 to 2026-12 term-structure fit
  in [RISVIX.md](RISVIX.md).
- The states were fitted to the four index levels: V0 = 12.40 vol points and
  θ0 = 29.37. The fitted index levels are 14.59, 16.93, 20.26 and 22.50.
- Options: 87 out-of-the-money options on the January, February, March and
  April expiries, with volume ≥ 20, price ≥ 0.05, and strike between
  0.75F and 2.5F.
- Run time: 249 evaluations, 1 min 55 s.

| σ_V | σ_θ | λ | μ | RMSE (VIX points) |
|---|---|---|---|---|
| 0.115 | 0.214 | 0.77 | 0.14 | 0.208 |

### The forwards account for most of the error

| Expiry | Model future | Parity forward |
|---|---|---|
| January | 19.59 | 19.65 |
| February | 20.90 | 20.44 |
| March | 21.76 | 20.88 |
| April | 22.50 | 21.52 |

- **Futures from the indices are too high.** States fitted to the index
  levels put the model futures 0.5–1 point above the parity forwards from
  February on. The slow κ makes θ0 large, which raises the longer futures.
- **The mismatch shows at the money.** Quote implied vols, taken on the model
  future, jump between puts and calls. In February they are 0.78 at the
  20 put and 0.66 at the 20.5 call; in March, 0.76 at the 20 put and 0.59
  at the 21 call.
- **The parameters absorb part of it.** With the forward wrong, the four
  parameters partly fit that error instead of the smile.

### The smile

- **January.** The model smile is too high in the left wing: 0.64 at 15
  against 0.53. It also overprices calls from 24 to 37, by up to 0.34 points
  at 28.
- **March and April.** The model's far calls are too cheap, by about 0.5
  points at 40–50 in April. The model's right wing is too flat (0.81 against
  1.02 at 50). The √V diffusion makes the vol of VIX fall as VIX rises, and
  the jumps (mean size μ = 0.14 in VIX², at λ = 0.77 a year) only partly
  offset that.
- **Next step.** Add the VIX futures to the RISVIX fit and free V0 and θ0
  (six parameters), instead of taking the states from the index levels
  alone.

## Heston joint SPX + VIX fit (`vix_joint_fit`, Heston mode)

**Instruments**
- SPX: 27 options, 9 strikes on each of the 2027-01-15, 02-19 and 03-19
  expiries. Strikes run from about −2.5 to +1.2 standard deviations, at a
  15% vol.
- Dividend yields come from SPX parity forwards: −0.0003, 0.0014 and 0.0030.
- VIX: the 4 parity forwards as futures, and 20 options on the January and
  February expiries.
- Run time: 3 s.

| Fit | v0 | κ | θ | σ | ρ | SPX RMSE | Futures RMSE | VIX options RMSE |
|---|---|---|---|---|---|---|---|---|
| SPX only | 0.0187 | 3.66 | 0.0663 | 1.20 | −0.71 | 0.28 | 0.105 | 0.095 |
| Joint (weights 1 1 1) | 0.0020 (at bound) | 16.1 | 0.0492 | 1.74 | −0.90 | 1.27 | 0.015 | 0.014 |

- **SPX alone fits SPX well but misses VIX.** The SPX-only fit prices SPX to
  0.28 index points, but its VIX futures are about 2.5 points too low.
- **The joint fit trades SPX for VIX.** It fits VIX futures and options well
  only by pushing v0 to its lower bound and κ up. SPX then suffers: the
  1-month upside calls are much too cheap (8.4 against 23.6 at the 7550
  strike). This is the usual Heston failure on joint fits.

## Cont–Kokholm joint fit: did not finish

- **Run.** It used the same data with
  `start 0.025 0.045 2.5 1.5 2.0 5.0 0.3 -0.7 10.0 -0.05 0.05` and the bounds
  of `fixtures/vix_joint_skewed_ck.txt`, with 32,768 paths.
- **It was stopped.** After about 35 minutes of computing it was stopped for
  low system memory, before it wrote output.
- **To rerun with fewer paths:**

```
build\gfortran_C983BD113DCA31CD\app\vix_joint_fit.exe ck 8192 < fixtures\vix_joint_20261218_ck.txt
```

## Inputs and reproduction

| File | What it is |
|---|---|
| `fixtures/yahoo_vix_20261218.csv` | Yahoo VIX chain: all expiries, contracts that last traded on 2026-12-18 |
| `fixtures/yahoo_spx_20261218.csv` | Yahoo SPX chain: the 2027-01-15, 02-19 and 03-19 expiries, contracts that last traded on 2026-12-18 |
| `fixtures/risvix_vix_options_20261218.txt` | input to `risvix_vix_options` |
| `fixtures/vix_joint_20261218.txt` | input to `vix_joint_fit` (Heston) |
| `fixtures/vix_joint_20261218_ck.txt` | input to `vix_joint_fit ck` |
| `fixtures/vix_joint_20261218_heston_model.txt`, `fixtures/vix_joint_20261218_ck_model.txt` | start, lower, upper and weights lines of the two joint inputs |

- **What the chains keep.** They keep these columns from
  `xget_option_prices.py` output: contractSymbol, lastTradeDate, strike,
  lastPrice, volume, openInterest, option_type, expiration. Bid, ask and
  Yahoo's implied vols were zero or unusable on the weekend download.
- **Data terms.** The chain data is Yahoo Finance's and subject to its
  terms; it is included only so these results can be checked.

### Downloading a new date

```
python c:\python\public_domain\github\Yahoo-Option-Prices\xget_option_prices.py "^VIX" VIX_all.csv
python c:\python\public_domain\github\Yahoo-Option-Prices\xget_option_prices.py "^SPX" SPX.csv --expiry 20270115:20270430
```

Get the index levels, the SPX close and ^IRX from yfinance, for example
`yf.Ticker("^VIX3M").history(period="5d")`.

For a daily archive, `python tools\yahoo_daily_snapshot.py` saves the SPX,
SPY, VIX and VXX chains (every expiration within 450 days, all columns,
including bid and ask) and the index levels to `c:\data\yahoo_options\YYYYMMDD\`.
Run it on weekday evenings after 16:45 New York time, when the bids and asks are live.

The script also saves the last five daily bars of ES futures and the last
five settlements of VIX futures:
- `es_futures.csv`: the quarterly ES contracts and ES=F, from Yahoo.
- `vx_futures.csv`: the monthly and weekly VX contracts, from Cboe's files
  for each contract.

Cboe posts the day's VX settlement late in the evening. If the session date
is missing from `vx_futures.csv`, run the script again later with
`--futures-only`. That run refreshes only the futures files. It writes its
log to `info_futures.txt`, so `info.txt` is left as it was.

### Rebuilding the inputs from the chains

Both scripts read the chains with the defaults used here: trades after
20:00 UTC, 4.3% rate, and the expiries above. Each script's `--help` lists
the filters.

```
python tools\yahoo_risvix_input.py fixtures\yahoo_vix_20261218.csv 2026-12-18 fixtures\risvix_vix_options_20261218.txt --expiries 2027-01-20,2027-02-17,2027-03-17,2027-04-21 --alpha 0.751 --kappa 2.32 --indices 14.29 17.39 20.29 22.32
python tools\yahoo_vix_joint_input.py fixtures\yahoo_spx_20261218.csv fixtures\yahoo_vix_20261218.csv 2026-12-18 fixtures\vix_joint_20261218.txt --spot 7301.33 --tail fixtures\vix_joint_20261218_heston_model.txt
python tools\yahoo_vix_joint_input.py fixtures\yahoo_spx_20261218.csv fixtures\yahoo_vix_20261218.csv 2026-12-18 fixtures\vix_joint_20261218_ck.txt --spot 7301.33 --tail fixtures\vix_joint_20261218_ck_model.txt
```

These commands regenerate the three committed inputs byte for byte.

### Running the fits

```
fpm run --profile release risvix_vix_options < fixtures\risvix_vix_options_20261218.txt
fpm run --profile release vix_joint_fit < fixtures\vix_joint_20261218.txt
fpm run --profile release vix_joint_fit -- ck 8192 < fixtures\vix_joint_20261218_ck.txt
```

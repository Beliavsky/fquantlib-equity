# Calendar effects in VIX futures prices

Does the VIX futures curve price calendar effects in VIX? And should a carry
trade, short the contracts with the most negative roll-down, adjust for
them? `tools/vx_seasonal.py` tests three effects:

- **annual seasonality** of spot VIX;
- **holidays** in a contract's settlement window;
- **presidential elections.**

```
python tools/vx_seasonal.py spy_gspc_vix_indices.csv vx_panel.csv
```

The data are the 151 monthly contracts in `vx_panel.csv` (2013–2025; see
[VIX_FUTURES_HISTORY.md](VIX_FUTURES_HISTORY.md)) and spot VIX. Standard
errors are clustered by year (13 clusters).

## Ingredients

- **Annual seasonal of spot VIX.**
  - Two annual harmonics in the trading-day position in the year,
    (rank − ½)/(trading days in the year). The first trading day of a year
    gets the same value whether it is January 2, 3 or 4.
  - Estimated on daily changes of log VIX with weekday and holiday dummies,
    over 1990–2012, before the futures sample.
  - In % by month: Jan −1.8, Feb −1.6, Mar −0.7, Apr −1.7, May −4.5,
    Jun −6.4, Jul −4.5, Aug +0.9, Sep +6.3, Oct +8.0, Nov +5.2, Dec +0.8.
  - It is not significant on its own (see
    [VIX_ELASTICITY.md](VIX_ELASTICITY.md)).
- **Holidays of a contract.** The settlement value is a VIX computed from
  options expiring 30 days later. The holiday count is the number of
  weekdays in that window that are not trading days. Mean by expiry month:

  | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
  |---|---|---|---|---|---|---|---|---|---|---|---|
  | 0.6 | 0.5 | 0.7 | 0.2 | 1.2 | 1.2 | 0.0 | 1.0 | 0.0 | 0.0 | 1.1 | 2.4 |

  December contracts span Christmas and New Year.
- **Election dummy:** September and October expiries in presidential years.
  Their windows reach the election.

## 1. Does the curve price them?

For each date and each interior contract, the **curvature residual** is
the contract's log price minus the linear interpolation, in maturity, of
its two neighbours' log prices. Average curvature at each maturity is
removed with 30-day bucket dummies. A seasonal or holiday effect priced
into one expiry shows up as a bump at that contract.

Residual by expiry month, % (t across years; 19,345 date–contract pairs):

| Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|
| +0.92 (4.0) | +0.09 | −0.21 | +0.22 | −0.17 | −0.39 (−3.2) | +0.57 (7.6) | −0.56 (−8.6) | −0.39 | +1.62 (2.0) | +0.15 | −1.95 (−9.6) |

Regressing the residual on the same curvature of the three regressors:

| regressor | coefficient | se |
|---|---|---|
| holidays (log price per holiday) | −0.0072 | 0.0005 |
| election | +0.0097 | 0.0048 |
| spot seasonal (1 = fully priced) | 0.08 | 0.04 |

- **Holidays are priced, sharply.** Each holiday in the settlement window
  takes about 0.75% off the contract. December (2.4 holidays) sits about 2%
  below its neighbours. The holiday-free July sits above its neighbours,
  with June and August, which have holidays, on either side.
- **Elections are priced.** The October contract's bump, by expiry year:

  | 2013 | 2014 | 2015 | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 |
  |---|---|---|---|---|---|---|---|---|---|---|---|
  | +0.8 | +0.2 | +0.0 | +1.4 | +0.7 | +1.6 | +0.5 | +5.8 | +0.9 | +1.2 | +0.7 | +9.4 |

  The averaged loading (+1%) understates the big two, 2020 and 2024. Away
  from election years, October is still mildly high.
- **The annual cycle is barely priced.** After holidays and elections, the
  futures carry about 8% of the 1990–2012 spot seasonal (se 4%). The market
  does not price a summer lull and an autumn peak to any material degree.

## 2. Was it right not to?

Regress the log of the final settlement over the futures price h days
earlier on two things: the spot seasonal step between the two dates, and
the contract's holiday count. If the curve ignores a real seasonal, the
coefficient on the step is 1. If the seasonal is not real, or is priced,
it is 0.

| h | mean log(settle/F) | seasonal step | holidays |
|---|---|---|---|
| 30 | −0.081 (0.024) | 0.39 (0.50) | +0.023 (0.022) |
| 60 | −0.105 (0.033) | 0.14 (0.31) | −0.009 (0.026) |
| 120 | −0.165 (0.043) | −0.01 (0.33) | +0.021 (0.026) |

- **Holidays:** priced correctly. Settlements show no extra holiday effect
  beyond the futures price.
- **Seasonal:** the coefficients are near 0 and could not reject 1 either.
  151 settlements, dominated by a handful of spikes, cannot settle the
  annual seasonal ex post.
- **The constant is the volatility risk premium:** futures settle 8–16%
  below their price one to four months earlier.

## 3. Carry with calendar adjustment

From each monthly expiry to the next, the dependent variable is the log
change of each contract with up to 260 days to run, demeaned across
contracts on the date. Demeaning makes it the question of which contract
to short, with the market move removed. The regressors, all demeaned the
same way:

- **roll-down:** today's curve, with spot VIX at maturity 0, read at the
  contract's maturity one month on, minus its price;
- **seasonal step:** s(T) − s(T − Δ);
- **holiday step:** hol(T) − hol(T − Δ).

994 contract-months:

| regressors | roll-down | seasonal step | holiday step |
|---|---|---|---|
| roll-down | 0.30 (0.11) | | |
| + seasonal | 0.29 (0.12) | −0.07 (0.06) | |
| + holidays | 0.32 (0.14) | −0.09 (0.06) | −0.0030 (0.0012) |

- **Carry works cross-sectionally.** About 30% of the relative roll-down is
  realized relative to the other contracts.
- **The holiday step is significant, with the predicted sign.**
  - A contract whose window has more holidays than the curve point it
    rolls to is priced low for a reason that persists to settlement.
  - Raw roll-down counts that as carry that won't be earned: about 0.3%
    per holiday after scaling.
  - Concretely, the contract after December looks steep against
    December. Remove the holiday marking before ranking.
- **The annual seasonal adds nothing.** Its coefficient is near zero, with
  the wrong sign.

## For a carry strategy

- **Adjust roll-down for holidays and elections.** Before ranking contracts
  by carry, add back about 0.75% of log price per holiday in each
  contract's settlement window. Treat an election-window contract's bump,
  which can be 5–10%, as event pricing rather than carry. The December
  contract and the one after it are the usual cases.
- **Don't adjust for the annual cycle.** The market barely prices it, and
  neither history nor the carry regressions show that it should.
- **Weekday effects in spot VIX don't reach settlement,** which is always
  on a Wednesday. They matter only for marking positions against spot.

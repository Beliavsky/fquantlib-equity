# Fixed cash dividends with supplied local volatility

This is a **qf-equity extension**, not a QuantLib port.
`qf_local_vol_strip:local_vol_strip` wraps the supplied spot-local-volatility
finite-difference engine for mixed calls and puts at one maturity.
Use the same `cash_dividends` schedule and `exercise_schedule` as the
scalar engine. The callback accepts calendar time in years, actual
spot, and a read-only context. Contract solves are independent;
this interface does not promise a batching speedup.

The spot transition is `S_after = max(S_before - cash, 0)`. The local-vol
function describes diffusion between jumps, including at spots reached
after a jump. Cash times are forward year fractions, strictly increasing,
and no later than maturity. A supplied forward rate path with unchanged
rates across a knot can align the mesh to a volatility regime change.

- `exercise_before_cash=.true.` values coincident Bermudan exercise at
  the pre-drop spot and continuation at the post-drop spot. The default
  `.false.` evaluates both at the post-drop spot. This only affects
  dates with a scheduled exercise decision and a cash event. American
  exercise permits a decision just before and just after an interior drop.
- `expiry_before_cash=.true.` settles before a cash event exactly at
  maturity, without applying the terminal drop. `.false.` settles after
  the drop. A coincident cash event still returns invalid input if this
  flag is omitted. For American exercise with post-drop settlement,
  exercise immediately before the drop is still permitted.
- The two optional flags are also supported by the scalar
  `local_vol_fd_price` and `local_vol_fd_price_with_context` interfaces.
  With no cash, the flags do not affect results. With interior cash,
  omitting the exercise flag preserves prior post-drop Bermudan behavior.

## Verification

```sh
fpm run --profile release local_vol_cash_demo
fpm test --profile release test_local_vol_cash_strip
python tools/check_local_vol_cash_oracle.py
```

The synthetic test starts at spot 100, rate 8%, no continuous yield,
and has a $10 drop at time 0.375. Volatility is 20% until time 0.125;
from then until the dividend, the state-dependent diffusion matches a
common-forward 90/10 mixture with component volatility rates of 20% and
60%. After the dividend, volatility is 22%. The main expiry is 0.75
with a single optional Bermudan exercise on the ex-date.

| ATM contract | European | Bermudan before drop | Bermudan after drop |
|:--|--:|--:|--:|
| Call | 5.88167 | 7.59514 | 5.88167 |
| Put | 9.76258 | 9.76258 | 10.70424 |

These are independently integrated expectations using the pre-drop
mixture distribution and exact Black–Scholes continuation at the
post-drop spot. The regression covers strikes 85, 100 and 115 on each
right and checks that American call prices equal the before-drop
Bermudan values in this model. It also checks both expiry conventions.
At expiry on the drop and for positive strikes, European call
settlement satisfies `C_after(K)=C_before(K+cash)`; for puts the
absorbing floor gives `P_after(K)=P_before(K+cash)-P_before(cash)`.
Fortran prices match the independent examples within $0.0015 per share.
Two-event tests also include an expiry-coincident drop.

This adds **pricing** for a supplied volatility function and specified
cash jumps. It does not calibrate an eSSVI/Dupire surface from market
European prices with cash dividends, nor simply attach a jump to a
continuous-carry fit and claim recovery of quoted prices.

"""Independent quadrature for the one-drop local-volatility cash demo."""
from math import erfc, exp, fsum, log, pi, sqrt

SPOT, RATE, EX_DATE, EXPIRY, CASH = 100.0, 0.08, 0.375, 0.75, 10.0


def payoff(side, stock, strike):
    return max(0, side*(stock-strike))


def continuation(side, y, strike):
    horizon = EXPIRY-EX_DATE
    df = exp(-RATE*horizon)
    if y == 0:
        return payoff(side, y, strike)*df
    sd = 0.22*sqrt(horizon)
    d1 = (log(y/strike)+RATE*horizon)/sd+sd/2
    d2 = d1-sd
    return side*(y*erfc(-side*d1/sqrt(2))-strike*df*erfc(-side*d2/sqrt(2)))/2


def oracle(side, strike, intervals):
    step = 20/intervals
    columns = [[], [], [], [], []]
    for mass, var in ((0.9, 0.015), (0.1, 0.095)):
        for j in range(intervals):
            z = -10+(j+0.5)*step
            x = SPOT*exp(RATE*EX_DATE-var/2+sqrt(var)*z)
            y = max(0, x-CASH)
            u = continuation(side, y, strike)
            g_pre, g_post = (payoff(side, s, strike) for s in (x, y))
            weight = mass*exp(-z*z/2-RATE*EX_DATE)*step/sqrt(2*pi)
            for col, v in zip(columns, (u, max(g_pre,u), max(g_post,u), g_pre, g_post)):
                col.append(weight*v)
    return tuple(map(fsum, columns))


if __name__ == "__main__":
    print("side,strike,european,bermudan_before,bermudan_after,expiry_before,expiry_after")
    for side in (1, -1):
        for strike in (85, 100, 115):
            base, fine = (oracle(side, strike, n) for n in (40000, 80000))
            if max(abs(a-b) for a,b in zip(base, fine)) > 1e-6:
                raise ValueError("normal quadrature did not stabilize")
            print(f"{side},{strike},"+",".join(f"{v:.8f}" for v in fine))

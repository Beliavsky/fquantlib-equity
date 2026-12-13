"""Regenerate exact European and numerical Bermudan variance-clock anchors."""
from math import exp, log, pi, sqrt
from scipy.integrate import quad
from scipy.special import ndtr

S, K, T, H, R, Q, SIGMA = 99., 100., .2, .08, .07, .02, .27


def one_date_put(w0, w1):
    sd0 = SIGMA * sqrt(w0*H)
    rem = T-H
    sd1 = SIGMA * sqrt(w1*rem)

    def integral(z):
        spot = S*exp((R-Q)*H - sd0**2/2 + sd0*z)
        d1 = (log(spot/K)+(R-Q)*rem)/sd1 + sd1/2
        continuation = K*exp(-R*rem)*ndtr(sd1-d1) - spot*exp(-Q*rem)*ndtr(-d1)
        return max(K-spot, continuation)*exp(-z*z/2)/sqrt(2*pi)

    val, err = quad(integral, -12, 12, epsabs=2e-11, epsrel=2e-13, limit=500)
    assert err < 1e-8
    return exp(-R*H)*val


if __name__ == "__main__":
    print("front-loaded variance:", one_date_put(1.6, .6))
    print("back-loaded variance: ", one_date_put(.4, 1.4))

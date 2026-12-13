"""Independent RK4 check of the two-regime Heston reference values."""
import numpy as np
from scipy.integrate import simpson

A = (1.6, .035, .44, -.72)
B = (3.1, .075, .72, -.35)
S, R, Q, V0 = 100., .037, .012, .041
K = np.array([85., 100., 120.])

def eu(t, regimes, step=1/800):
    u = np.linspace(0, 240., 14401)
    z = u - .5j
    g = np.zeros_like(z)
    hh = np.zeros_like(z)
    for lo, hi, (k, theta, sigma, rho) in reversed(regimes):
        h = min(t, hi)-lo
        if h <= 0:
            continue
        n = int(np.ceil(h/step))
        dt = h/n
        lin = rho*sigma*1j*z-k
        src = -.5*(z*z+1j*z)
        def deriv(y):
            return .5*sigma*sigma*y*y+lin*y+src
        for _ in range(n):
            d1 = deriv(g)
            g2 = g+.5*dt*d1
            d2 = deriv(g2)
            g3 = g+.5*dt*d2
            d3 = deriv(g3)
            g4 = g+dt*d3
            d4 = deriv(g4)
            hh += (k*theta*dt/6)*(g+2*g2+2*g3+g4)
            g += (dt/6)*(d1+2*d2+2*d3+d4)
    f = S*np.exp((R-Q)*t)
    cf = np.exp(hh+V0*g)
    integ = np.real(np.exp(1j*u*np.log(f/K[:,None]))*cf)/(u*u+.25)
    return np.exp(-R*t)*(f-np.sqrt(f*K)*simpson(integ,x=u)/np.pi)

if __name__ == '__main__':
    for left,right,wanted in (
        (A,B,(19.396187391,9.324662077,2.134923973)),
        (B,A,(19.860273637,9.964012045,2.761234622)),
    ):
        got = eu(1.,((0.,.5,left),(.5,1.,right)))
        print(got)
        np.testing.assert_allclose(got,wanted,atol=3e-8,rtol=0)

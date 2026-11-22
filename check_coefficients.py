"""Independent recomputation of I_d = (-1)^(d+1) int Phi(t)^d [s^d] log Phi(t+s) dt, d=3..11.
Different route from certify.py: Taylor coefficients by a Cauchy sum on |s|=r of the principal log of
Phi(t+s)/Phi(t) (no Hermite recursion, no log-series identity), Phi from mpmath erfc, and composite
Gauss-Legendre in t on [-9,9]. Compares with the certified table."""
import mpmath as mp
from numpy.polynomial.legendre import leggauss
mp.mp.dps = 30
TABLE = {3: (68916111927, 68916111928), 4: (10488681002, 10488681003), 5: (286941650, 286941651),
         6: (-201851127, -201851126), 7: (-12436865, -12436864), 8: (8260273, 8260274),
         9: (642303, 642304), 10: (-421969, -421968), 11: (-34940, -34939)}
N, r = 64, mp.mpf("0.25")
pts = [r * mp.expj(2 * mp.pi * k / N) for k in range(N)]
Phi = lambda z: mp.erfc(-z / mp.sqrt(2)) / 2

def coeffs(t):
    p = Phi(t)
    g = [mp.log(Phi(t + s) / p) for s in pts]
    return p, [mp.re(mp.fsum(g[k] * mp.expj(-2 * mp.pi * m * k / N) for k in range(N))) / N / r**m for m in range(12)]

xg, wg = leggauss(24)
tot = {d: mp.mpf(0) for d in TABLE}
edges = [mp.mpf(a) / 2 for a in range(-18, 19)]
for a, b in zip(edges[:-1], edges[1:]):
    for x, w in zip(xg, wg):
        t = (a + b) / 2 + (b - a) / 2 * mp.mpf(x)
        p, c = coeffs(t)
        for d in TABLE:
            tot[d] += (b - a) / 2 * mp.mpf(w) * (-1) ** (d + 1) * p**d * c[d]
for d in TABLE:
    v = tot[d] * 10**12
    lo, hi = TABLE[d]
    print(d, mp.nstr(v, 14), lo, hi, "IN" if lo <= v <= hi else "OUT", flush=True)

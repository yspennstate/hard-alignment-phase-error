"""Independent check of the sign in Proposition 5.1. For the flat template, the score is c*E max_j (Z_j + u x_j(theta)),
Z iid N(0,1), x_j(theta) = sqrt(2/d) cos(theta + 2 pi j/d). Compare theta = pi/d (half step) with theta = 0 (truth)
by direct quadrature of E max = int_0^inf (1-F) - int_-inf^0 F, F(t) = prod_j Phi(t - u x_j).
Prediction from the certified I_d: Emax(pi/d) - Emax(0) ~ -2 u^d A^d d 2^(1-d) I_d (A^d = (2/d)^(d/2))."""
import mpmath as mp
mp.mp.dps = 40

def emax(d, u, th):
    xs = [mp.sqrt(mp.mpf(2) / d) * mp.cos(th + 2 * mp.pi * j / d) for j in range(d)]
    F = lambda t: mp.fprod(mp.ncdf(t - u * x) for x in xs)
    return mp.quad(lambda t: 1 - F(t), [0, 2, 5, 10, mp.inf]) - mp.quad(F, [-mp.inf, -10, -5, -2, 0])

I = {6: mp.mpf("-0.0002018511265"), 5: mp.mpf("0.000286941650")}
for d in (6, 5):
    for u in (mp.mpf(1), mp.mpf("0.5"), mp.mpf("0.3")):
        diff = emax(d, u, mp.pi / d) - emax(d, u, 0)
        pred = -2 * u**d * (mp.mpf(2) / d) ** (mp.mpf(d) / 2) * d * mp.mpf(2) ** (1 - d) * I[d]
        print(d, float(u), mp.nstr(diff, 8), "pred", mp.nstr(pred, 8), "ratio", mp.nstr(diff / pred, 6))

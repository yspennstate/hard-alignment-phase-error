"""Certify the first angular coefficient for a flat unit template.

Integer endpoints denote multiples of 10^-45. Only exp uses Decimal's
correctly rounded transcendental implementation. The error bounds are
derived in Section 5 of the paper.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import factorial

S = 10**45
ONE = (S, S)
ZERO = (0, 0)
DEGREES = range(3, 12)
ORDER = 16
STEP = 128
LIMIT = 10


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def neg(a):
    return (-a[1], -a[0])


def times(a, b):
    products = [x*y for x in a for y in b]
    return (min(products)//S, -((-max(products))//S))


def scale(a, p, q=1):
    if p < 0:
        return scale(neg(a), -p, q)
    return (a[0]*p//q, -((-a[1]*p)//q))


def rational(p, q=1):
    return scale(ONE, p, q)


def atan_bounds(n):
    terms = [F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(42)]
    partial = sum(terms)
    return partial, partial + F(1, 85*n**85)


def normalizer():
    a, b = atan_bounds(5), atan_bounds(239)
    pi_lo, pi_hi = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
    # Machin's identity. Guard the stated bound by exact rational squares.
    lo = 398942280401432677939946059934381868475858631
    assert 2*pi_hi*lo**2 < S**2 < 2*pi_lo*(lo+1)**2
    return lo, lo+1


def normal_values(i, norm):
    """Return enclosures of phi and Phi at i/STEP."""
    t2_num, t2_den = i*i, STEP**2
    with localcontext() as ctx:
        ctx.prec = 85
        x = -Decimal(t2_num) / Decimal(2*t2_den)
        e = int(x.exp()*S)
    phi = times(norm, (max(0, e-1), e+2))
    term = ONE
    series = ONE
    for j in range(1, 161):
        term = scale(term, t2_num, t2_den*(2*j+1))
        series = plus(series, term)
    next_term = scale(term, t2_num, t2_den*323)
    series = (series[0], series[1] + 2*next_term[1])
    offset = scale(times(phi, series), i, STEP)
    cdf = plus(rational(1, 2), offset)
    return phi, (max(0, cdf[0]), min(S, cdf[1]))


def integrands(i, norm):
    phi, cdf = normal_values(i, norm)
    powers = [ONE]
    hermites = [ONE, rational(i, STEP)]
    kmax = max(DEGREES)
    for j in range(1, kmax):
        powers.append(times(powers[-1], cdf))
        hermites.append(plus(scale(hermites[-1], i, STEP),
                             scale(hermites[-2], -j)))
    c, log = [ONE], [ZERO]
    for k in range(1, kmax+1):
        derivative = times(times(phi, powers[k-1]), hermites[k-1])
        c.append(scale(derivative, (-1)**(k-1), factorial(k)))
        correction = ZERO
        for j in range(1, k):
            correction = plus(correction, scale(times(log[j], c[k-j]), j))
        log.append(plus(c[k], scale(correction, -1, k)))
    return {k: scale(log[k], (-1)**(k+1)) for k in DEGREES}


def integral_weight(j):
    poly = [F(1)]
    for i in range(ORDER+1):
        if i == j:
            continue
        new = [F(0)]*(len(poly)+1)
        for k, coef in enumerate(poly):
            new[k] -= coef*i/(j-i)
            new[k+1] += coef/(j-i)
        poly = new
    return sum(c*F(ORDER**(k+1), k+1) for k, c in enumerate(poly))/STEP


def main():
    weights = [integral_weight(j) for j in range(ORDER+1)]
    for degree in range(ORDER+1):
        assert sum(w*j**degree for j, w in enumerate(weights)) == F(
            ORDER**(degree+1), (degree+1)*STEP)
    norm = normalizer()
    integrals = {k: ZERO for k in DEGREES}
    for i in range(-LIMIT*STEP, LIMIT*STEP+1):
        w = weights[(i+LIMIT*STEP) % ORDER]
        if i == LIMIT*STEP:
            w = weights[ORDER]
        elif i != -LIMIT*STEP and (i+LIMIT*STEP) % ORDER == 0:
            w += weights[ORDER]
        for k, value in integrands(i, norm).items():
            integrals[k] = plus(integrals[k], scale(value, w.numerator, w.denominator))
    print("d   certified lower and upper bounds (integer endpoints / 10^12)")
    for k in DEGREES:
        interp = F(2*LIMIT * 5**k * factorial(ORDER), STEP**(ORDER+1))
        tail = F(1, 10**15)
        err = interp + tail
        total = plus(integrals[k], (-rational(err.numerator, err.denominator)[1],
                                     rational(err.numerator, err.denominator)[1]))
        lower, upper = scale(total, 10**12, S)
        assert (lower > 0) == (k in (3, 4, 5, 8, 9))
        assert (upper < 0) == (k in (6, 7, 10, 11))
        print(f"{k:2d}  {lower:15d}  {upper:15d}")


if __name__ == "__main__":
    main()

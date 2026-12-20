"""Recompute the two matrices and all seven rows in reflection.md, section 4."""
from fractions import Fraction as F
from math import comb, factorial


def require(ok, item):
    if not ok:
        raise ValueError(item)


def alpha(j):
    return F(comb(2*j, j), 4**j)


def residue(x, M):
    return x.numerator * pow(x.denominator, -1, M) % M


def column(p, j):
    # Interpolate the twelve rational samples using Newton differences.
    values = [sum((-1)**i * (alpha(p*k+i)/alpha(k))**2 *
                  (p*k+i+F(1, 4))**j for i in range(p)) for k in range(12)]
    poly, basis = [F(0)]*12, [F(1)]
    for t in range(12):
        for i, b in enumerate(basis):
            poly[i] += values[0]*b/factorial(t)
        values = [v-u for u, v in zip(values, values[1:])]
        basis = [a-t*b for a, b in zip([0]+basis, basis+[0])]
    # Divisor on z^k is z^(k+2) + (z+1/2)^2 (z+1)^k.
    for k in range(9, -1, -1):
        lead = poly[k+2]/2
        poly[k+2] -= lead
        for i in range(k+1):
            for t, b in enumerate([F(1, 4), 1, 1]):
                poly[i+t] -= lead*comb(k, i)*b
    require(not any(poly[2:]), "division")
    return tuple(residue(u, p**12) for u in (poly[0]-poly[1]/4, poly[1]))


def endpoint(p, half, P, step, M):
    m = p**3-2 if half else 1
    sigma = (-1)**((p-1)//2) if half else 1
    if step:
        t = (sigma*p**2)**step
        P = [a-t*b for a, b in zip([0]*step+P, P+[0]*step)]
    lengths = [(m*p**k+1)//2 if half else m*p**k for k in range(len(P))]
    # Exact recurrence for the central binomial number, unit inversions mod p^M.
    mod = p**M
    base, central, power, total, result = pow(-16, -1, mod), 1, 1, 0, 0
    for i, n in enumerate(lengths):
        for k in range(lengths[i-1] if i else 0, n):
            term = power * pow(central, 2, mod) % mod
            total = (total+term) % mod
            central = central*(4*k+2)//(k+1)
            power = power*base % mod
        if not i:
            b = term*m*m*pow(4, -1, mod) if half else power*central**2*m*m
        result += P[i]*total
    return -result*pow(b, -1, mod) % mod


for p, matrix, P in [(3, ((0, 348782), (491043, 0)), [3, 0, 1]),
                     (5, ((2513488, 0), (0, 241627135)), [5, 2, 1])]:
    L = tuple(zip(column(p, 0), column(p, 1)))
    require(L == matrix, (p, L))
    (a, b), (c, e) = L
    require((a*e-b*c-P[0]) % p**12 == (a+e+P[1]) % p**12 == 0, p)
    print("p", p, "L", L)
    rows = ([(P, 0, 7, 1161, 1026), (P, 1, 9, 10935, 10935),
             (P, 2, 11, 157464, 19683)] if p == 3 else
            [(P, 0, 7, 1750, 76375), (P, 1, 9, 828125, 1125000),
             ([-a, 1], 0, 6, 2200, 13425), ([-a, 1], 1, 8, 268750, 121875)])
    for R, step, M, x, y in rows:
        pair = tuple(endpoint(p, half, R, step, M) for half in (False, True))
        sign = 1 if p == 3 and step == 1 else -1
        require(pair == (x, y) and (x-sign*y) % p**M == 0, (R, step, pair))
        print("degree", len(R)-1, "step", step, "M", M, "S,F", pair, "sign", sign)

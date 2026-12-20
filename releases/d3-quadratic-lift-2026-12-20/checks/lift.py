"""Verification of the split recurrence and its fixed-point identity.
Python 3.9+. The direct summation and unit-root routines are adapted
from the first deformed cubic preprint. No digit transfer is used.
"""
from fractions import Fraction as F
from math import comb, isqrt


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def direct(n, lam, p, mod, full=False):
    # Keep a common unit denominator throughout the running sum.
    # Negative displacements, exact zeros and carries are permitted.
    m = n-1 if full else (n-1)//2
    (x, u), (y, v1), (z, s) = [F(t).as_integer_ratio() for t in lam]
    denom = 8*u*v1*s
    require(denom % p, 'parameter denominator')
    a = b = total = 1
    v = 0
    for j in range(1, m+1):
        w = 2*j-1
        top = (w*u-x*n)*(w*v1-y*n)*(w*s-z*n)
        low = denom*j**3
        if top == 0:
            break
        while top % p == 0:
            top //= p
            v += 1
        while low % p == 0:
            low //= p
            v -= 1
        require(v >= 0, 'nonintegral term')
        a = a*top % mod
        b = b*low % mod
        total = (total*low + a*pow(p, v, mod)) % mod
    return total * pow(b, -1, mod) % mod


def cm(p, mod):
    x = next(a for a in range(1, isqrt(p)+1, 2) if isqrt(p-a*a)**2 == p-a*a)
    trace = 4*x*x-2*p
    u = trace
    for _ in range(mod.bit_length().bit_length()+2):
        u = (u-(u*u-trace*u+p*p)*pow(2*u-trace, -1, mod)) % mod
    require(u % p and (u*u-trace*u+p*p) % mod == 0, 'Hensel')
    return u


def rational_fixed_point(h):
    # Coefficients of v, v^2, uv in the polynomial of two upper shifts.
    first = pure = mixed = F(0)
    a = b = c = F(0)
    for k in range(1, h+1):
        j = F(2, 2*k-1)
        c += b*j
        b += j
        a += F(1, h+k)
        w = (-1)**k*comb(h, k)*comb(h+k, k)*F(comb(2*k, k), 4**k)
        first += w*b
        pure += w*c
        mixed += w*a*b
    require(first == 0 and pure == 2*mixed, ('derivatives', h))


def harmonic(p, r):
    n = p**r
    return sum(pow(j, -2, n) for j in range(1, (n-1)//4+1) if j % p) % n


def euler(k):
    a = [1]
    for i in range(1, k//2+1):
        a.append(-sum(comb(2*i, 2*j)*t for j, t in enumerate(a)))
    return a[-1]


def q(t):
    return 3*sum(x*x for x in t)+sum(t)**2


def run(p, m, depth):
    mod = p**(3*depth+2)
    mu = cm(p, mod)
    zero = (0, 0, 0)
    triples = [zero, (1, 0, 0), (1, 1, 1), (1, -2, 0), (2, 0, 0),
               (1, -1, 0), (1, -1, 2), (-3, 2, 4), (0, 6, -1),
               (F(1, 2), F(-5, 3), F(1, 4)), (F(1, 3), F(-2, 3), F(-2, 3))]
    require(q(triples[3]) == q(triples[4]) == 16, 'test pair')
    prev = [direct(m, t, p, mod) for t in triples]
    prev_full = direct(m, zero, p, mod, True)
    nonunits = 0
    for r in range(1, depth+1):
        n = m*p**r
        prec = p**(3*r)
        d = harmonic(p, r)
        j = p**(r-1)*(p-1)-2
        if j <= 300:
            require((4*euler(j)-d) % (p**r) == 0, ('Euler', p, r))
        now = [direct(n, t, p, mod) for t in triples]
        for x, y, t in zip(now, prev, triples):
            nonunits += int(y % p == 0)
            val = F(q(t))
            rhs = y*mu*(1+n*n*d*val.numerator*pow(48*val.denominator, -1, prec))
            require((x-rhs) % prec == 0, ('recurrence', p, m, r, t))
        require((now[3]*prev[4]-now[4]*prev[3]) % prec == 0,
                ('equal quadratic values', p, m, r))
        full = direct(n, zero, p, mod, True)
        require((full-mu*prev_full) % prec == 0, ('full', p, m, r))
        prev_full, prev = full, now
    return len(triples)*depth, nonunits


if __name__ == '__main__':
    for h in range(0, 122, 2):
        rational_fixed_point(h)
    print('EXACT_HESSIAN_OK 61 even degrees through 120')
    count = nbad = layers = 0
    for p, depth in [(5, 6), (13, 4), (17, 3), (29, 3), (37, 2), (41, 2),
                     (53, 2), (61, 2), (73, 2), (97, 2), (149, 2), (241, 2)]:
        for m in (1, 3, 5, 7):
            if m % p:
                r = depth if m == 1 else (max(1, depth-2) if p < 53 else 1)
                cases, nonunits = run(p, m, r)
                count += cases
                nbad += nonunits
                layers += r
    require(nbad, 'nonunit tests missing')
    print('LIFT_OK', count, 'cases, including', nbad, 'nonunit lower sums')
    print('FULL_AND_EQUAL_FORM_OK', layers, 'layers each')

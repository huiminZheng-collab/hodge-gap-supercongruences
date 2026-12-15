"""Exact checks for the odd primary calculation. Python 3.10+, standard library.

A coefficient at index 3 or 7 modulo eight is stored after dividing by
b = -2*sqrt(-2). All other coefficients are ordinary integers.
Run python -B odd_primary.py or python -B -O odd_primary.py.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


def coefficients(n):
    ans = [0]*(n+1)
    quotients = [(1, 1, (-1, 12, -5)), (3, 1, (5, 0, 1)),
                 (5, 4, (-5, 12, -1)), (7, -4, (1, 0, 5))]
    for start, factor, exps in quotients:
        poly = [0]*(n+1)
        check(sum(d*e for d, e in zip((8, 16, 32), exps)) == 24*start, "initial order")
        poly[start] = factor
        for d, e in zip((8, 16, 32), exps):
            for step in range(d, n+1, d):
                for _ in range(abs(e)):
                    if e > 0:
                        for i in range(n, step-1, -1):
                            poly[i] -= poly[i-step]
                    else:
                        for i in range(step, n+1):
                            poly[i] += poly[i-step]
        for i, a in enumerate(poly):
            check(a == 0 or i % 8 == start, "residue support")
            ans[i] += a
    return ans


def residual_checks():
    n = 27*384//12
    c = coefficients(n)
    for i in range(1, n+1):
        eps = (0, 1, 0, -1)[i % 4]
        check(((i**4-eps*i**2)*c[i]) % 5 == 0, ("self twist", i))
    print("STURM level=256 weight=27 bound=864 verified")
    expected = {3: 1, 5: 4, 17: -10, 241: -10, 257: -350, 769: -362}
    for q, value in expected.items():
        check(q > 1 and all(q % k for k in range(2, q) if k*k <= q), "primality")
        check(c[q] == value, ("coefficient", q))
    u, v = 257, 769
    a, b = u*u+1-c[u], v*v+1-c[v]
    check(u % 256 == v % 256 == 1 and (a, b) == (66400, 591724), "two tests")
    check(gcd(a, b) == 4 and a % v and b % u, "residual irreducibility tests")
    check(4*9-8 == 28 and 8*pow(9, -1, 11) % 11 == 7, "small projective tests")
    check((5**3-3*5) % 11 == 0, "order twelve")
    check(8*pow(9, -1, 5) % 5 == 2, "five rotation")
    check(241 % 16 == 17 % 16 == 1 and 241 % 5 == 1 and 17 % 5 == 2, "five axes")
    print("RESIDUAL_TESTS", expected)


def quaternion_group():
    i = (2, 0, 0, 3)
    j = (0, 1, 4, 0)
    ident = (1, 0, 0, 1)

    def times(g, h):
        a, b, c, d = g
        e, f, k, l = h
        return ((a*e+b*k) % 5, (a*f+b*l) % 5, (c*e+d*k) % 5, (c*f+d*l) % 5)

    def neg(g):
        return tuple(-x % 5 for x in g)

    lines = [i, j, times(i, j)]
    group = {ident, neg(ident), *lines, *map(neg, lines)}
    check(len(group) == 8 and all(times(a, b) in group for a, b in product(group, repeat=2)),
          "quaternion subgroup")
    for a, b in product(lines, repeat=2):
        u, _, _, v = times(a, b)
        check((u+v) % 5 == (-2*(a == b)) % 5, "traceless directions")
    return group


def matrices(l, n):
    """All allowed matrices modulo l^n, by independent lifts in three entries."""
    m = l**n
    low = quaternion_group() if l == 5 else {
        (a, b, c, d) for a, b, c, d in product(range(l), repeat=4)
        if (a*d-b*c) % l == 1
    }
    for aa, bb, cc, dd in low:
        for a in range(aa, m, l):
            for b in range(bb, m, l):
                if aa:
                    inv = pow(a, -1, m)
                    for c in range(cc, m, l):
                        yield a, b, c, (1+b*c)*inv % m
                else:
                    inv = pow(b, -1, m)
                    for d in range(dd, m, l):
                        yield a, b, (a*d-1)*inv % m, d


def weights(l, j, k):
    h, u = (8, 0) if l == 5 else (l*(l*l-1), l*l-1)
    if j == k == 0:
        return Fraction(h-u-1, h)
    if not j:
        return Fraction(u*(l-1), h*l**k)
    if not k:
        return Fraction(l**3-l**2, h*l**(3*j))
    return Fraction((l*l-1)*(l-1), h*l**(3*j+k))


def distribution(l, n):
    m = l**n
    h = 8 if l == 5 else l*(l*l-1)
    total = h*l**(3*n-3)
    val = [0]*m
    for j in range(1, n+1):
        for r in range(0, m, l**j):
            val[r] += 1
    actual = Counter()
    for a, b, c, d in matrices(l, n):
        check((a*d-b*c-1) % m == 0, "determinant")
        j = min(val[a-1], val[b], val[c], val[d-1])
        s = val[(a+d-2) % m]
        actual[j, s] += 1
    check(sum(actual.values()) == total, ("image size", l, n))
    predicted = Counter()
    for j in range(n):
        for k in range(n+1):
            predicted[j, min(n, 2*j+k)] += total*weights(l, j, k)
        predicted[j, n] += total*weights(l, j, n)/(l-1)
    predicted[n, n] = 1
    check(actual == predicted, ("distribution", l, n, actual, predicted))
    print("TRUNCATION", l, n, "COUNT", total, "CELLS", len(actual))


def main():
    residual_checks()
    for l, height in [(3, 4), (5, 3), (7, 2), (11, 2)]:
        for n in range(1, height+1):
            distribution(l, n)
    print("ODD_PRIMARY_OK")


if __name__ == "__main__":
    main()

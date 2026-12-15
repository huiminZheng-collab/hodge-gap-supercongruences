"""Exact algebra checks for the two surfaces and the lifting obstruction.

Reconstruct the Chern classes by Newton recursion, verify the rank-two
pairing with varying integral representatives, and check the numerical
exponents in the truncation argument. This is a test of formulas.
"""
from fractions import Fraction as Q
from math import comb, factorial
from random import Random


def require(t, label):
    if not t:
        raise ArithmeticError(label)


def chern(s):
    # Set H=0 and xi=1 by homogeneity in the part containing z.
    # Track the coefficients of 1,w,w^2 where w=mz. The virtual
    # Chern character of the universal bundle is exp(xi)*(s-w).
    c = [[Q(1), Q(0), Q(0)]]
    for i in range(1, s+1):
        row = [Q(0)]*3
        for j in range(1, i+1):
            a = (-1)**(j+1)
            for v, coeff in enumerate(c[i-j]):
                row[v] += a*s*coeff/i
                if v < 2:
                    row[v+1] -= a*j*(j-1)*coeff/i
        c.append(row)
    require(c[s] == [1, 1, Q(1, 2)], ("top class", s))
    require(c[1] == [s, 0, 0] and c[2] == [comb(s, 2), 1, 0], "low classes")
    k = c[1][0]-(s-1)
    q = comb(s-1, 2)-(s-1)*s+s*s-c[2][0]
    require(k*k*c[s][2] == Q(1, 2), "K-square")
    require(q*c[s][2]-c[2][1]*c[s][1] == -Q(1, 2), "Euler")


def pair(x, y):
    # a1,a2,b1,b2 with Gram blocks (0,-J;J,0) and Na_i=b_i.
    return -x[0]*y[3]+x[1]*y[2]+x[2]*y[1]-x[3]*y[0]


def det(row):
    return row[0]*row[3]-row[1]*row[2]


def test_block(p, t, rng):
    def perturb(j):
        v = [p*p*rng.randrange(-100, 101) for _ in range(4)]
        v[j] -= p
        v[j+2] += 1
        return v

    X = [perturb(i) for i in range(2)]
    Y = [perturb(i) for i in range(2)]
    m = (p+1)*p**t
    matrix = [2*m*pair([0, 0, x[0], x[1]], y) for x in X for y in Y]
    h = p**(t+2)
    require(all(x % h == 0 for x in matrix), "divisibility")
    lead = [x//h % p for x in matrix]
    require(lead == [0, 2, p-2, 0] and det(lead) % p == 4, "leading block")
    u, v, w, z = [rng.randrange(p) for _ in range(4)]
    outer = [u*w, u*z, v*w, v*z]
    require(det(outer) == 0 and any((x+y) % p for x, y in zip(outer, lead)),
            "rank one cancellation")
    r = t//2+2
    require(r <= t+3 <= 2*r and 2*(r-2) <= t < 2*(r-1), "Witt levels")


def upper(D):
    terms = [a-j for a in range(1, D) for j in range(a) if j+D >= 2*a]
    require(max(terms, default=0) == D//2, ("truncation", D))


def main():
    for s in range(4, 43):
        chern(s)
    rng = Random(20261215)
    for p in (17, 97, 113, 193, 257):
        for t in range(24):
            for _ in range(10):
                test_block(p, t, rng)
    for D in range(151):
        upper(D)
    for p in (3, 5, 7, 11, 13, 17, 31, 53):
        for h in range(1, 251):
            value = factorial(h)
            val = 0
            while value % p == 0:
                val += 1
                value //= p
            require(h-val >= min(h, p-1), "divided powers")
    print("NEWTON ranks 4..42   delta_K^2/(m^2 z^2) 1/2   delta_c2/(m^2 z^2) -1/2")
    print("PAIRINGS 1200   t 0..23   leading determinants 4   cancellation 0")
    print("TRUNCATION D 0..150   DIVIDED_POWERS samples 2000")


if __name__ == "__main__":
    main()

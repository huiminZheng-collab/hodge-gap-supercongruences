"""Legendre fibers on the level-256 elliptic surface. Standard library only."""
from collections import Counter
from itertools import product
from math import comb, isqrt


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def verify(p):
    require(p % 16 == 1 and all(p % i for i in range(2, isqrt(p)+1)), p)
    m = (p-1)//2
    d = next(x for x in range(2, p) if pow(x, m, p) == p-1)
    # Pairs are a + b*s with s^2=d.
    def mul(x, y):
        a, b = x
        c, e = y
        return ((a*c+d*b*e) % p, (a*e+b*c) % p)

    def minus(x, y):
        return ((x[0]-y[0]) % p, (x[1]-y[1]) % p)

    def sq(x):
        return mul(x, x)

    def one_minus(x):
        return minus((1, 0), x)

    def neg(x):
        return minus((0, 0), x)

    def frob(x):
        return (x[0], -x[1] % p)

    poly = [comb(m, i)**2 % p for i in range(m+1)]

    def hasse(lam):
        r = (0, 0)
        for a in reversed(poly):
            u, v = mul(r, lam)
            r = ((u+a) % p, v)
        return r

    field = list(product(range(p), repeat=2))
    roots = {x for x in field if hasse(x) == (0, 0)}
    eighth = {sq(sq(sq(x))) for x in field if x != (0, 0)}
    require(len(roots) == m and roots <= eighth, ("Deuring", p))
    require({one_minus(x) for x in roots} == roots, "one minus")
    require(all(x[1] for x in roots), "no rational parameter")
    squares = Counter(sq(w) for w in field)
    fourth = {}
    for w in field:
        fourth.setdefault(sq(sq(w)), []).append(w)
    pairs = set()
    fibers = Counter()
    for lam in roots:
        ws = fourth[mul(lam, one_minus(lam))]
        require(len(ws) == 4, ("fourth roots", lam))
        for w in ws:
            require(mul(w, one_minus(lam)) in squares, "square twist")
            u, v = sq(w), mul(minus(one_minus(lam), lam), w)
            require(sq(v) == mul(u, one_minus(mul((4, 0), sq(u)))), "base equation")
            pairs.add((lam, w))
            fibers[u, v] += 1
    require(all((one_minus(lam), neg(w)) in pairs for lam, w in pairs), "involution")
    require(len(fibers) == p-1 and set(fibers.values()) == {2}, "quotient")
    require(all((frob(u), frob(v)) in fibers and (u[1] or v[1])
                for u, v in fibers), "quadratic closed points")

    # Verify the extremal point count independently on one actual fiber.
    u, v = min(fibers)
    require(u not in ((0, 0), ((p+1)//2, 0), ((p-1)//2, 0)), "good chart")
    factor = mul((2, 0), one_minus(mul((2, 0), u)))
    total = 1
    for z in field:
        rhs = mul(factor, mul(minus(mul(u, sq(z)), (1, 0)), minus(mul(u, z), neg(v))))
        total += squares[rhs]
    require(total == (p-1)**2, ("actual fiber", u, v, total))
    print("p", p, "s^2", d, "roots", m, "fibers", len(fibers),
          "Fp", 0, "sample", (u, v), "points", total)


if __name__ == "__main__":
    for prime in (17, 97, 113):
        verify(prime)

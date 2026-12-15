"""Check the level-256 ray-character congruence beside odd_primary.py.

Use exact integers in Z[T]/(T^4+1) for the ideal coefficients, where
T reduces to -b at the chosen prime of Q(zeta_8) over five.
"""
import sys
from collections import Counter
from math import isqrt

sys.dont_write_bytecode = True
from odd_primary import check, coefficients


def delta(x):
    return (0, 1, -1, -1, 1)[x % 5]


def dyadic(x, y):
    check((x-y) % 2 == 1, ("dyadic unit", x, y))
    if x % 2:
        return (y//2 * pow(x, -1, 4)) % 4
    return (2 - x//2 * pow(5*y, -1, 4)) % 4


def ideals(n):
    """Enumerate both ideal classes exactly once, allowing both signs of y."""
    result = [[0]*4 for _ in range(n+1)]

    def term(index, power, sign):
        check(index % 2 and index % 5 and sign in (-1, 1), "prime to ten")
        result[index][power % 4] += sign * (-1)**(power//4)

    for x in range(1, isqrt(2*n)+1):
        if x % 5 == 0:
            continue
        bound = isqrt((2*n-x*x)//5)
        for y in range(-bound, bound+1):
            m = x*x+5*y*y
            if m % 2 and m <= n:
                term(m, 2*dyadic(x, y), delta(x))
            if x % 2 and y % 2:
                a, d = (x+5*y)//2, (y-x)//2
                check(a*a+5*d*d == 3*(m//2), ("norm", x, y))
                term(m//2, 1+2*dyadic(a, d), delta(x))
    answer = []
    for j, (a, b, c, d) in enumerate(result):
        check(c == 0 and b == d, ("Galois invariance", j, a, b, c, d))
        # a + b*(T+T^3); (T+T^3)^2 = -2.
        answer.append((a, b))
    return answer


def euler(g, n):
    """Reconstruct every coefficient via exact quadratic Euler factors."""
    one, zero = (1, 0), (0, 0)
    check(g[1] == one, "normalization")
    primes = []
    least = [0]*(n+1)
    for p in range(2, n+1):
        if least[p]:
            continue
        primes.append(p)
        for i in range(p, n+1, p):
            least[i] = least[i] or p
    rebuilt = [zero]*(n+1)
    rebuilt[1] = one
    for m in range(2, n+1):
        p = least[m]
        if p not in (2, 5):
            a, b = g[p]
            x, y = rebuilt[m//p]
            u, v = rebuilt[m//(p*p)] if m % (p*p) == 0 else zero
            eps = 1 if p % 4 == 1 else -1
            rebuilt[m] = (a*x-2*b*y-eps*u, a*y+b*x-eps*v)
        check(g[m] == rebuilt[m], ("Euler", m, g[m], rebuilt[m]))
    return [p for p in primes if p not in (2, 5)]


def signed_prime(p, cp):
    """Integer coefficient at p=1 mod 4, with b removed at p=3 mod 4."""
    if p % 4 == 1:
        candidates = []
        for z in range(1, isqrt(p//16)+1):
            if p % 8 == 1 and 80*z*z <= p:
                x = isqrt(p-80*z*z)
                if x*x+80*z*z == p:
                    candidates.append((-1)**z * delta(x))
            if p % 8 == 5:
                y = isqrt((p-16*z*z)//5)
                if 16*z*z+5*y*y == p:
                    candidates.append((-1)**(z+1) * delta(z))
        check(len(candidates) <= 1, ("ambiguous sign", p))
        s = sum(candidates)
        modulus = 25 if s else 5
        check((cp-2*p*s) % modulus == 0, ("sign", p, cp, s))
        check(((2*p-cp) % 5 == 0) == (s == 1), ("gap", p))
        return s
    if delta(p) == 1:
        check(cp % 5 == 0, ("inert", p))
        return 0
    pairs = []
    for y in range(1, isqrt(2*p//5)+1, 2):
        x = isqrt(2*p-5*y*y)
        if x*x+5*y*y == 2*p:
            pairs.append((x, y))
    check(len(pairs) == 1, ("nonprincipal", p, pairs))
    x, y = pairs[0]
    signs = set()
    for u in (x, -x):
        for v in (y, -y):
            e = dyadic((u+5*v)//2, (v-u)//2)
            signs.add(delta(u)*(-1)**(e//2))
    check(len(signs) == 1, ("ambiguous nonprincipal sign", p))
    s = signs.pop()
    check((3*cp-p*s) % 5 == 0, ("nonprincipal sign", p, cp, s))
    return s


def main(limit=8192):
    c = coefficients(limit)
    check((c[3], c[5], c[61], c[241]) == (1, 4, -28, -10), "calibration")
    check((dyadic(1, 2), dyadic(0, 1), dyadic(5, 4), dyadic(-2, 1))
          == (1, 2, 2, 3), "local values")
    g = ideals(limit)
    primes = euler(g, limit)
    for j in range(1, limit+1):
        if j % 5 == 0:
            check(c[j] == 4*c[j//5] - (25*c[j//25] if j % 25 == 0 else 0),
                  ("Hecke at five", j))
        left = c[j] - (4*c[j//5] if j % 5 == 0 else 0)
        # The eta coefficients are stored after removing b for j = 3 mod 4.
        # T+T^3 reduces to b/3 = 2b modulo five.
        eta = (0, left) if j % 4 == 3 else (left, 0)
        x, y = g[j]
        check((eta[0]-j*x) % 5 == 0 and (eta[1]-2*j*y) % 5 == 0,
              ("ideal series", j, eta, g[j]))
    count = Counter((p % 8, signed_prime(p, c[p])) for p in primes)
    print("RAY_SERIES_AND_EULER_OK", limit)
    print("SIGNED_PRIMES", len(primes), "CASES", sorted(count.items()))


if __name__ == "__main__":
    main()

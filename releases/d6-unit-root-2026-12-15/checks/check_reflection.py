"""Check the reflected digit trace by interpolation and a norm-one count.

All calculations are exact or modular, with no imports from the proof code.
The ordered six-tuples are counted as two triples with inverse products.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import comb


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def residue(x, modulus):
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def reflected_trace(p, M):
    """Return the normalized trace modulo p**M, testing the endpoint twice.

    Modulo p**K, U_0(z) is the product of (1+p*z/j) over p-units
    1 <= j <= (p**K-1)/2 by Morita's recurrence and continuity modulo
    p**K. Thus it has a polynomial representative of degree < K. The same
    holds for U_t, t < p, by expanding its additional unit denominators.
    Newton interpolation on 0,...,K-1 loses no precision since binom(z,j)
    is p-integral. One guard digit pays for a division by p at t=p.
    """
    K, mod = M+1, p**M
    guard = p*mod
    alpha = [Q(comb(2*i, i), 4**i) for i in range(p*K)]

    def digit(t, z):
        vals = [residue(alpha[p*i+t]/alpha[i], guard) for i in range(K)]
        term, result = Q(1), 0
        for j in range(K):
            result += vals[0]*residue(term, guard)
            term *= (z-j)/(j+1)
            vals = [(b-a) % guard for a, b in zip(vals, vals[1:])]
        return result % guard

    point = lambda t: Q(-2*t-1, 2*(p+1))
    total = sum(pow(digit(t, point(t)), 6, mod) for t in range(p))
    z = point(p)
    previous = digit(p-1, z)
    check(previous % p == 0, (p, "nonintegral last step"))
    direct = (previous//p)*residue((p*z+p-Q(1, 2))/(z+1), mod) % mod
    extra = p*digit(0, Q(1, 2*(p+1))) % mod
    check((direct+extra) % mod == 0, (p, "signed endpoint"))
    check(pow(extra, 6, p**7) == p**6, (p, "missing endpoint digit"))
    return (total+pow(extra, 6, mod))*pow(p+1, -1, mod) % mod


def norm_one_count(p):
    """Compute C_p with z=a+b*sqrt(d) in F_(p^2), without Gauss sums."""
    squares = {a*a % p for a in range(p)}
    d = next(a for a in range(2, p) if a not in squares)

    def mul(x, y):
        a, b = x
        c, e = y
        return ((a*c+d*b*e) % p, (a*e+b*c) % p)

    # Exclude z=1, whose contribution vanishes.
    terms = [((a, b), ((1-a) % p, -b % p))
             for a in range(p) for b in range(p)
             if (a*a-d*b*b) % p == 1 and (a, b) != (1, 0)]
    check(len(terms) == p, (p, "norm-one group size"))
    triples = defaultdict(Counter)
    for x, u in terms:
        for y, v in terms:
            xy, uv = mul(x, y), mul(u, v)
            for z, w in terms:
                triples[mul(xy, z)][mul(uv, w)] += 1
    total = count = 0
    for (a, b), left in triples.items():
        right = triples[(a, -b % p)]
        for x, m in left.items():
            for y, n in right.items():
                c, e = mul(x, y)
                check(e == 0 and c != 0, (p, "quadratic character domain"))
                count += m*n
                total += m*n if c in squares else -m*n
    check((p+1)*count == p**6+p, (p, "six-tuple count"))
    return total


def eta_term(p, shift, factors):
    n = p-shift
    a = [1]+[0]*n
    for step, power in factors:
        for j in range(step, n+1, step):
            for _ in range(power):
                for i in range(n, j-1, -1):
                    a[i] -= a[i-j]
    return a[n]


def main():
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
    M = 16
    for p in primes:
        # Use the alternative eta expression for the weight-six form.
        a = eta_term(p, 1, [(1, 8), (4, 4)]) + 8*eta_term(p, 2, [(4, 12)])
        b = eta_term(p, 1, [(2, 4), (4, 4)])
        C = norm_one_count(p)
        expected = a-p*b+(-1)**((p-1)//2)*p**2
        check(C == expected, (p, C, expected))
        check(reflected_trace(p, M) == C % p**M, (p, "normalized trace"))
    print(f"REFLECTED_TRACE_OK primes={len(primes)} endpoints={len(primes)} M={M}")


if __name__ == "__main__":
    main()

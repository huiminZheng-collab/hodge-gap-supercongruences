"""Finite checks at N = m*p**s of the quarter-parameter center and its cubic sum.

Run python -B multipliers.py. All computations use integer arithmetic.
Precision is absolute. No assumption on the parity of m or on p dividing m.
"""

from functools import lru_cache
from math import comb

PRECISION = 22
MAX_MULTIPLIER = 15
# The j-th entry is the largest multiplier tested at level j+1.
PLAN = {
    5: (15, 15, 15, 15),
    7: (15, 15, 15, 15),
    13: (15, 15, 15, 15),
    23: (15, 15, 15),
    29: (15, 15, 5),
    31: (15, 15, 5),
    37: (15, 15),
    47: (15, 15),
    53: (15, 15),
}


def strip_p(n, p):
    """Return the unit part and valuation of a nonzero integer."""
    if not n:
        raise ValueError("zero has no unit part")
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return n, v


def residue_sums(p, cutoffs):
    """B(N) and L(N) mod p**PRECISION at the given cutoffs."""
    modulus = p**PRECISION
    inv32 = pow(32, -1, modulus)
    pp = [p**j for j in range(PRECISION + 1)]
    # y_n = (1/4)_n (3/4)_n / (2**n n!**2), z_n = binom(2n,n)/2**n.
    # The product y_n*z_n equals c_n. The square of the series with
    # coefficients y_n gives L by triangular truncation.
    unit_y = unit_z = 1
    vy = vz = 0
    y = [1]
    prefix = [0, 1]
    cubic = {1: 1}
    total = 1
    for n in range(1, max(cutoffs)):
        uy, dy = strip_p((4*n-3)*(4*n-1), p)
        uz, dz = strip_p(2*n-1, p)
        un, dn = strip_p(n, p)
        inv = pow(un, -1, modulus)
        unit_y = unit_y * uy * inv * inv * inv32 % modulus
        unit_z = unit_z * uz * inv % modulus
        vy += dy - 2*dn
        vz += dz - dn
        if min(vy, vz) < 0:
            raise ArithmeticError(("nonintegral coefficient", p, n, vy, vz))
        # Retain unit parts even when a coefficient vanishes at this precision.
        t = unit_y * pp[min(vy, PRECISION)] % modulus
        y.append(t)
        prefix.append((prefix[-1] + t) % modulus)
        total = (total + t * unit_z * pp[min(vz, PRECISION)]) % modulus
        if n+1 in cutoffs:
            cubic[n+1] = total
    center = {N: sum(y[i]*prefix[N-i] for i in range(N)) % modulus
              for N in cutoffs}
    return cubic, center


@lru_cache(maxsize=1)
def independent_terms():
    """Integer recurrence for G, direct convolution check, factorial ratios."""
    terms = []
    gprev, g, central, multinom = 0, 1, 1, 1
    for n in range(1201):
        if n:
            gn, rg = divmod((32*n*(n-1)+12)*g - 256*(n-1)**2*gprev, n*n)
            gprev, g = g, gn
            central, rc = divmod(central*2*(2*n-1), n)
            multinom, rm = divmod(multinom*(4*n-3)*(4*n-2)*(4*n-1)*(4*n), n**4)
            if rg or rc or rm:
                raise ArithmeticError(("nonexact division", n))
        if n <= 32:
            alt = sum(4**k * comb(2*k, k) * comb(2*n-2*k, n-k)**2
                      for k in range(n+1))
            if g != alt:
                raise ArithmeticError(("G convolution", n))
        terms.append((multinom, central*g))
    return terms


def cross_check(p, cubic, center):
    modulus = p**PRECISION
    i256, i128 = pow(256, -1, modulus), pow(128, -1, modulus)
    w = z = 1
    B = L = checked = 0
    for N, (b, a) in enumerate(independent_terms(), 1):
        B = (B + b*w) % modulus
        L = (L + a*z) % modulus
        if N in center:
            if (cubic[N], center[N]) != (B, L):
                raise ArithmeticError(("independent sum", p, N))
            checked += 1
        w, z = w*i256 % modulus, z*i128 % modulus
    return checked


def check():
    rows = []
    independent = 0
    for p, upper in PLAN.items():
        modulus = p**PRECISION
        cutoffs = {m*p**s for s, limit in enumerate((MAX_MULTIPLIER,)+upper)
                   for m in range(1, limit+1)}
        B, L = residue_sums(p, cutoffs)
        independent += cross_check(p, B, L)

        def valuation(x):
            x %= modulus
            return strip_p(x, p)[1] if x else PRECISION

        for m in range(1, MAX_MULTIPLIER+1):
            def error(seq, s):
                second = seq[m*p**(s-2)] if s >= 2 else 0
                return (seq[m*p**s] - p*p*second) % modulus

            for s, limit in enumerate(upper, 1):
                if m > limit:
                    continue
                eb, el = error(B, s), error(L, s)
                b4 = valuation(eb - p**3*error(B, s-1)) if s >= 2 else None
                l4 = valuation(el - p**3*error(L, s-1)) if s >= 2 else None
                lstep = valuation(el - p**6*error(L, s-2)) if s >= 3 else None
                digit = el//p**(3*s-1) % p if valuation(el) >= 3*s-1 else None
                rows.append((p, m, s, valuation(eb), b4, valuation(el),
                             l4, lstep, digit))

    print("All sums truncate at 0 <= n < m*p^s. Precision p^%d." % PRECISION)
    print("E_s(A) = A_s - p^2 A_(s-2), A_(-1)=0 for B and L.")
    print("B2,L2 = v(E_s). B4,L4 = v(E_s-p^3 E_(s-1)).")
    print("Lstep = v(E_s(L)-p^6 E_(s-2)(L)). digit = E_s(L)/p^(3s-1) mod p.")
    print("A valuation of %d means >= %d. A dash means not tested or undefined."
          % (PRECISION, PRECISION))
    print("Rows", len(rows), "distinct (p,N) cross-checks", independent)
    print("p  m s   B2 B4 L2 L4 Lstep digit")
    for row in rows:
        print("%2d %2d %d   %2s %2s %2s %2s %5s %5s" %
              tuple("-" if k is None else k for k in row))
    print()
    print("Minimum valuations by level and multiplier class (s>=2)")
    print("s  m-class  count   B2 B4 L2 L4")
    for s in range(2,5):
        for group, keep in [("one", lambda m: m == 1),
                            ("odd>1", lambda m: m > 1 and m % 2 == 1),
                            ("even", lambda m: m % 2 == 0)]:
            data = [r for r in rows if r[2] == s and keep(r[1])]
            print("%d  %-7s  %5d   %2d %2d %2d %2d" %
                  (s, group, len(data), *(min(r[i] for r in data) for i in (3,4,5,6))))
    print()
    checks = [
        ("B2 >= 3s-1", 3, 3, -1, None),
        ("B4 >= 4s-3", 4, 4, -3, None),
        ("L2 >= s+1", 5, 1, 1, None),
        ("L2 >= 3s-1", 5, 3, -1, None),
        ("L4 >= 4s-3, p=5 mod 8", 6, 4, -3, 5),
        ("L4 >= 4s-3, p=7 mod 8", 6, 4, -3, 7),
        ("Lstep >= 4s-4", 7, 4, -4, None),
    ]
    for name, col, a, b, residue in checks:
        data = [r for r in rows if r[col] is not None
                and (residue is None or r[0] % 8 == residue)]
        bad = [r for r in data if r[col] < a*r[2]+b]
        eq = [r for r in data if r[col] == a*r[2]+b]
        print(name, "tested", len(data), "equalities", len(eq), "failures", len(bad))
        if bad:
            r = bad[0]
            print("  first failure (p,m,s), valuation, bound", r[:3], r[col], a*r[2]+b)
    print("Finite checks only.")


if __name__ == "__main__":
    check()

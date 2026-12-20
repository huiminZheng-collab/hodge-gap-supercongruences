"""Exact small-prime CY3 orbit sums and comparisons with rational truncations.

Run with Python 3.9+; no dependencies. The D values are in the order of the
CY3 entries of direct_checks.py, from Long--Tu--Yui--Zudilin, Table 1.
All checks are active also with python -O. No files are read or written.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd, lcm, prod


def require(ok, diagnostic):
    if not ok:
        raise ArithmeticError(diagnostic)


def parameters():
    pairs = list(combinations_with_replacement([Fraction(1, n) for n in (2, 3, 4, 6)], 2))
    pairs += [(Fraction(1, n), Fraction(j, n)) for n, j in ((5, 2), (8, 3), (10, 3), (12, 5))]
    ds = [1, 3, 2, 1, 1, 6, 3, 1, 2, 1, 5, 2, 1, 1]
    for i, ((a, b), D) in enumerate(zip(pairs, ds), 1):
        yield i, (a, 1-a, b, 1-b), D


def cycles(alpha, q):
    # Each copy of a primitive order contributes its full q^{-1}-orbit.
    left = Counter(alpha)
    while left:
        a = min(left)
        m = a.denominator
        inv = pow(q, -1, m)
        b, e = a, 0
        while True:
            require(left[b] > 0, (q, b, left))
            left[b] -= 1
            if not left[b]:
                del left[b]
            e += 1
            b = (b * inv) % 1
            if b == a:
                break
        yield a, e


class Field:
    """F_{p^d}. Use one primitive polynomial for all subfields at a prime."""

    def __init__(self, p, d):
        self.p, self.d, self.size = p, d, p**d
        self.zero = (0,)*d
        self.one = (1,) + (0,)*(d-1)
        # Search for a monic polynomial x^d - sum(c_i x^i) for which x
        # runs through all nonzero elements. This certifies a field.
        for c in product(range(p), repeat=d):
            if not c[0]:
                continue
            v, logs = self.one, {}
            while v not in logs and v != self.zero:
                logs[v] = len(logs)
                v = tuple((a + v[-1]*b) % p for a, b in zip((0,)+v[:-1], c))
            if v == self.one and len(logs) == self.size-1:
                self.c, self.logs, self.powers = c, logs, tuple(logs)
                return
        raise ArithmeticError(('field construction', p, d))

    def mul(self, x, y):
        p, d = self.p, self.d
        z = [0]*(2*d-1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                z[i+j] += a*b
        for i in range(2*d-2, d-1, -1):
            for j, c in enumerate(self.c):
                z[i-d+j] += z[i]*c
        return tuple(a % p for a in z[:d])

    def power(self, x, n):
        v = self.one
        while n:
            if n % 2:
                v = self.mul(v, x)
            n //= 2
            x = self.mul(x, x)
        return v

    @lru_cache(None)
    def orbit_points(self, q, e):
        """Return pairs (log Norm(x), log(1-x)), omitting x=0,1."""
        s = q**e
        require((self.size-1) % (s-1) == 0, (self.size, s))
        step = (self.size-1)//(s-1)
        base = (self.size-1)//(q-1)
        out = []
        for j in range(1, s-1):
            x = self.powers[j*step]
            y = tuple((a-b) % self.p for a, b in zip(self.one, x))
            # Compute the norm as a product of field conjugates, and
            # independently check its exponent in the common generator.
            norm, v = self.one, x
            for _ in range(e):
                norm = self.mul(norm, v)
                v = self.power(v, q)
            require(v == x and self.logs[norm] == (j % (q-1))*base, ('norm', q, e, j))
            require(self.logs[y] % step == 0, ('subfield', q, e, j))
            out.append((self.logs[norm]//base, self.logs[y]//step))
        return tuple(out)


def rem(x, y):
    """Remainder and quotient by a monic integer polynomial, low terms first."""
    x = list(x)
    out = [0]*(len(x)-len(y)+1)
    for i in range(len(out)-1, -1, -1):
        a = x[i+len(y)-1]
        out[i] = a
        for j, b in enumerate(y):
            x[i+j] -= a*b
    return x[:len(y)-1], out


@lru_cache(None)
def cyclotomic(m):
    f = [-1]+[0]*(m-1)+[1]
    for d in range(1, m):
        if m % d == 0:
            r, f = rem(f, cyclotomic(d))
            require(not any(r), ('division', m, d))
    return tuple(f)


def orbit_trace(field, alpha, q):
    # Accumulate exact integers in the group ring of F_q^* x mu_M.
    M = lcm(*(a.denominator for a in alpha))
    acc, sign = Counter({(0, 0): 1}), -1
    for a, e in cycles(alpha, q):
        sign *= (-1)**(e-1)
        b = int(M*a)
        block = Counter((u, b*v % M) for u, v in field.orbit_points(q, e))
        new = Counter()
        for (u, v), n in acc.items():
            for (x, y), j in block.items():
                new[(u+x) % (q-1), (v+y) % M] += n*j
        acc = new
    r, _ = rem([sign*acc[0, j] for j in range(M)], cyclotomic(M))
    require(not any(r[1:]), ('nonintegral orbit sum', q, alpha, r))
    return r[0]


def kronecker(D, p):
    if D % p == 0:
        return 0
    if p == 2:
        return 1 if D % 8 in (1, 7) else -1
    return 1 if pow(D, (p-1)//2, p) == 1 else -1


def truncations(alpha, p, levels):
    """Use exact rational numbers, with no reduction until a layer is complete."""
    sums, term, total = [], Fraction(1), Fraction(0)
    marks = {p**s for s in range(levels+1)}
    for k in range(p**levels):
        total += term
        if k+1 in marks:
            require(total.denominator % p, ('denominator', p, alpha, k+1))
            sums.append(total)
        term *= prod(a+k for a in alpha)/(k+1)**4
    return sums


def residue(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def run(levels=4):
    counts = Counter()
    issues = []
    for p in (2, 3, 5):
        rows = [(i, a, D) for i, a, D in parameters() if all(x.denominator % p for x in a)]
        d = lcm(*(r*e for _, alpha, _ in rows for r in (1, 2)
                  for _, e in cycles(alpha, p**r)))
        field = Field(p, d)
        print(f'F_{field.size} over F_{p}  x^{d} = {field.c} (ascending powers)')
        print('case  D  chi  H_p  H_p^2  a_p  ratios modulo p^(3s)')
        for i, alpha, D in rows:
            counts['pairs'] += 1
            tag = (i, p)
            hp = orbit_trace(field, alpha, p)
            hp2 = orbit_trace(field, alpha, p*p)
            chi = kronecker(D, p)
            ap = hp-chi*p
            expected = ap*ap-2*p**3+(chi*p)**2
            if hp2 != expected:
                issues.append((tag, 'H_{p^2}', hp2, expected))
            sums = truncations(alpha, p, levels)
            if residue(sums[1], p) != ap % p:
                issues.append((tag, 'F(p) mod p', residue(sums[1], p), ap % p))
            row = [i, D, chi, hp, hp2, ap]
            if ap % p == 0:
                print(*row, 'nonordinary')
                continue
            counts['ordinary'] += 1
            # f(X)=X^2-a_p X+p^3. The simple unit root starts at a_p mod p.
            root = ap % p
            for s in range(1, levels+1):
                m = p**(3*s)
                for _ in range(2):
                    root = (root-(root*root-ap*root+p**3)*pow(2*root-ap, -1, m)) % m
                require(root % p and (root*root-ap*root+p**3) % m == 0, ('Hensel', tag, s))
                require(residue(sums[s-1], p) != 0, ('nonunit', tag, s))
                ratio = residue(sums[s]/sums[s-1], m)
                row.append(ratio)
                counts['ratios'] += 1
                if ratio != root:
                    issues.append((tag, 'ratio', s, ratio, root))
            print(*row)
    print('pairs', counts['pairs'], 'ordinary', counts['ordinary'],
          'ratios', counts['ratios'], 'issues', len(issues))
    require(not issues, issues)


if __name__ == '__main__':
    run()

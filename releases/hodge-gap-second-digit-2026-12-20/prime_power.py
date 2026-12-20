"""All-half prime powers. Standalone exact computation, standard Python 3.9+."""
from collections import Counter
from fractions import Fraction
from math import comb


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def reduce_fraction(r, m):
    return r.numerator * pow(r.denominator, -1, m) % m


def digit_columns(p, d, m):
    """Columns of V modulo m, truncating after translation to degrees < g."""
    g = d // 2

    def mul(f, h):
        return [sum(f[i] * h[j-i] for i in range(max(0, j-len(h)+1),
                                                 min(j+1, len(f)))) % m
                for j in range(g)]

    def power(f, n):
        w = [1]
        while n:
            if n % 2:
                w = mul(w, f)
            f, n = mul(f, f), n // 2
        return w

    pref = [0] * g
    for j in range((g-1)//(p-1)+1):
        pref[(p-1)*j] = comb(2*j, j) * pow(4, -j, p) % p
    weights = []
    for b in range(p):
        w = pref
        for a in range(1, p//2+1):
            u = pow(a, -1, p)
            w = mul(w, [1 + b*u, u])
        weights.append(power(w, d))

    mon = []
    for j in range(d-1):
        cols = [mul(w, [comb(j, t)*b**(j-t) % m for t in range(min(j+1, g))])
                for b, w in enumerate(weights)]
        mon.append([sum(row) % m for row in zip(*cols)])

    out = mon[:g]
    c = []
    for j in range(d-1):
        c = [(-x-y) % m for x, y in zip([0]+c, c+[0])]
        c[-1] += (-1)**j
        c[0] -= comb(d, j+1) * pow(2, -j-1, m)
        if j >= g:
            h = [x * (pow(2, -1, m) if i < g else 1) % m
                 for i, x in enumerate(c)]
            out.append([sum(x*y for x, y in zip(h, row)) % m
                        for row in zip(*mon)])
    return out


def shear_coefficients(p, d):
    """Entries of pF mod p^2 in these four cases."""
    g, D = d//2, d-2

    def choose(x, n):
        y = Fraction(1)
        for a in range(n):
            y *= (x-a) / (a+1)
        return y

    def entry(i, j):
        q, rest = divmod(D-i-j, p-1)
        if rest:
            return 0
        x = Fraction(D, 2) - i
        r = sum((-1)**u * comb(q, u) * choose(-x + p*u - 1, q-1)
                for u in range((g-1-i)//(p-1)+1))
        return reduce_fraction(Fraction((-1)**(D-i+q)*p, q) * r, p*p)

    A = [[entry(i, j) for j in range(g)] for i in range(g)]
    require(all((A[i][j] + A[j][i]) % (p*p) == 0
                for i in range(g) for j in range(g)), 'skew symmetry')
    require(all(row[-1] % p == 0 for row in A), 'last column')
    return A


def equations(p, k, t):
    """Generators of (A) and (B), rescaled to modulus p^t."""
    d, m = p**k, p**t
    g, D = d//2, d-2
    require(2 <= t <= k+1, 'digit precision')
    V = digit_columns(p, d, m)
    U = [[(a, x % p) for a, x in enumerate(col) if x % p] for col in V]
    A = shear_coefficients(p, d)
    idx = [(i, j) for i in range(g) for j in range(i, D+1-i) if j]
    lookup = {pair: h for h, pair in enumerate(idx)}
    n = len(idx)
    require(n == g*(g+1)-1, 'dimension')

    def add(r, i, j, value):
        if i <= j and value:
            if i+j > D:
                i, j = D-j, D-i
            if j:
                r[lookup[i, j]] += value

    def scale(r, z):
        return {j: x*z % m for j, x in r.items() if x*z % m}

    low = []
    for i in range(g):
        for j in range(D+1):
            r = Counter()
            for a in range(j+1):
                add(r, a, j, (p if a == j else 1)*V[a][i])
            for a in range(i, min(i+t, g)):
                add(r, i, a, -(p if a == i else p**(a-i))*V[j][a])
            row = scale(r, p**max(0, t-g+i))
            if row:
                low.append(row)

    # Linear forms pZ_* mod p^2 in the same variables, including tau_i.
    Z = {}
    for i in range(g):
        for j in range(g):
            r = Counter()
            for a in range(max(0, i-2), i+1):
                add(r, a, i, p**max(0, i-a-1)*A[a][j])
            for b in range(max(0, j-2), j+1):
                add(r, b, j, -p**max(0, j-b-1)*A[i][b])
            for a in range(g-2, g):
                for b in range(g-2, g):
                    y = A[i][a]*p**(g-1-a) // p
                    z = A[b][j]*p**(g-1-b) // p
                    add(r, a, D-b, -p*y*z)
            Z[i, j] = {u: x % (p*p) for u, x in r.items() if x % (p*p)}

    shear = []
    for i in range(D+1):
        for j in range(D+1):
            r = Counter()
            if i < j:
                add(r, i, j, p)
            for a, y in U[D-i]:
                for b, z in U[j]:
                    for u, x in Z[a, b].items():
                        r[u] -= y*z*x
            row = scale(r, p**(t-2))
            if row:
                shear.append(row)
    return n, low, shear


def eliminate(rows, n, p, t):
    """Number of new independent residue constraints at each precision."""
    counts, pivots = [], set()
    for step in range(t):
        m = p**(t-step)
        deferred = []
        count = 0
        while rows:
            r = rows.pop()
            i = next((j for j, x in r.items() if x % p), None)
            if i is None:
                if r:
                    deferred.append(r)
                continue
            require(i not in pivots and 0 <= i < n, 'pivot')
            pivots.add(i)
            count += 1
            inv = pow(r[i], -1, m)
            v = {j: x*inv % m for j, x in r.items()}
            for block in (rows, deferred):
                for z in block:
                    if i not in z:
                        continue
                    a = z[i]
                    for j, c in v.items():
                        b = (z.get(j, 0) - a*c) % m
                        if b:
                            z[j] = b
                        else:
                            z.pop(j, None)
        counts.append(count)
        rows = [{j: x//p for j, x in r.items()} for r in deferred if r]
    return counts


def run(p, k, t, expect):
    n, low, shear = equations(p, k, t)
    counts = eliminate(low + shear, n, p, t)
    left = n - sum(counts)
    print(f'p={p} d={p**k} t={t} unknowns={n} low={len(low)} '
          f'shear={len(shear)} pivots={counts} free={left}', flush=True)
    if expect is not None:
        require(left == expect, 'residual dimension')


if __name__ == '__main__':
    for p, k, t in [(3, 2, 2), (3, 3, 4), (5, 2, 2), (7, 2, 3)]:
        run(p, k, t, 0)

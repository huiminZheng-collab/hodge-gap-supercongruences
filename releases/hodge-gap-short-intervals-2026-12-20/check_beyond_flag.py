"""Check paired rows using the original shifted input polynomials modulo nine."""
from math import comb


def columns(e, limit):
    # In the third summand the factor (X+3/2)^(2e) kills the whole prefix.
    g = e-1
    a = [comb(2*e, i) % 9 for i in range(g)]
    d = [a[i] * pow(5, 2*e-i, 9) % 9 for i in range(g)]
    pref = [comb(e+i-1, i) % 9 for i in range((g+1)//2)]

    def multiply(v):
        return [sum(v[i-2*r]*pref[r] for r in range(i//2+1)) % 9
                for i in range(g)]

    a, d = multiply(a), multiply(d)
    for j in range(limit+1):
        yield [(x+y) % 9 for x, y in zip(a, d)]
        a = [(x+y) % 9 for x, y in zip(a, [0]+a)]
        d = [(2*x+y) % 9 for x, y in zip(d, [0]+d)]


def check(A, c):
    P, b, n = 3*A, A+c, A-2*c
    e = P+b
    g = e-1
    cols = list(columns(e, b))
    for j, v in enumerate(cols):
        assert all((v[A+r]+v[P+r]) % 3 == 0 for r in range(c+1))
        assert all(x % 3 == 0 for x in v[1-j % 2::2])

    # ET^m = (-1)^m X^m (1-X^2)^(A-c+m).
    for m in range(c):
        def et(i):
            if i < m or (i-m) % 2:
                return 0
            h = (i-m)//2
            return (-1)**(m+h)*comb(A-c+m, h) % 3

        coeff = [(-1)**(m-i)*comb(m, i) % 9 for i in range(m+1)]
        v = [sum(w*cols[n+m+2*i][r] for i, w in enumerate(coeff)) % 9
             for r in range(g)]
        assert all(x % 3 == 0 for x in v)
        beta = [x//3 for x in v]
        lower = []
        partial = 0
        for i in range(g):
            partial += et(i)
            lower.append((2*et(i-P)+2*c*partial-m*et(i+1)) % 3)
        expected = [(x-y) % 3 for x, y in zip(lower, [0]*(2*A)+lower)]
        assert beta == expected
        for r in range(c+1):
            assert (beta[A+r]+beta[P+r]) % 3 == 2*et(r) % 3
        assert et(m) == (-1)**m % 3

        # Check both earlier witnesses at the earliest j that needs them.
        j = n+3*m+1
        if (m-g) % 3:
            assert m+1 < j and cols[m+1][A+m] % 3
        if (m-c) % 3 == 0:
            assert m+2 < j and cols[m+2][A+m+1] % 3

    # Compute diagonal constraints of the extended pure flag by triangular
    # column elimination. On an earlier pivot set, the new reduced column
    # and any of its diagonal multiples vanish, so its support gives ties.
    labels = list(range(g))

    def link(i, j):
        assert i % 2 == j % 2
        a, d = labels[i], labels[j]
        if a != d:
            labels[:] = [a if u == d else u for u in labels]

    for i in range(g-9, -1, -3):
        link(i, i+6)
    pivots = []
    for j, col in enumerate(cols[:b]):
        col = [x % 3 for x in col]
        for i, row in pivots:
            if col[i]:
                col = [(x-col[i]*y) % 3 for x, y in zip(col, row)]
        if not any(col):
            assert j >= n and (j-n) % 3 == 0
            continue
        k = next(i for i, x in enumerate(col) if x)
        assert k < b
        pivots.append((k, [x*col[k] % 3 for x in col]))
        for i, x in enumerate(col):
            if x:
                link(i, j)
    assert len(pivots) == A
    assert len(set(labels)) == 2


if __name__ == "__main__":
    for A in (9, 27, 81):
        params = range(1, (A+1)//2)
        for c in params:
            check(A, c)
        print(f"P={3*A} pairs={len(params)} beta_vectors={sum(params)} "
              "diagonal_classes=2 PASS")

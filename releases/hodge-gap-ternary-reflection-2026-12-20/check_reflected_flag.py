"""Check the reflected flag against explicit shifted columns modulo nine."""
from math import comb


def columns(e, limit):
    g = e - 1
    # Shifted columns at the first and second summands of the lift.
    a = [comb(2*e, i) % 9 for i in range(g)]
    d = [x*pow(5, 2*e-i, 9) % 9 for i, x in enumerate(a)]
    pref = [comb(e+i-1, i) % 9 for i in range((g+1)//2)]

    def multiply(v):
        return [sum(v[i-2*r]*pref[r] for r in range(i//2+1)) % 9
                for i in range(g)]

    a, d = multiply(a), multiply(d)
    for _ in range(limit+1):
        yield [(x+y) % 9 for x, y in zip(a, d)]
        a = [(x+y) % 9 for x, y in zip(a, [0]+a)]
        d = [(2*x+y) % 9 for x, y in zip(d, [0]+d)]


def check_lifts(A, c, cols):
    P = 3*A
    n = A-2*c
    e = P+2*A-c
    g = e-1
    for v in cols:
        assert all((v[A+r]+v[P+r]) % 3 == 0 for r in range(n+c+1))

    for m in range(c):
        u = n+m
        # E T^u = (-1)^u X^u (1-X^2)^(c+u).
        def et(i):
            if i < u or (i-u) % 2:
                return 0
            h = (i-u)//2
            return (-1)**(u+h)*comb(c+u, h) % 3

        # The explicit lift is W^m (W^2-1)^u where W=z+1.
        coeff = [(-1)**(u-i)*comb(u, i) % 9 for i in range(u+1)]
        v = [sum(w*cols[m+2*i][r] for i, w in enumerate(coeff)) % 9
             for r in range(g)]
        assert all(x % 3 == 0 for x in v)
        beta = [x//3 for x in v]
        lower = []
        partial = 0
        for i in range(g):
            partial += et(i)
            lower.append((2*et(i-P)-e*partial-u*et(i+1)) % 3)
        expected = [(x-y) % 3 for x, y in zip(lower, [0]*(2*A)+lower)]
        assert beta == expected, (A, c, m)
        for r in range(n+c+1):
            assert (beta[A+r]+beta[P+r]) % 3 == 2*et(r) % 3
        assert et(u) == (-1)**u % 3
        j = 2*n+3*m+1
        if (u-g) % 3:
            assert u+1 < j and cols[u+1][A+u] % 3
        if (u-n*2) % 3 == 0:
            assert u+2 < j and cols[u+2][A+u+1] % 3


def check_diagonal(g, cols, first, count):
    # Restrict the diagonal first by the anchors, then by pure flag equations.
    labels = list(range(g))

    def link(i, j):
        assert i % 2 == j % 2
        a, d = labels[i], labels[j]
        if a != d:
            labels[:] = [a if u == d else u for u in labels]

    for i in range(g-9, -1, -3):
        link(i, i+6)
    pivots = []
    missing = []
    for j, col in enumerate(cols):
        assert all(x % 3 == 0 for x in col[1-j % 2::2])
        # Coordinates equal to +1 and -1, respectively.
        a = sum(1 << i for i, x in enumerate(col) if x % 3 == 1)
        b = sum(1 << i for i, x in enumerate(col) if x % 3 == 2)
        for bit, c, d in pivots:
            if (a | b) & bit:
                if b & bit:
                    c, d = d, c
                f, h = ~(a | b), ~(c | d)
                a, b = (a & h) | (f & d) | (b & c), (b & h) | (f & c) | (a & d)
        support = a | b
        if not support:
            missing.append(j)
            continue
        bit = support & -support
        if b & bit:
            a, b = b, a
        pivots.append((bit, a, b))
        # Reduced column vanishes on earlier pivots. Applying D-tau_j
        # gives an earlier-span vector vanishing on those same pivots.
        while support:
            bit = support & -support
            link(j, bit.bit_length()-1)
            support ^= bit
    assert missing == list(range(first, first+3*count, 3))
    assert len(set(labels)) == 2, (g, labels)


def check(A, b):
    P = 3*A
    n = P-2*b
    d = P-b
    e = P+d
    g = e-1
    cols = list(columns(e, d))
    if b > A:
        check_lifts(A, b-A, cols)
    check_diagonal(g, cols[:d], 2*n, max(0, b-A))
    for i in range(d, g):
        if (i-g) % 3:
            j = b-1-(b-1-i) % 2 if i < P else i-P+1
            assert 0 <= j < d and cols[j][i] % 3


if __name__ == "__main__":
    for A in (9, 27, 81):
        params = range(1, (3*A+1)//2)
        for b in params:
            check(A, b)
        print(f"P={3*A} pairs={len(params)} beta_vectors={sum(max(0,b-A) for b in params)} "
              "diagonal_classes=2 PASS")

"""Direct finite checks of short-parity.md. Python 3.9+, no dependencies."""
from math import comb


def valuation(a):
    assert a > 0
    v = 0
    while a % 3 == 0:
        a //= 3
        v += 1
    return v


def series(P, b):
    """Truncate the raw polynomial at the number of rows."""
    g = P + b - 1
    h = [1] + [0] * (g - 1)
    for sign in [1] * b + [-1] * (P - b):
        h = [(x + sign * y) % 3 for x, y in zip(h, [0] + h)]
    for j in range(P - 2*b + (2 if 3*b == P else 0)):
        yield [x if (i - j) % 2 == 0 else 0 for i, x in enumerate(h)]
        h = [(x + y) % 3 for x, y in zip(h, [0] + h)]


def check(eta, b):
    P = 3*eta
    g, n = P + b - 1, P - 2*b
    labels = list(range(g))

    def link(i, j):
        assert i % 2 == j % 2
        a, c = labels[i], labels[j]
        if a != c:
            labels[:] = [a if e == c else e for e in labels]

    for y in range(3, g + 1, 3):
        x = 3 if y % 2 else 3*(1 + 3**valuation(y//3 + 1))
        assert x <= g and valuation(x) == 1
        assert comb(x+y-1, y) % 3
        assert all(valuation(x+l) < l for l in range(1, g-x+1))
        link(g-x, g-y)
        if x > 6:
            assert comb(x+5, 6) % 3
            link(g-x, g-6)

    cols = list(series(P, b))
    if b == eta:
        assert cols[1][1] and cols[2][eta+1]
    for i in range(2, n):
        if (i-g) % 3 and not any(c[i] for c in cols[:i]):
            Q = 1
            while 3*Q <= i:
                Q *= 3
            assert b % (3*Q) in (0, 3*Q - 1), (P, b, i)

    seen = 0
    for i in range(n, g):
        if (i-g) % 3:
            assert any(c[i] for c in cols[:n]), (P, b, i)
            seen += 1

    # Reduce the columns in flag order. The span of earlier columns
    # injects on the earlier pivots. A diagonal multiple of the reduced
    # column is zero there, so (2) forces equality on its full support.
    pivots = []
    for j, col in enumerate(cols):
        for k, base in pivots:
            if col[k]:
                scale = col[k]
                col = [(a - scale*c) % 3 for a, c in zip(col, base)]
        if not any(col):
            assert j >= n
            continue
        k = next(i for i, e in enumerate(col) if e)
        pivots.append((k, [(e*col[k]) % 3 for e in col]))
        for i, e in enumerate(col):
            if e:
                link(j, i)
    assert len(set(labels)) == 2, (P, b, labels)
    return seen


if __name__ == "__main__":
    for eta in (9, 27, 81):
        bs = range(eta//3 + 1, eta + 1)
        count = sum(check(eta, b) for b in bs)
        print(f"P={3*eta} pairs={len(bs)} supported_high_rows={count} "
              "diagonal_classes=2 PASS")

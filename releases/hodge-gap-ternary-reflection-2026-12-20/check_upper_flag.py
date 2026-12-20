"""Check upper-order flags from the original translate columns."""
from math import comb
from check_reflected_flag import check_diagonal


def nullity(b):
    while b:
        q = 1
        while 3*q <= 2*b-1:
            q *= 3
        if b >= q:
            return b-q
        b = q-b
    return 0


def check(P, b):
    e = 3*P-b
    g = e-1
    m = nullity(b)
    if not m:
        return False
    first = e-3*m
    assert first > P
    # The translate sum is -binom(2e+j,i) at matching parity, zero otherwise.
    # Multiply all columns by the common even prefactor by updating each
    # unprojected column via 1+X.
    a = [comb(2*e, i) % 3 for i in range(g)]
    h = [comb(e+i-1, i) % 3 for i in range((g+1)//2)]
    v = [sum(h[w]*a[i-2*w] for w in range(i//2+1)) % 3 for i in range(g)]
    cols = []
    for j in range(g):
        cols.append([0 if (i-j) % 2 else (-x) % 3 for i, x in enumerate(v)])
        v = [(x+y) % 3 for x, y in zip(v, [0]+v)]

    # Compute all missing pivots without imposing any diagonal conditions.
    pivots = {}
    missing = []
    for j, col in enumerate(cols):
        a = sum(1 << i for i, x in enumerate(col) if x == 1)
        bmask = sum(1 << i for i, x in enumerate(col) if x == 2)
        while a | bmask:
            bit = (a | bmask) & -(a | bmask)
            if bmask & bit:
                a, bmask = bmask, a
            if bit not in pivots:
                pivots[bit] = a, bmask
                break
            c, d = pivots[bit]
            f, u = ~(a | bmask), ~(c | d)
            a, bmask = ((a & u) | (f & d) | (bmask & c),
                        (bmask & u) | (f & c) | (a & d))
        else:
            missing.append(j)
    assert missing == list(range(first, first+3*m, 3))
    check_diagonal(g, cols[:first], first, 0)
    for i in range(first, g):
        if (g-i) % 3:
            j = b-1-(b-1-i) % 2
            assert 0 <= j < first and cols[j][i] % 3
    return True


if __name__ == "__main__":
    for P in (9, 27, 81):
        pairs = sum(check(P, b) for b in range(1, P))
        print(f"P={P} nonzero_nullity_pairs={pairs} diagonal_classes=2 PASS")

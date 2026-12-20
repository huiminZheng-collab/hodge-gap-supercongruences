"""Check the parity separation test by independent column reduction over F_3."""
from math import comb
from functools import cache


@cache
def T(n, r):
    return comb(n, r) % 3


def pack(seq):
    a = b = 0
    for i, x in enumerate(seq):
        if x % 3 == 1:
            a |= 1 << i
        elif x % 3:
            b |= 1 << i
    return a, b


def independent(base, pair, add=False):
    # Sets of indices of 1 and -1. The first nonzero pivot is normalized to 1.
    a, b = pair
    while a | b:
        bit = (a | b) & -(a | b)
        if b & bit:
            a, b = b, a
        if bit not in base:
            if add:
                base[bit] = a, b
            return True
        c, d = base[bit]
        e, f = ~(a | b), ~(c | d)
        a, b = (a & f) | (e & d) | (b & c), (b & f) | (e & c) | (a & d)
    return False


def check(A, b, Q, p):
    # Columns of K stacked above the sampled rows. Restrict to one parity.
    rows = range(p, b, 2)
    ds = [d for d in range(1, A//Q) if d % 3 and d % 2 == p]
    cols = {}
    for m in range(p, b, 2):
        if (m+1) % Q:
            continue
        K = [(r+m+2)*T(r+m, m) for r in rows]
        cols[m] = pack(K + [T(Q*d-1, m) for d in ds])
    base = {}
    for m in cols:
        if (m+1) % (3*Q) == 0:
            independent(base, cols[m], True)
    for m in cols:
        if (m+1) % (3*Q):
            assert independent(base, cols[m], True), (A, b, Q, p, m)

    if Q == 1:
        return 0
    tests = 0
    base = {}
    order = list(cols)
    for s in reversed(range(A//Q)):
        while order and order[-1] >= Q*(s-1):
            independent(base, cols[order.pop()], True)
        v = pack([0]*len(rows) + [d*T(d, s) for d in ds])
        if any(v):
            assert independent(base, v), (A, b, Q, p, s)
            tests += 1
    return tests


def example():
    b = 12
    assert all(sum((r+j+2)*T(r+j, r) for j in (5, 11)) % 3 == 0
               for r in range(1, b, 2))
    F = lambda x: sum(T(x-1, j) for j in (5, 11)) % 3 if x % 2 else 0
    assert all(F(x) == 0 for x in range(1, 27) if x % 3)
    ds = (1, 5, 7)
    values = [F(3*d) for d in ds]
    assert values == [T(d, 3)*d % 3 for d in ds] == [0, 2, 2]
    print("Dropping the support condition", "A=27 b=12 Q=3 s=3", values)


if __name__ == "__main__":
    example()
    for k in range(2, 6):
        A = 3**k
        tests = [check(A, b, 3**q, p) for b in range(A//3+1, A)
                 for q in range(k) for p in (0, 1)]
        print("A", A, "layer-parity tests", len(tests),
              "nonzero binomial tests", sum(tests), "PASS")

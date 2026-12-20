"""Finite checks for both triangles and the small-b parity restriction."""
from functools import cache
from math import comb


def check(cond, *args):
    if not cond:
        raise ArithmeticError(args)


@cache
def v(x):
    check(x > 0)
    return 0 if x % 3 else v(x//3)+1


def poles(t):
    P = 3**t
    A = P//3
    f = [0]
    for i in range(1, 4*P):
        f.append(f[-1]+v(i))

    def order(x, y):
        # Pole order of 2*binom(x+y,x)/(x+y) at matching parity.
        check(x % 2 == y % 2)
        return f[x]+f[y]-f[x+y-1]

    tests = shifts = inner = outer = 0
    for q in range(1, t):
        Q = 3**q
        H = P//Q
        for w in range(1, 2*H):
            u = Q*w
            if w % 2:
                Y = Q
            elif w % 3 != 2:
                Y = 2*Q
            else:
                a = H-w % H
                Y = Q*(1+3**v(a-1)) if a != 1 else P+Q
                check(order(Y, 2*Q) == q)
            check(Y <= P+A and min(Y, u) < P and v(Y) == q)
            check(order(Y, u) == q and
                  all(v(Y+l) < l for l in range(1, t+2)), P, q, w)
            tests += 1

    large = 0
    for w in range(1, P-1):
        u = 3*w
        if w % 2:
            Y = 3
        elif w % 3 != 2:
            Y = 6
        else:
            Y = 3*(1+3**v(P-w-1))
            check(order(6, Y) == 1)
        check(Y <= P+3 and v(Y) == 1 and order(Y, u) == 1)
        check(all(v(Y+l) < l for l in range(1, t+2)))
        large += 1

    for y in range(1, P):
        S = [(a, v(y+a)) for a in range(1, t+2)
             if v(y+a) >= max(1, a-1)]
        for a, m in S:
            check(y+a <= P and v(y) < m)
            check(all(b >= a+3**m for b, n in S if b != a and n >= m))
            shifts += 1
    check(order(2*A, P+A) == t-1 and order(P, P) == t)
    for q in range(1, t-1):
        check(order(A+3**q, P+A) == q)

    # All pairs through t=6. At larger t vary the first argument and use
    # the two endpoints, both sides of powers of three and one interior point.
    def sample(lo, hi):
        if t <= 6:
            return range(lo, hi+1)
        points = {lo, lo+1, (lo+hi)//2, hi-1, hi}
        points.update(c+j for r in range(t+1)
                      for c in (3**r, P-3**r) for j in (-1, 0, 1))
        return sorted(x for x in points if lo <= x <= hi)

    for delta in range(1, P):
        y = P-delta
        q = v(delta)
        for x in sample(delta+1, P-1):
            if (x+y) % 2 == 0:
                check(order(y, x) < min(q, v(x)))
                inner += 1
        # Taking b=delta maximizes the range of s for this row.
        for s in sample(delta+1, P-delta-1):
            for l in range(q+2):
                X = P+s+l
                check(X < 2*P)
                if (X+y) % 2 == 0:
                    check(order(y, X) < min(q, v(X)), P, delta, s, l)
                    outer += 1

    print(f"P={P} tests={tests} large={large} shifts={shifts} inner={inner} outer={outer}")


def insert(pivots, col, add=True):
    for i in range(len(col)):
        x = col[i] % 3
        if x == 0:
            continue
        if i not in pivots:
            if add:
                pivots[i] = [x*z % 3 for z in col]
            return True
        col = [(a-x*y) % 3 for a, y in zip(col, pivots[i])]
    return False


def parity(k):
    A = 3**k
    tests = nonzero = 0
    for b in range(1, A//3+1):
        for q in range(k):
            Q = 3**q
            for p in (0, 1):
                rows = range(p, b, 2)
                ds = [d for d in range(1, A//Q) if d % 3 and d % 2 == p]
                cols = {}
                for m in rows:
                    if (m+1) % Q == 0:
                        col = [(m+r+2)*comb(m+r, m) % 3 for r in rows]
                        cols[m] = col + [comb(Q*d-1, m) % 3 for d in ds]

                # If all samples vanish, only m+1 divisible by 3Q can remain.
                basis = {}
                for m in cols:
                    if (m+1) % (3*Q) == 0:
                        insert(basis, cols[m])
                for m in cols:
                    if (m+1) % (3*Q):
                        check(insert(basis, cols[m]), A, b, q, p, m)
                tests += 1

                # Test the full layer, including d beyond the smaller power.
                if q > 0:
                    basis = {}
                    indices = list(cols)
                    for s in reversed(range(A//Q)):
                        while indices and indices[-1] >= Q*(s-1):
                            insert(basis, cols[indices.pop()])
                        target = [0]*len(rows) + [d*comb(d, s) % 3 for d in ds]
                        if any(target):
                            check(insert(basis, target, False), A, b, q, p, s)
                            nonzero += 1
    print(f"A={A} small_b={A//3} layers={tests} binomials={nonzero}")


if __name__ == "__main__":
    for t in range(2, 10):
        poles(t)
    for k in range(2, 6):
        parity(k)

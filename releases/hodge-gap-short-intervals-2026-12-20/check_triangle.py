"""Independent integer checks on the triangle and short interval arguments."""

from functools import lru_cache


def check(test, *args):
    if not test:
        raise ArithmeticError(args)


def valuation(a):
    check(a > 0)
    n = 0
    while a % 3 == 0:
        n += 1
        a //= 3
    return n


@lru_cache(None)
def factorial(a):
    return 0 if a < 3 else a//3 + factorial(a//3)


def order(x, y):
    # -v_3 of the unshifted binomial divided by (x+y)/2.
    check(x > 0 and y > 0 and (x+y) % 2 == 0, x, y)
    return factorial(x) + factorial(y) - factorial(x+y-1)


def test(k):
    A = 3**k
    P = 3*A
    g = P+(P-1)//2-1
    count = 0
    moves = 0
    short = 0
    edge = 0

    def anchor(Q, u):
        w = u//Q
        if w % 2:
            return Q
        if w % 3 != 2:
            return 2*Q
        H = P//Q
        diff = H-w % H
        if diff == 1:
            return P+Q
        return Q*(1+3**valuation(diff-1))

    for q in range(1, k+1):
        Q = 3**q
        for u in range(Q, g+1, Q):
            Y = anchor(Q, u)
            check(min(Y, u) < P and Y <= P+Q)
            check(order(Y, u) == q and valuation(Y) == q, q, u, Y)
            check(all(valuation(Y+l) < l for l in range(1, k+3)))
            if Y > 2*Q:
                check(order(2*Q, Y) == q)
            count += 1

    def shifts(x):
        return [(a, valuation(x+a)) for a in range(1, k+3)
                if valuation(x+a) >= max(1, a-1)]

    for x in range(1, P):
        positions = shifts(x)
        for a, m in positions:
            check(a <= P-x and m > valuation(x) and m <= k+1)
            check(all(b >= a+3**m for b, n in positions if b != a and n >= m))
            Y = P if x+a == P else anchor(3**m, x+a)
            check(order(x+a, Y) == m and valuation(Y) == m)
            if x+a == 2*A:
                check(order(x+a, 2*A//3) == k-1)
            moves += 1
    for x in range(A+1, P, 2):
        check(order(x, 2*A) <= k-2 or x == 2*A, x)
    for x in range(2, P+A, 2):
        check(order(x, 2*A) < k)

    def test_col(d):
        q = valuation(d)
        Q = 3**q
        if d % 2 == 0:
            return A+Q
        if d == Q:
            return A
        r = valuation(d//Q-(d//Q) % 3)+q
        check(q < r < k)
        return A+Q+3**r

    for d in range(1, A):
        y = 2*A-d
        q = valuation(d)
        Q = 3**q
        if q:
            X = test_col(d)
            check(A <= X < 2*A and order(y, X) == q)
            if X != A:
                check(not shifts(X), X)
                if X % 2:
                    check(order(X, A) == q)
                else:
                    for m in range(q, k):
                        check(order(X, A+3**m) == q)
            else:
                check(all(a == d for a, m in shifts(y)))
        for a, m in shifts(y):
            check(a <= d)
            if a < d:
                X = test_col(d-a)
                check(order(y+a, X) == m)
                if X == A:
                    check(all(b == d for b, n in shifts(y) if n > m))
            short += 1

    for r in range(1, k):
        R = 3**r
        M = A//R
        for X in list(range(R, A+1, R)) + list(range(P, P+A+1, R)):
            u = (X % P)//R
            if X % 2 == 0:
                d = M-1
            elif u == M:
                d = 1
            elif u % 2:
                d = u if u % 3 else u+2
            elif u % 3 != 2:
                d = u+1
            elif u < M-1:
                d = u + 3**valuation(u+1)
            else:
                check(X == P+A-R and valuation(X) == r)
                for t in range(3*R, A, 6*R):
                    check(order(2*A-t, X) < r)
                continue
            check(0 < d < M and d % 3 and order(2*A-R*d, X) == r, r, X, d)
            edge += 1

    print(f"k={k} diagonal={count} triangle_shifts={moves} short_shifts={short} lower={edge}")


if __name__ == "__main__":
    for k in range(2, 9):
        test(k)

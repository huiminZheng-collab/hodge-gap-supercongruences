"""Finite arithmetic checks for the interval beyond the third, Python 3.9+."""

from math import comb


def check(ok, *args):
    if not ok:
        raise ArithmeticError(args)


def rank(rows):
    basis = {}
    for row in rows:
        row = list(row)
        for j in range(len(row)):
            z = row[j] % 3
            if not z:
                continue
            if j not in basis:
                basis[j] = [z*x % 3 for x in row]
                break
            row = [(x-z*y) % 3 for x, y in zip(row, basis[j])]
    return len(basis)


def parity(i, j, odd):
    return comb(i, j) % 3 if (i-j) % 2 == odd else 0


def radical(k):
    A = 3**k
    P = 3*A
    B = A//3
    h = (A-1)//2
    n = A+h
    # Interpolation evaluations from the original h_m with l-P=-x-1.
    # Exact integer binomial recurrence avoids polynomial truncation identities.
    weights = [[(i, parity(i, m, 1)) for i in range(m+1, P, 2)
                if parity(i, m, 1)] for m in range(n)]
    evaluation = []
    for l in range(2*A):
        z = [1]
        for r in range(1, P+n):
            z.append(z[-1]*(l-P-r+1)//r)
        evaluation.append([(z[P+m]+sum(z[i]*v for i, v in weights[m])) % 3
                           for m in range(n)])
        for m, x in enumerate(evaluation[l]):
            check(x == (parity(l, m, 0)+(m == l)) % 3, k, l, m)
    K = [[(i+j+2)*comb(i+j, i)*((i+j) % 2 == 0) % 3 for j in range(n)]
         for i in range(n)]
    generators = []
    tests = []
    for m in range(h-1):
        j, r = divmod(m, 3)
        a = [0]*n
        for i in range(B):
            a[3*i+r] = parity(i, j, 1)
        a[A+m] = 1
        check(all(sum(x*y for x, y in zip(a, row)) % 3 == 0
                  for row in K), k, m)
        value = [sum(x*y for x, y in zip(a, row)) % 3 for row in evaluation]
        for d in range(A):
            u, v = divmod(d, 3)
            target = ((u == j)*(parity(v, r, 0)+(v == r))
                      - parity(u, j, 1)*parity(v, r, 1)) % 3
            check(value[A+d] == target, k, m, d)
            if r == 2:
                check(value[A+d] == 2*(m == d), k, m, d)
        if m == B-1:
            check([i for i, t in enumerate(a) if t] == [2*B-1, 4*B-1])
            check(value[2*B-1] and not value[2*A-1])
        generators.append(a)
        tests.append(value[:A-1])
    for c in range(1, h+1):
        b = A+c
        nullity = b-rank(row[:b] for row in K[:b])
        check(nullity == min(c, h-1), k, b)
        check(rank(tests[:nullity]) == nullity, k, b)
        check(all(not any(v[b:]) for v in generators[:nullity]))
    return h, len(generators)


def v(x):
    check(x > 0)
    q = 0
    while x % 3 == 0:
        x //= 3
        q += 1
    return q


def fac(x):
    return 0 if x < 3 else x//3+fac(x//3)


def order(x, y):
    check(x > 0 and y > 0 and (x+y) % 2 == 0, x, y)
    return fac(x)+fac(y)-fac(x+y-1)


def poles(k):
    A = 3**k
    P = 3*A
    B = A//3
    check(order(2*A, P+A) == k)
    check(order(A, B) == k-1 and order(A, P) == k)
    check(order(2*A-B, B) == order(2*A-B, P) == k-1)
    check(order(2*A-B, P+2*B) < k-1)
    for l in range(1, k+3):
        check(v(A+l) < max(1, l-1) and v(P+l) < max(1, l-1))
    cases = 0
    for q in range(1, k):
        Q = 3**q
        M = A//Q
        check(order(A+Q, P+A) == q)
        if M == 3:
            continue
        for s in range((M+1)//2):
            for d in [M-1, M-1-3**v(s+1)]:
                check(M/2 < d < M and d % 3)
                X = Q*s
                if (d-X) % 2:
                    X += P
                if not X:
                    X = P+A
                check(order(2*A-Q*d, X) == q, q, s, d, X)
                cases += 1
    return cases


if __name__ == "__main__":
    for k in range(2, 5):
        h, m = radical(k)
        print(f"P={3**(k+1)} sizes={h} generators={m}")
    for k in range(2, 9):
        count = poles(k)
        print(f"k={k} upper_tests={count} calibration=ok final=ok")

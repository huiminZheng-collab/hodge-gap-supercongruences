"""Direct checks of the two evaluations on the singular families. Python 3.9+."""

from math import comb


def require(value):
    if not value:
        raise ArithmeticError("identity failed")


def rank(rows):
    pivots = {}
    for row in rows:
        v = row[:]
        while any(v):
            i = next(i for i, a in enumerate(v) if a)
            if i not in pivots:
                pivots[i] = [x*v[i] % 3 for x in v]
                break
            v = [(x-v[i]*y) % 3 for x, y in zip(v, pivots[i])]
    return len(pivots)


def small_binomial(n, k):
    """Lucas evaluation at 3 for a nonnegative upper argument."""
    value = 1
    while k:
        if k % 3 > n % 3:
            return 0
        if n % 3 == 2 and k % 3 == 1:
            value = -value
        n, k = n // 3, k // 3
    return value % 3


def row(P, l, js):
    # Directly contract the interpolation columns against the row for X^(b+l).
    # Drop the common sign. The exponent l-P can be raised by 3P for k<2P.
    c = [small_binomial(l+2*P, k) for k in range(P)]
    return {j: (small_binomial(l+2*P, P+j)
                + sum(c[k]*small_binomial(k, j) for k in range(j+1, P, 2))) % 3
            for j in js}


def test(A):
    P = (3*A)**2
    B = A // 3
    x = list(range(3, A+1, 6))
    y = [j+1 for j in x]
    z = x + [j+2 for j in x]
    rows = []
    for m in (1, 2):
        l = m*P//3 - 2
        h = P-l-1
        require(h % 3 != 0)
        a = 1
        while 3**a <= h+a:
            require((h+a) % (3**a) != 0)
            a += 1
        r = row(P, l, y+z)
        require(all(r[j] == (((-1)**j)*(j+1)*int((l+j) % 2 == 0)) % 3 for j in r))
        rows.append(r)
    for b, basis in [(A+1, [x]), (A+2, [x, y]), (2*A-2, [z, y]), (2*A-1, [z])]:
        require(b + 2*P//3 - 2 <= P-2*b)
        K = [[(i+j+2)*comb(i+j, i) % 3 if (i+j) % 2 == 0 else 0
              for i in range(b)] for j in range(b)]
        nullity = b-rank(K)
        require(nullity == len(basis))
        for vec in basis:
            require(max(vec) < b)
            require(all(sum(col[j] for j in vec) % 3 == 0 for col in K))
        ev = [[sum(r[j] for j in vec) % 3 for r in rows] for vec in basis]
        require(rank(ev) == nullity)
        print(f"P={P} b={b} nullity={nullity} evaluations={ev}")


if __name__ == "__main__":
    for size in (9, 27, 81):
        test(size)

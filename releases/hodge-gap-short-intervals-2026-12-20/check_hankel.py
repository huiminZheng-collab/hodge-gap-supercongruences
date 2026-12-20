"""Compare ternary digit ranks, Hankel ranks and the nullity recursion."""
from functools import cache
from math import comb


def rank(rows):
    """Pivot elimination over F_3. Two bit sets hold the 1 and -1 positions."""
    basis = {}
    for row in rows:
        a = b = 0
        for i, x in enumerate(row):
            if x % 3 == 1:
                a |= 1 << i
            elif x % 3:
                b |= 1 << i
        while a | b:
            pivot = (a | b) & -(a | b)
            if b & pivot:
                a, b = b, a
            if pivot not in basis:
                basis[pivot] = a, b
                break
            c, d = basis[pivot]
            u, v = ~(a | b), ~(c | d)
            # Subtract the normalized pivot row (c,d).
            a, b = (a & v) | (d & u) | (b & c), (b & v) | (c & u) | (a & d)
    return len(basis)


@cache
def bin3(a, b):
    return comb(a, b) % 3


def digit(h):
    # In the shifted basis X=z+1, sum the three translates of X^(h+j).
    # The common unit prefactor leaves the rank and kernel unchanged.
    g = (h-1)//2
    return [[-bin3(h+j, i) if (h+j-i) % 2 == 0 else 0
             for j in range(g)] for i in range(g)]


def hankel(e, eps):
    powers = {1}
    q = 1
    while q < 2*e:
        q *= 3
        powers.add(q)
    return [[int(i+j+1+eps in powers) for j in range(e)] for i in range(e)]


def nu(e, eps):
    while e:
        q = 1
        while 3*q <= 2*e+eps-1:
            q *= 3
        length = q-eps
        if e >= length:
            return e-length
        assert 0 < length-e < e
        e = length-e
    return 0


def check_ranks():
    for eps in (0, 1):
        orders = range(4-eps, 405, 2)
        nullities = []
        for h in orders:
            e = h//2
            g = e+eps-1
            d = g-rank(digit(h))
            k = e-rank(hankel(e, eps))
            assert d == k == nu(e, eps), (h, d, k, nu(e, eps))
            nullities.append(d)
        print("eps", eps, "orders", len(orders), "first", orders[0], "last", orders[-1],
              "full rank", nullities.count(0), "max nullity", max(nullities), "PASS")


def check_kernels(P):
    families = vectors = 0
    for eps in (0, 1):
        for b in range(1, (P+eps)//2+1):
            n = P+eps-2*b
            for side, h in enumerate((2*P-eps+2*b, 4*P+eps-2*b)):
                M = digit(h)
                g = len(M)
                assert g-rank(M) == b, (P, eps, b, side)
                families += 1
                for j in range(b):
                    # X^u (X^2-1)^v, with X=z+1 and X^3-X=z^3-z.
                    u, v = (n+j, j) if side == 0 else (j, n+j)
                    assert u+2*v < g
                    col = [(u+2*r, (-1)**(v-r)*bin3(v, r))
                           for r in range(v+1) if bin3(v, r)]
                    assert col[-1] == (u+2*v, 1)  # distinct leading degrees
                    assert all(sum(row[i]*x for i, x in col) % 3 == 0
                               for row in M), (P, eps, b, side, j)
                    vectors += 1
    print("P", P, "families", families, "basis vectors", vectors, "PASS")


if __name__ == "__main__":
    check_ranks()
    for P in (1, 3, 9, 27, 81):
        check_kernels(P)

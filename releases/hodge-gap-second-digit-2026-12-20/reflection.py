"""Kernel coordinates after each reflection, using the full binomial matrix."""

from math import comb
from detect import rank, require


def multiply(M, x):
    return [sum(a*b for a, b in zip(row, x)) % 3 for row in M]


def sums(x):
    return [sum(x[s+3::6]) % 3 for s in range(2)]


def check(A):
    N = 3*A
    K = [[(i+j+2)*comb(i+j, i) % 3 if (i+j) % 2 == 0 else 0
          for i in range(N)] for j in range(N)]
    C = [[comb(i+j, i) % 3 if (i+j) % 2 == 0 else 0
          for i in range(A)] for j in range(A)]
    L = [[(-1)**i * c + int(i+j == A-1) for j, c in enumerate(row)]
         for i, row in enumerate(C)]

    def basis(b):
        T = 1
        while 3*T <= b:
            T *= 3
        if T < 9:
            return []
        if b <= 2*T:
            if min(b-T, 2*T-b) not in (1, 2):
                return []
            special = {3*i for i in range(1, T//3+1, 2)}
            x = [int(i in special or (b > T+2 and i-2 in special))
                 for i in range(b)]
            y = [int(i-1 in special) for i in range(b)]
            return [x, y] if min(b-T, 2*T-b) == 2 else [x]
        if T != A:
            return stored[b]
        r = N-b
        result = []
        for v in basis(r):
            w = v+[0]*(N-r)
            z = [multiply(L, w[s::3]) for s in range(3)]
            x = []
            for a, c, d in zip(*z):
                x.extend((-(4*a+2*d) % 3, -2*c % 3, -a % 3))
            x.reverse()
            require(not any(x[b:]))
            rhs = [(-1)**(i//3)*a*(2 if i % 3 == 2 else 1) % 3
                   for i, a in enumerate(w)]
            require(multiply(K, x) == rhs[::-1])
            f0, f1 = sums(v)
            require(sums(x) == [f0, (-f1) % 3])
            result.append(x[:b])
        return result

    for b in range(A, N):
        vectors = basis(b)
        stored[b] = vectors
        if b <= 2*A or not vectors:
            continue
        require(b-rank([row[:b] for row in K[:b]]) == len(vectors))
        for x in vectors:
            require(all(not v or (i//3) % 2 == 1 for i, v in enumerate(x)))
            f0, f1 = sums(x)
            vals = [sum((-1)**i*(i+1)*a for i, a in enumerate(x) if i % 2 == j) % 3
                    for j in (1, 0)]
            require(vals == [(-f0) % 3, 2*f1 % 3])
        vals = [sums(x) for x in vectors]
        require(rank(vals) == len(vectors))
        print(f"b={b} r={N-b} nullity={len(vectors)} block sums={vals}")


if __name__ == "__main__":
    stored = {}
    for size in (9, 27, 81):
        check(size)

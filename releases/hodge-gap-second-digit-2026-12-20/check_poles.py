"""Arithmetic checks for the middle interval and successive pole tests."""

from math import comb


def require(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def val(a):
    require(a > 0)
    v = 0
    while a % 3 == 0:
        a //= 3
        v += 1
    return v


def lucas(a, b):
    c = 1
    while b and c:
        c *= comb(a % 3, b % 3)
        c %= 3
        a, b = a//3, b//3
    return c


def test(k):
    h = 3**k
    P = 27*h
    T = 3*h
    periodic = 0
    bad = multi = 0
    direct = 0

    def probe(y, x, r):
        nonlocal direct
        require(3*h <= y < P and 3*h <= x < P and (x+y) % 2 == 0, y, x)
        require(val(y) == r and lucas(P-y, x), k, y, x, r)
        if k <= 4:
            require(val(comb(x+y, x))-val(x+y) == -r, x, y)
            direct += 1

    for d in range(1, T):
        q = val(d)
        if q >= k:
            continue
        for M in (4, 7):
            y = M*T-d
            require(val(y) == q)
            x = (2 if y % 2 else 1)*T + 3**q
            probe(y, x, q)
            moves = []
            a = 1
            while 3**a <= y+a:
                if val(y+a) >= a:
                    moves.append((a, val(y+a)))
                a += 1
            if d < h:
                # The high digit at h is zero even after an exceptional shift.
                for X in (5, 8):
                    for residue in (0, 3**q, h-3**q):
                        z = X*h+residue
                        require(lucas(P-y, z) == 0)
                        require(all(lucas(P-y-a, z) == 0 for a, _ in moves))
                        anchor = (3 if (z-3**q) % 2 else 6)*T+3**q
                        require(lucas(P-anchor, z) != 0)
                        periodic += 1
            bad += len(moves)
            multi += int(len(moves) > 1)
            for a, m in moves:
                require(q < a <= m <= k+1)
                require(all(c > m for c, n in moves if n > m))
                require(all(c == a for c, n in moves if n == m))
                z = y+a
                u = 0 if m == k+1 else 3**m
                w = (1 if (z-u) % 2 else 2)*T+u
                probe(z, w, m)
                require(val(w) == m)
                require(all(val(w+l) < l for l in range(1, k+2)))
                anchor = (3 if (w-3**q) % 2 else 6)*T+3**q
                if a % 2 == 0:
                    probe(anchor, w, q)
                    probe(anchor, x, q)
                else:
                    require((w-y) % 2 == 1)
            require(all(val(x+l) < l for l in range(1, k+2)))
    tests = 0
    # At every depth try every possible shifted boundary argument with
    # adequate divisibility, using the original positive binomial.
    for r in range(k):
        f = 3**r
        for X in list(range(f, T+r+1, f))+list(range(P, P+h+r+1, f)):
            y = (3 if (X-f) % 2 else 6)*T+f
            require((y+X) % 2 == 0 and lucas(y+X-1, X) != 0, k, r, X)
            tests += 1
    print(f"k={k} bad shifts={bad} multiple={multi} direct={direct} boundary probes={tests} periodic={periodic}")


if __name__ == "__main__":
    for k in range(3, 9):
        test(k)

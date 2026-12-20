"""Check the translated columns by the sum of the three digit powers.
Each vector uses separate bit masks for 1 and 2.
"""


def require(condition, *args):
    if not condition:
        raise ArithmeticError(args)


def add(x, y):
    a, b = x
    c, d = y
    return ((a ^ c) & ~(b | d)) | (b & d), ((b ^ d) & ~(a | c)) | (a & c)


def times(x, r, neg, mask):
    a, b = x[::-1] if neg else x
    return add(x, ((a << r) & mask, (b << r) & mask))


def power(x, r, neg, m, mask):
    # Frobenius on the factors (1 +/- X^r).
    while m:
        for _ in range(m % 3):
            x = times(x, r, neg, mask)
        m //= 3
        r *= 3
    return x


def insert(pivots, x, tag):
    a, b = x
    while a | b:
        v = (a | b).bit_length()-1
        if (b >> v) & 1:
            a, b = b, a
        if v not in pivots:
            pivots[v] = b, a
            return
        a, b = add((a, b), pivots[v])
    raise ArithmeticError(tag)


def case(A, b):
    P = 3*A
    n, g = P-2*b, P+b-1
    c = A-b
    L = A if 2*b < A or not c else A-1 if c == 1 else 2*c
    mask = (1 << g)-1
    early = (1 << n)-1
    full = (1 << P)-1
    par = [sum(1 << j for j in range(i, g, 2)) for i in (0, 1)]
    h = power((1, 0), 1, False, 2*P+2*b, mask)
    r1, r2 = {}, {}
    vis = hits = 0
    for j in range(n+1):
        # Sum of the powers at X, X+1, X-1 below degree g.
        # For matching parity this is twice the binomial coefficient.
        a, z = h
        v = (z & par[j % 2], a & par[j % 2])
        # (1-X^2)^(-b) = (1-X^2)^c (1+X^(2A)) to precision g.
        v = times(power(v, 2, True, c, mask), 2*A, False, mask)
        v1, v2 = v
        if j < L:
            insert(r1, (v1 & early, v2 & early), (A, b, j, "early"))
        if j < n:
            insert(r2, (v1 & full, v2 & full), (A, b, j, "full"))
        if j <= L:
            vis |= v1 | v2
        m = P+j-1
        if 1 <= j < b and (m-n-1) % 3 == 0:
            require((v1 | v2) >> m & 1, A, b, m, "tail")
            hits += 1
        h = times(h, 1, False, mask)
    for m in range(n+1, P, 3):
        require(vis >> m & 1, A, b, m, "visibility")
        hits += 1
    require(hits == b, A, b, hits)
    return L, n, hits


if __name__ == "__main__":
    for A in (9, 27, 81, 243):
        cases = [case(A, b) for b in range(A//3+1, A+1)]
        L, n, hits = map(sum, zip(*cases))
        print(f"A={A} sizes={len(cases)} early={L} full={n} entries={hits}")

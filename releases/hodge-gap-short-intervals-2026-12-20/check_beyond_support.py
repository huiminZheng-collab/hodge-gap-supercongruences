"""Restriction and visibility checks beyond the third."""
from check_super import add, power, require, times


def extend(pivots, vector):
    a, b = vector
    while a | b:
        k = (a | b).bit_length() - 1
        if (b >> k) & 1:
            a, b = b, a
        if k not in pivots:
            pivots[k] = b, a
            return True
        a, b = add((a, b), pivots[k])
    return False


def case(A, c):
    P, b = 3*A, A+c
    n, g = P-2*b, P+b-1
    mask = (1 << g)-1
    prefix = (1 << b)-1
    parity = [sum(1 << m for m in range(i, g, 2)) for i in (0, 1)]
    # Generate the two nonzero translates of (X+a)^(2*P+2*b+j).
    h = power((1, 0), 1, False, 2*P+2*b, mask)
    early, full = {}, {}
    seen = 0
    for j in range(b):
        a, z = h
        v = z & parity[j % 2], a & parity[j % 2]
        # (1-X^2)^(-b) = (1-X^2)^(P-b) to precision g.
        x, y = power(v, 2, True, P-b, mask)
        expected = j < n or (j-n) % 3 != 0
        require(extend(early, (x & prefix, y & prefix)) == expected,
                A, b, j, "prefix")
        require(extend(full, (x, y)) == expected, A, b, j, "full")
        seen |= x | y
        h = times(h, 1, False, mask)
    require(len(early) == len(full) == A, A, b, "rank")
    needed = [m for m in range(b, g) if (m-g) % 3 != 0]
    for m in needed:
        require((seen >> m) & 1, A, b, m, "visibility")
    require(len(needed) == 2*A, A, b, "rows")
    return b, len(early), len(needed)


if __name__ == "__main__":
    for A in (9, 27, 81, 243):
        cases = [case(A, c) for c in range(1, (A+1)//2)]
        columns, rank, rows = map(sum, zip(*cases))
        print(f"A={A} sizes={len(cases)} columns={columns} rank={rank} rows={rows}")

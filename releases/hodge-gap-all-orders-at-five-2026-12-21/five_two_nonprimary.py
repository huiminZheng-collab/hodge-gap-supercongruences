"""Independent low-minor checks in the two-deletion calculation at p = 5."""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from itertools import permutations


def multiply_linear(f, a, b):
    """Truncate (a + b X) f to terms of degree at most three."""
    return [(a*x + b*y) % 5 for x, y in zip(f, [0] + f)]


def rows(t, k):
    Q = [[0]*4 for _ in range(4)]
    for b in range(5):
        f = [1, 0, 0, 0]
        for residue, count in enumerate((2, 2, t, k, t)):
            for _ in range(count):
                for h in range(1, (residue - 1) % 5 + 1):
                    inv = pow(h, -1, 5)
                    f = multiply_linear(f, 1 + b*inv, inv)
        for j in range(4):
            for i, value in enumerate(f):
                Q[i][j] = (Q[i][j] + value) % 5
            f = multiply_linear(f, b, 1)
    return Q


def minor(Q, n):
    result = 0
    for perm in permutations(range(n + 1)):
        term = 1
        for i, j in enumerate(perm):
            term *= Q[i][j] * (-1)**sum(l > j for l in perm[:i])
        result += term
    return result % 5


def check(t, k):
    Q = rows(t, k)
    assert Q[0] == [1, 0, 0, 0] and Q[1] == [(2*t-k) % 5, 1, 0, 0]
    assert minor(Q, 1) == 1
    if Q[1][0]:
        return 1
    mu = pow(3, t+k, 5)
    assert Q[2][0] == mu and minor(Q, 2) == (1+mu) % 5
    if minor(Q, 2):
        return 2
    assert minor(Q, 3) == Q[3][2] == (4 if t == 1 else (-2*t) % 5)
    if minor(Q, 3):
        return 3
    return 0


if __name__ == '__main__':
    # t >= 2 and k >= 1 are periodic mod 20 at the relevant digits.
    # The positive digits with >= 4 zero factors have no retained coefficient.
    counts = [0]*4
    survivors = []
    for t in range(1, 22):
        for k in range(21):
            result = check(t, k)
            assert (result == 0) == (t % 5 == k % 5 == 0 and (t+k) % 4 == 2)
            counts[result] += 1
            if result == 0:
                survivors.append((t, k))
    print("representatives", sum(counts), "excluded by m1,m2,m3", counts[1:])
    print("primary", survivors)

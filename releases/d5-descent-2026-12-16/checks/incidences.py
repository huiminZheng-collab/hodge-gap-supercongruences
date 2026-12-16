"""Exhaust the four-automorphism incidence tests with shifts in E[4].

Use E[8] = (Z/8)^2, rho(a,b)=(-b,a). Every possible intersection
of two unequal slopes lies here. A horizontal constant at a bad
point necessarily has value in E[4]. No bound on other constants is
needed for this necessary-condition test.
"""
from collections import Counter
from itertools import combinations, product


def need(test, label):
    if not test:
        raise ArithmeticError(label)


def pt(x, y):
    return (x % 8)*8 + (y % 8)


def rot(a, j):
    x, y = divmod(a, 8)
    for _ in range(j % 4):
        x, y = -y, x
    return pt(x, y)


def plus(a, b):
    return pt(a//8+b//8, a % 8 + b % 8)


P = pt(4, 4)
H = {0, P}
torsion = [pt(x, y) for x, y in product(range(0, 8, 2), repeat=2)]
graphs = [[plus(rot(x, r), c) for x in range(64)] for r in range(4) for c in torsion]
inverse = [[v.index(y) for y in range(64)] for v in graphs]
meets = {(a, b): frozenset(x for x in range(64) if graphs[a][x] == graphs[b][x])
         for a, b in product(range(64), repeat=2) if a != b}
for (a, b), xs in meets.items():
    need(len(xs) == [0, 2, 4, 2][(a//16-b//16) % 4], 'intersection degree')


def test(ids):
    # Label 0 appears on graphs 0 and 2 in the tuple.
    # Mixed pairs must avoid b0. Over a good point with a mixed pair,
    # at least three moving sections are needed, even allowing constants.
    bad = set(H)
    for j, k in ((0, 1), (0, 3), (2, 1), (2, 3)):
        a, b = ids[j], ids[k]
        bad.difference_update(meets[a, b])
        if not bad:
            return 'both bad points excluded'
        for x in meets[a, b] - H:
            y = graphs[a][x]
            if sum(graphs[c][x] == y for c in ids) < 3:
                return 'good mixed pair too small'

    # At b0 some collision is essential. A constant there must have
    # the same label and also pass the good-point test everywhere else.
    for b0 in bad:
        values = [graphs[a][b0] for a in ids]
        if len(set(values)) < 4:
            return 'survivor'
        for j, y in enumerate(values):
            for k in (1-j % 2, 3-j % 2):
                x = inverse[ids[k]][y]
                if x == b0 or (x not in H and sum(graphs[c][x] == y for c in ids) < 3):
                    break
            else:
                return 'survivor'
    return 'no collision at b0'


def main():
    hist = Counter()
    for real in combinations(list(range(16))+list(range(32, 48)), 2):
        for imag in combinations(list(range(16, 32))+list(range(48, 64)), 2):
            # Simultaneously exchanging the two labels does not change a test.
            for pair in (imag, imag[::-1]):
                hist[test(real+pair)] += 1
    need(sum(hist.values()) == 2*496**2 and hist['survivor'] == 0, 'coverage')
    print('E[4] shifts, labeled cases', sum(hist.values()))
    for key in sorted(hist):
        print(key, hist[key])
    print('INCIDENCES_OK', hist['survivor'], 'survivors')


if __name__ == '__main__':
    main()

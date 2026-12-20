"""Projection tests using translates of the low monomials. Python 3.10+."""

from fractions import Fraction
from math import comb


def check(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def residue(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def low_columns(p, upper):
    d = len(upper)
    g = (d - 1) // 2
    step = p - 1
    pref = [0] * g
    c = Fraction(1)
    for j in range(0, g, step):
        pref[j] = residue(c, p)
        k = j // step
        c *= Fraction(d + 2*k, 2*k+2)
    thresholds = [(residue(x, p) - 1) % p for x in upper]
    cols = [[0] * g for _ in range(g)]
    for b in range(p):
        # Translate D_0 and then multiply by successive powers of X+b.
        row = pref[:]
        for t in thresholds:
            for l in range(1, t+1):
                inv = pow(l, -1, p)
                row = [((b+l)*x+y)*inv % p for x,y in zip(row, [0]+row)]
        for k in range(g):
            cols[k] = [(x+y) % p for x,y in zip(cols[k], row)]
            row = [(b*x+y) % p for x,y in zip(row, [0]+row)]
    return cols


def independent(rows, p):
    basis = {}
    for r in rows:
        v = list(r)
        for i in sorted(basis):
            if v[i]:
                v = [(a-v[i]*b) % p for a,b in zip(v,basis[i])]
        i = next((k for k,a in enumerate(v) if a), None)
        if i is not None:
            basis[i] = [x*pow(v[i], -1, p) % p for x in v]
        yield i is not None


def central(p, cols):
    g = len(cols)
    return [sum(comb(2*l,l)*pow(4, -l, p)*col[g-l*(p-1)]
                for l in range(1, g//(p-1)+1)) % p for col in cols]


def graph(p, d, r):
    """An enlarged graph for D < 2p(p-1), uniform for u >= 2."""
    D = d-2
    t = D-p*(p-1)
    g = (d-1)//2
    check(p >= 5 and 0 <= t < p*(p-1), 'range')
    J = [i for i in range(t+1) if (2*i-D) % p == 0]
    edges = set()
    for i in J:
        k = t-i
        check(k in J and k < g, 'mirror', i, k)
        if i != k and not (0 < i < r and 0 < k < r):
            edges.add(tuple(sorted((i,k))))
        for j in (k+1, k+2):
            if r <= j < g:
                edges.add(tuple(sorted((i,j))))
    return J, edges


def delete(p, Q, edges):
    remaining = edges.copy()
    while remaining:
        for i in range(len(Q)):
            adjacent = {a+b-i for a,b in remaining if i in (a,b)}
            if adjacent and all(independent([Q[j] for j in adjacent], p)):
                remaining = {e for e in remaining if i not in e}
                break
        else:
            break
    return remaining


def example(p, d, den):
    upper = [Fraction(1,2)]*(d-2)+[Fraction(1,den),Fraction(den-1,den)]
    cols = low_columns(p, upper)
    Q = list(zip(*cols[:2]))
    g = len(cols)
    J, edges = graph(p, d, 2)
    rank_J = sum(independent([Q[i] for i in J], p))
    check(rank_J < len(J), 'full row rank would suffice', p, d)
    check(all(any(Q[i]) for i in J), 'visible rows', p, d)
    check(not delete(p, Q, edges), 'graph', p, d)
    # In larger gaps the known columns increase and edges can only disappear.
    piv = list(independent(cols, p))
    candidates = [j for j in range(2,g)
                  if not piv[j-1] and piv[j] and all(cols[k][j] == 0 for k in range(j))]
    if d % 2 and not piv[-1] and not any(central(p, cols)):
        candidates.append(g)
    check(not candidates, 'first column', p, d, candidates)
    check(cols[0][0] and cols[0][1] and all(piv[:2]), 'gap obstruction', p, d)
    print(p, d, den, *cols[0][:2], len(J), rank_J, len(edges), len(candidates), sum(piv), g,
          'rows', ','.join(f'{i}=({Q[i][0]},{Q[i][1]})' for i in J))


if __name__ == '__main__':
    print('p d den q0 q1 size-J rank-J edges candidates low-rank g')
    for case in ((5,32,3), (7,58,4), (7,63,3), (7,65,3),
                 (11,134,3), (13,184,3), (17,308,3),
                 (11,145,3), (13,197,4), (17,325,3)):
        example(*case)

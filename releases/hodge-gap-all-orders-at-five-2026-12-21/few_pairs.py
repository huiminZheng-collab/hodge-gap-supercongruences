"""Finite arithmetic for one deleted pair and up to nine (2,4) pairs at five."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import lru_cache
from fractions import Fraction
from math import gcd, prod, comb
from collections import Counter

# The entries t_m, h_m count (2,4) pairs and entries 3 in orbit m.
BASE = {6: (0, 0), 7: (1, 2), 8: (1, 0), 9: (1, 2),
        12: (0, 2), 14: (2, 0), 18: (2, 0), 24: (2, 2)}
M = 5**8

def orbit(m):
    residues = [a*pow(m, -1, 5) % 5 for a in range(1, m) if gcd(a, m) == 1]
    return tuple(residues.count(i) for i in (0, 4, 3))

@lru_cache(None)
def term(m, n):
    return prod(Fraction(m*i+a, m*(i+1))
                for i in range(n) for a in range(1, m) if gcd(a, m) == 1)

@lru_cache(None)
def weight(m, n, b):
    ratio = Fraction(term(m, 5*n+b), term(m, n))
    return ratio.numerator * pow(ratio.denominator, -1, M) % M

@lru_cache(None)
def wp(m, n, b, e):
    return pow(weight(m, n, b), e, M)

def diff_matrix():
    # Coefficient matrix of the Newton polynomials 5*binom(z,i), i=0,...,6.
    out = [[Fraction(5)]]
    for i in range(1, 7):
        prev = out[-1]
        out.append([(a-(i-1)*b)/i for a, b in zip([0]+prev, prev+[0])])
    return [[x.numerator*pow(x.denominator, -1, M) % M for x in r] for r in out]

DIFF = diff_matrix()

def interpolate(vals):
    c = [0]*7
    for row in DIFF:
        for j, z in enumerate(row):
            c[j] += z*vals[0]
        vals = [b-a for a, b in zip(vals, vals[1:])]
    assert all(x % 5**(j+1) == 0 for j, x in enumerate(c))
    return tuple((x % M)//5**(j+1) for j, x in enumerate(c))

def raw(m, k, u, v, b):
    return interpolate([
        weight(m, n, b) * wp(2, n, b, k) * wp(3, n, b, u) * wp(4, n, b, v) % M
        for n in range(7)
    ])

def rows(m, k, u, v):
    W = [raw(m, k, u, v, b) for b in range(3)]
    q = [sum(col) for col in zip(*W)]
    U = [[0]*7 for _ in range(7)]
    for b,w in enumerate(W):
        for j in range(1, 7):
            for i in range(7):
                U[i][j] += sum(w[i-r]*comb(j,r)*b**(j-r) for r in range(min(i,j)+1))
    D = [[(U[i][j]-U[0][j]*q[i]) % (25 if i<5 else 5) for j in range(7)]
         for i in range(7)]
    return q, D

def rank(M):
    pivots = {}
    for row in M:
        x = [z%5 for z in row]
        for j in range(len(x)):
            y = x[j]
            if y == 0:
                continue
            if j in pivots:
                x = [(a-y*b)%5 for a,b in zip(x,pivots[j])]
            else:
                pivots[j] = [a*pow(y,-1,5)%5 for a in x]
                break
    return len(pivots)

def obstruction(q, D, depth):
    for ell in range(1, depth+1):
        if ell >= 3 and rank([r[1:ell] for r in D[3:ell+1]]) != ell-2:
            break
        if rank([r[1:ell+1] for r in D[1:ell+1]]) < ell:
            continue
        if any(q[i] % 5**min(ell+1-i, 2 if i < 5 else 1) for i in range(1, ell+1)):
            return 'm'+str(ell)
        if ell == 2 and D[1][1] % 5 == 0:
            if (D[1][2]*(q[2]//5)+D[1][3]*q[3]) % 5:
                return 'next'

def five(q, D):
    assert tuple(y%5 for y in q[1:4]) == (4,1,4)
    assert [[x%5 for x in r[1:5]] for r in D[1:5]] == [
        [0,4,4,4], [0,0,3,2], [0,0,0,2], [0,0,0,0]
    ]
    assert D[5][1] == 0
    x,y,z,w = [D[i][1]//5 for i in range(1,5)]
    if y:
        return 'det2'
    if z:
        return 'det3'
    assert (x,w) == (4,4)
    assert D[3][2]//5 != 0
    return 'det4'

def one(q, D):
    assert [x%5 for x in q[1:4]] == [0,2,0]
    assert [[x%5 for x in r[1:5]] for r in D[1:5]] == [
        [2,1,1,1], [2,1,3,3], [0,0,0,0], [0,0,0,0]
    ]
    if (D[1][1]*(q[1]//5)+D[1][2]*q[2])%5:
        return 'first'
    assert D[3][1]//5 != 0
    b = (D[2][2] - D[2][1]*D[1][2]*pow(D[1][1],-1,25))%25
    assert b in (5,10,15,20)
    return 'second'

def zero(q, D, h):
    if h%20 in (5,17):
        assert q[1]%5 and D[1][1]%5 == D[1][2]%5 == 0
        assert D[1][1]//5 and (D[1][1]//5+D[2][2])%5
        return 'z1'
    if h == 22:
        assert D[1][1]%5 and q[1]%25 == 5 and q[2]%5 == 0
        return 'z1'
    assert h in (24,44)
    assert D[1][1]%5 and D[2][1]%5 == 0 and D[2][2]%5
    assert q[1]%25 == q[3]%5 == 0 and q[2]%25 in (5,10,15,20)
    return 'z2'

def small():
    columns = "m1 m2 next m3 m4 m5 m6 z1 z2 first second det2 det3 det4".split()
    print('t', *columns)
    for t in range(10):
        counts = Counter()
        for m,(r,s) in BASE.items():
            for u in range(t-r+1):
                for h in range(100):
                    k = (h-s)%100
                    q,D = rows(m,k,u,t-r-u)
                    case = obstruction(q,D,6)
                    if not case:
                        if t == 0:
                            case = zero(q,D,h)
                        elif t == 1 and h%20 == 3:
                            case = one(q,D)
                        elif t == 5 and h%20 == 5:
                            case = five(q,D)
                        else:
                            raise AssertionError((m,k,t,u,h))
                    counts[case] += 1
        assert sum(counts[j] for j in columns) == 100*(8*t-1 if t else 2)
        print(t, *(counts[j] for j in columns))

if __name__ == "__main__":
    assert {m:orbit(m)[1:] for m in range(6,158) if m%5 and orbit(m)[0]==1} == BASE
    small()

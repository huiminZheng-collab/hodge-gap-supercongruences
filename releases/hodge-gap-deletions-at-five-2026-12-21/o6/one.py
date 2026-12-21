"""Independent FLINT check of the one-orbit large-w sieve, including q=23.

Run with python -B one.py using python-flint.  Matrix rows here are columns
of the digit operator (transpose).  A histogram key 0 denotes no witness.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd
from flint import nmod_poly, nmod_mat


def check(ok):
    if not ok:
        raise ArithmeticError("unexpected finite certificate")


def sieve(p, n, m):
    X = nmod_poly([0, 1], p)
    R = X**n
    deg = sum(gcd(j, m) == 1 for j in range(m))

    @lru_cache(None)
    def local(h, b, exponent):
        # Integer exponents on all retained translates. Do not discard
        # a nonunit translate of the fixed orbit, even for b>0.
        f = X**0
        for i in range(1, h):
            if gcd(i, h) != 1:
                continue
            for j in range(1, (i*pow(h, -1, p)-1) % p + 1):
                f *= (X+b+j)*pow(j, -1, p)
        return f.pow_mod(exponent, R)

    if p == 5:
        check(all(local(3,b,1) == local(4,b,1) for b in range(p)))
        check(all(int(local(h,1,1)[0]) == 3 for h in (2,3,4)))
    for h in (2,3,4):
        check([b for b in range(p) if local(h,b,1)[0]]
              == list(range(1+(p-1)//h)))
    shifts = [[(X+b)**j for b in range(p)] for j in range(n)]

    def first(x, y, z):
        d = x + 2*(y+z) + deg
        check(y+z >= 10 and n <= (d-1)//2 and n <= p)
        if p == 23:
            check(z >= 10)
        # At p=11 keep b=3 when z<10. At p=5 and 11 larger b
        # have order >=y+z. At p=23 use z>=10 for b>=6.
        last = (p-1)//4 + int(p == 11 and z < n)
        unit = (1-X**(p-1)).pow_mod((-d*pow(2,-1,p)) % p, R)
        W = [local(m,b,1)*local(2,b,x)*local(3,b,y)*local(4,b,z)*unit % R
             for b in range(last+1)]
        cols = []
        bad = False
        values = set()
        for j in range(n):
            col = sum((a*b for a,b in zip(W, shifts[j])), X*0)
            cols.append([int(col[i]) for i in range(n)])
            if j == 0:
                continue
            u,v = cols[:2]
            if j == 1 and (u[1] or (not u[0] and v[0])):
                bad = True
            if not bad:
                for i in ((0,1) if j==1 else (j,)):
                    if u[i]:
                        values.add(v[i]*pow(u[i],-1,p) % p)
                bad = len(values) > 1
            if bad and nmod_mat([r[:j+1] for r in cols],p).det():
                return j+1
        return 0

    return first


def count(first, triples):
    hist = Counter()
    survivors = []
    for t in triples:
        k = first(*t)
        hist[k] += 1
        if not k:
            survivors.append(t)
    return sorted(hist.items()),survivors


def run(m):
    print("core", m, flush=True)
    five = sieve(5,5,m)
    pairs = [(x,s) for x,s in product(range(5),range(20)) if not five(x,0,20+s-x)]
    print("q5 x mod 5, N mod 20", pairs, flush=True)
    target = {14:[(0,8),(3,8)], 24:[(1,6),(3,6)]}
    if m in target:
        check(pairs == target[m])
    eleven = sieve(11,10,m)
    possible = set((x,s%10) for x,s in pairs)
    pool = []
    for lo,hi in [(0,10),(10,120)]:
        triples = ((x,y+110*(z<10),z)
                   for x in range(110) for z in range(lo,hi)
                   for y in range(110) if (x%5,(x+y+z)%10) in possible)
        hist,left = count(eleven,triples)
        check(sum(v for k,v in hist) == (hi-lo)*22*11*len(possible))
        pool.extend(left)
        print("q11", lo, "<= z <", hi, "first sizes", hist, flush=True)
    print("q11 survivors", sorted(pool), flush=True)
    if m not in target:
        check(not pool)
        return
    check(len(pool) == 8 and min(z for x,y,z in pool) >= 32)
    mod22 = sorted(set(tuple(v%22 for v in t) for t in pool))
    check(len(mod22) == 4)
    # gcd(110,506)=22. Each triple mod 22 lifts independently to
    # 23^3 triples mod 506. Lift z to >=32 to preserve the active shifts.
    other = sieve(23,10,m)
    for a,b,c in mod22:
        triples = ((a+22*i,b+22*j,c+22*k+506)
                   for i,j,k in product(range(23),repeat=3))
        hist,left = count(other,triples)
        print("q23 (x,y,z) mod 22", (a,b,c), "first sizes", hist, flush=True)
        check(not left and sum(v for k,v in hist) == 23**3)


if __name__ == "__main__":
    for m in (14,24,7,8,9,12,18):
        run(m)
    print("PASS")

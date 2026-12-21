"""Independent checks of the odd a=1,2 exclusions using verify_iterates.py.

The truncated single-deletion test uses congruence classes modulo 486.
The double-deletion test uses only the observation at z = 1.
"""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import lru_cache
from collections import Counter
from math import prod
from verify_iterates import quotient, words, count, phi, MOD


def rows(a):
    def rec(budget,lower):
        if budget==0:
            yield ()
            return
        for m in range(lower,32*budget**2+1):
            if m%3 and count(m)<=budget:
                for tail in rec(budget-count(m),m):
                    yield (m,)+tail
    return list(rec(a,4))


def evaluator(seq,full):
    @lru_cache(None)
    def terms(i,n):
        data = []
        for b in words(i,full):
            m = 3**i*n+b
            h = quotient(2,n,m)
            if not full:
                assert h%3!=0
            data.append((prod(quotient(r,n,m) for r in seq)%MOD,h))
        return data

    @lru_cache(None)
    def x(i,k):
        if i==0:
            return 1
        def total(n):
            return sum(c*pow(h,k,MOD) for c,h in terms(i,n)) % MOD
        return total(1)*pow(total(0),-1,MOD)%MOD

    def diff(i,k):
        return (x(i,k)-x(i-1,k))%MOD
    return diff


def test(ds,r):
    # Each vector has length 1 (a fixed datum) or 5 (a full progression).
    vals = []
    for i,line in enumerate(ds,2):
        unit = 3**(r*i-3)
        if line[0]%unit:
            e = 1
            while line[0]%3**e==0:
                e += 1
            assert all((x-line[0])%3**e==0 for x in line)
            return 'valuation'
        assert all(x%unit==0 for x in line)
        small = [x//unit%9 for x in line]
        assert len({x%3 for x in small})==1
        vals.append(small)
    assert len(vals)==5
    if all(any((vals[j][0]-q*vals[j-1][0])%3 for j in (2,3,4)) for q in range(3)):
        return 'mod3'
    det = {(x*z-y*y)%9 for x,y,z in zip(*vals[2:])}
    assert len(det)==1 and 0 not in det,det
    return 'mod9'


def finite(a):
    counter = Counter()
    for seq in rows(a):
        delta = evaluator(seq,True)
        h0 = sum(map(phi,seq))-2*a
        for k in range(1,51-h0,2):
            if h0+k+2*a==3:
                continue
            ds = []
            for i in range(2,7):
                x = delta(i,k)
                ds.append([x])
                if x%3**((a+2)*i-3):
                    break
            counter[test(ds,a+2)] += 1
    print('finite a =',a,'cases =',sum(counter.values()),dict(counter))


def single():
    counter = Counter()
    for seq in rows(1):
        delta = evaluator(seq,False)
        for r in range(1,486,2):
            ds = [[delta(i,r+486*j) for j in range(5)] for i in range(2,7)]
            counter[test(ds,3)] += 1
    print('single classes modulo 486',dict(counter))


def double():
    counter = Counter()
    for seq in rows(2):
        delta = evaluator(seq,False)
        k,r = 1,0
        for i in range(2,8):
            w = 4*i-3
            for j in range(r,w-i):
                lifts = [k+2*x*3**j for x in range(3)]
                ok = [q for q in lifts if delta(i,q)%3**(i+j+1)==0]
                if not ok:
                    break
                assert len(ok)==1
                k = ok[0]
            if delta(i,k)%3**w:
                counter['valuation']+=1
                break
            r = w-i
        else:
            assert r>=17
            result = test([[delta(i,k)] for i in range(2,7)],4)
            print('double lift',seq,k,'mod',2*3**r,result)
            counter[result] += 1
    print('double classes by z=1 only',dict(counter))


if __name__=='__main__':
    finite(1)
    finite(2)
    single()
    double()

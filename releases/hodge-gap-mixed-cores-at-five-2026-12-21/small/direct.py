"""Independent standard-library calculation. No imports from the main sieve."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd, comb

if not __debug__:
    raise RuntimeError("Enable assertions")

SHIFT = 96
BASE = 1 << SHIFT
MASK = BASE - 1
assert 23*10**4*22**5*23**9 < BASE


@cache
def indices(m):
    return [i for i in range(1,m) if gcd(m,i)==1]


@cache
def unshifted(m,p):
    a = [1]
    for i in indices(m):
        k = (i*pow(m,-1,p)-1)%p
        for r in range(1,k+1):
            v = pow(r,-1,p)
            a = [(x+v*y)%p for x,y in zip(a+[0],[0]+a)]
    return a


@cache
def local(m,p,b,e):
    n = 5 if p==5 else 10
    if e==0:
        return 1
    if e==1:
        d = unshifted(m,p)
        a = [sum(v*comb(i,j)*pow(b,i-j,p) for i,v in enumerate(d) if i>=j)%p
             for j in range(n)]
        if p==5:
            a[4] = (a[4]+a[0]*len(indices(m))*3)%5
        return sum(t<<(SHIFT*i) for i,t in enumerate(a))
    v = local(m,p,b,e//2)*local(m,p,b,e-e//2)
    return sum((((v>>(SHIFT*i))&MASK)%p)<<(SHIFT*i) for i in range(n))


@cache
def vector(p,m,e):
    return tuple(local(m,p,b,e) for b in range(p))


def det(cols,p):
    k = len(cols)
    if k==2:
        return (cols[0][0]*cols[1][1]-cols[1][0]*cols[0][1])%p != 0
    a = [c[:k] for c in cols]
    for j in range(k):
        i = next((i for i in range(j,k) if a[i][j]),None)
        if i is None:
            return False
        a[i],a[j] = a[j],a[i]
        v = pow(a[j][j],-1,p)
        for i in range(j+1,k):
            if a[i][j]:
                w = a[i][j]*v%p
                a[i] = [(x-w*y)%p for x,y in zip(a[i],a[j])]
    return True


def possible(cols,p):
    """Form H^{-1}, then examine every binary diagonal with first entries 1,0."""
    n = len(cols)
    a = [[c[i] for c in cols]+[int(i==j) for j in range(n)] for i in range(n)]
    for j in range(n):
        i = next((i for i in range(j,n) if a[i][j]),None)
        if i is None:
            return None
        a[i],a[j] = a[j],a[i]
        s = pow(a[j][j],-1,p)
        a[j] = [s*v%p for v in a[j]]
        for i in range(n):
            if i!=j and a[i][j]:
                z = a[i][j]
                a[i] = [(x-z*y)%p for x,y in zip(a[i],a[j])]
    inv = [row[n:] for row in a]
    constraints = [(i,j,[inv[i][t]*cols[j][t]%p for t in range(n)])
                   for i in range(n) for j in range(i+1)]
    for tail in product((0,1),repeat=n-2):
        chi = (1,0)+tail
        active = [i for i,v in enumerate(chi) if v]
        if all(sum(f[t] for t in active)%p==(chi[i] if i==j else 0)
               for i,j,f in constraints):
            return True
    return False


def screen(p,core,triples):
    m,l = core
    order = len(indices(m))+len(indices(l))
    const = tuple(x*y for x,y in zip(vector(p,m,1),vector(p,l,1)))
    shifts = tuple(tuple((BASE+b)**j for b in range(p)) for j in range(10))
    def first(x,y,z):
        n = min(5 if p==5 else 10,(order+x+2*y+2*z-1)//2)
        assert n>=2
        a,c,d = vector(p,2,x),vector(p,3,y),vector(p,4,z)
        W = [(i,u*v*w*h) for i,(u,v,w,h) in enumerate(zip(a,c,d,const))
             if u and v and w and h]
        A = sum(t for b,t in W)
        C = sum(t*(BASE+b) for b,t in W)
        a0,a1 = (A&MASK)%p,((A>>SHIFT)&MASK)%p
        c0,c1 = (C&MASK)%p,((C>>SHIFT)&MASK)%p
        clash = bool(a1 or (not a0 and c0))
        if clash and (a0*c1-c0*a1)%p:
            return 2
        def read(v):
            return [((v>>(SHIFT*i))&MASK)%p for i in range(n)]
        a,c = read(A),read(C)
        cols = [a,c]
        for j in range(2,n):
            cols.append(read(sum(t*shifts[j][b] for b,t in W)))
            if not clash and a[j]:
                clash = any(a[i] and (a[i]*c[j]-c[i]*a[j])%p for i in range(j))
            if clash and det(cols,p):
                return j+1
        for k in range(n,1,-1):
            ok = possible(cols[:k],p)
            if ok is not None:
                return 0 if ok else -k
        return 0
    hist,left = Counter(),[]
    for t in triples:
        k = first(*t)
        hist[k] += 1
        if not k:
            left.append(t)
    return hist,left


def main():
    ms = [m for m in range(6,25) if m%5 and sum(5*i<m for i in indices(m))==1]
    assert len(ms)==8
    counts = [Counter() for _ in range(4)]
    for core in combinations(ms,2):
        short = ((x,y,z) for y in range(10) for z in range(10-y) for x in range(230))
        a,left = screen(5,core,short)
        b,tail = screen(11,core,left)
        assert sum(a.values())==12650 and not tail
        phase = ((x,40+s-x,0) for x in range(5,10) for s in range(20))
        _,good = screen(5,core,phase)
        assert len(good)==1
        X,Y,_ = good[0]
        x5,s = X%5,(X+Y)%20
        def actual():
            for x in range(x5,110,5):
                for y in range(110):
                    for z in range((s-x-y)%10,120,10):
                        v = y+110*(y+z<10)
                        u = x+110*((x+v+z)%20!=s)
                        assert (u+v+z)%20==s and v+z>=10
                        yield u,v,z
        c,pool = screen(11,core,actual())
        assert sum(c.values())==29040
        d = Counter()
        if core==(14,24):
            reps = sorted((x%110,y%110,z) for x,y,z in pool)
            assert reps==[(53,20,31),(108,75,31)]
            lifts = ((x%22+22*i,y%22+22*j,z%22+22*k+506)
                     for x,y,z in reps for i,j,k in product(range(23),repeat=3))
            d,rest = screen(23,core,lifts)
            assert sum(d.values())==24334 and not rest
        else:
            assert not pool
        for total,row in zip(counts,(a,b,c,d)):
            total.update(row)
        print(core,(x5,s),len(left),len(pool),flush=True)
    for total in counts:
        print(sum(total.values()),sorted(total.items()))
    assert counts[0][0]==3897 and counts[2][0]==2
    print("PASS")


if __name__=="__main__":
    main()

"""Complete phase cover for two distinct orbits of weight one."""

from itertools import combinations, product
from functools import cache

import numpy as np
from sieve import units, weight, check, fixed, power, phase


def lower(f):
    i,j = np.indices((len(f[0]),)*2)
    return f[:,i-j]*(i>=j)


@cache
def table(p,n,m,b,limit):
    return np.array([power(p,n,m,b,e) for e in range(limit)],dtype=np.int64)


def square(p,n,core,triples,limit,last):
    x,y,z = triples.T
    H = np.zeros((len(x),n,n),dtype=np.int64)
    for b in range(last+1):
        q = np.array(fixed(p,n,core,b),dtype=np.int64)
        if not q.any():
            continue
        X,Y,Z = (table(p,n,m,b,limit) for m in (2,3,4))
        mat = lower(Z) @ q
        mat = (lower(Y)[y] @ mat[z,:,None]) % p
        mat = (lower(X)[x] @ mat)[:,:,0] % p
        for j in range(n):
            H[:,:,j] += mat
            mat = (b*mat + np.pad(mat[:,:-1],((0,0),(1,0)))) % p
    return H % p


def first_two(p,H):
    a,b = H[:,:,0],H[:,:,1]
    clash = (a[:,1]!=0)|((a[:,0]==0)&(b[:,0]!=0))
    for j in range(1,H.shape[1]):
        for i in range(j):
            clash |= ((a[:,i]!=0)&(a[:,j]!=0)&((a[:,i]*b[:,j]-a[:,j]*b[:,i])%p!=0))
    # Fraction-free determinant test, multiplying by nonzero pivots only.
    A = H.copy()
    for j in range(H.shape[1]):
        i = np.arange(len(A))
        h = j+np.argmax(A[:,j:,j]!=0,axis=1)
        A[i,j], A[i,h] = A[i,h].copy(), A[i,j].copy()
        if j+1<H.shape[1]:
            A[:,j+1:,j+1:] = (A[:,j,None,j,None]*A[:,j+1:,j+1:]
                              -A[:,j+1:,j,None]*A[:,j,None,j+1:]) % p
    return clash & (np.diagonal(A,axis1=1,axis2=2)!=0).all(axis=1)


def filter_large(p,core,pool,limit,last):
    assert np.all(pool[:,1]+pool[:,2]>=10)
    assert (p,last) in ((11,3),(13,4)) or p==23 and last==5 and np.all(pool[:,2]>=10)
    assert np.all(pool>=0) and np.all(pool<limit)
    counts = [len(pool)]
    for n in (2,4,6):
        if not len(pool):
            break
        pool = pool[~first_two(p,square(p,n,core,pool,limit,last))]
        counts.append(len(pool))
    left = [tuple(map(int,t)) for t in pool if not check(p,10,core,*map(int,t))]
    counts.append(len(left))
    return counts,left


def short(core,p=11):
    assert p in (11,13)
    d0 = sum(len(units(m)) for m in core)
    assert d0>=6
    keep = {(x,w) for x,w in product(range(25),range(10))
            if not check(5,5,core,x,0,w)}
    small = [(x,y,z) for x in range(230 if p==11 else 790)
             for y in range(10) for z in range(10-y)
             if (x if x<5 else 5+(x-5)%20,y+z) in keep]
    left = [t for t in small if not check(p,10,core,*t)]
    return len(small),left


def large(core):
    a,s = phase(core)
    # Check also with just the first four rows and the two-column test.
    phases = np.array([(x,0,20+t-x) for x,t in product(range(5),range(20))])
    H = square(5,4,core,phases,40,1)
    gone = np.logical_or.reduce([first_two(5,H[:,:j,:j]) for j in (2,3,4)])
    assert [(int(x),int((x+z)%20)) for x,y,z in phases[~gone]] == [(a,s)]
    pool = np.array([(x,y+110*(z<10),z)
                     for x in range(a,110,5) for z in range(120)
                     for y in range((s-x-z)%10,110,10)],dtype=np.int64)
    assert len(pool)==29040
    counts,left = filter_large(11,core,pool,220,3)
    return (a,s),counts,left


def main():
    ms = [m for m in range(6,25) if m%5 and weight(m)==1]
    assert ms==[6,7,8,9,12,14,18,24]
    total = np.zeros(6,dtype=np.int64)
    for core in combinations(ms,2):
        small,tail = short(core)
        assert not tail, (core,tail)
        pair,nums,left = large(core)
        print(core,pair,small,nums,left,flush=True)
        total += np.array([small]+nums)
        if core!=(14,24):
            assert not left
            continue
        assert sorted(left)==[(53,20,31),(108,75,31)]
        residues = sorted({tuple(u%22 for u in t) for t in left})
        assert residues==[(9,20,9),(20,9,9)]
        pool = np.array([(x,y,z+506*(z<10)) for a,b,c in residues
                         for x in range(a,506,22) for y in range(b,506,22)
                         for z in range(c,506,22)],dtype=np.int64)
        n23,left23 = filter_large(23,core,pool,516,5)
        print("p=23",n23,left23)
        assert n23==[24334,1058,49,2,0] and not left23
    print("totals",total.tolist())
    assert total[1]==28*29040 and total[-1]==2
    print("PASS")


if __name__=="__main__":
    main()

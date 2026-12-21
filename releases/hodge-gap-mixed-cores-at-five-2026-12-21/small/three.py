"""A finite cover for 56 triples of distinct, weight-one primitive orbits."""

from itertools import combinations, product

import numpy as np

from direct import possible
from scan import filter_large, short
from sieve import check, columns, units, weight


def added(core):
    residues = [(j*pow(m,-1,5)-1)%5 for m in core for j in units(m)]
    assert residues.count(0)==residues.count(4)==3
    assert residues.count(1)==residues.count(3)
    return residues.count(2),residues.count(1)


def survives(X,N,k):
    sample = (6,7,8)
    t,s = added(sample)
    assert (t,s)==(2,2)
    q = 5 if k==5 else 25
    x = (X-t)%q
    w = 4*q+(N-X-s)%(4*q)
    # Preserve the mod-four phase of X+W, including when x differs by q.
    w += (N-x-t-w-s)%(4*q)
    assert (x+t)%q==X and (x+t+w+s)%(4*q)==N and w>=10
    ok = not check(5,k,sample,x,0,w)
    H = list(columns(5,k,sample,x,0,w))
    # Cross-check the column test by explicit enumeration for each unit square.
    seen = [possible(H[:l],5) for l in range(2,k+1)]
    assert ok == (False not in seen)
    return ok


def main():
    low = [(x,n) for x,n in product(range(5),range(20)) if survives(x,n,5)]
    assert low==[(0,10),(3,12)]
    high = [(x,n) for a,b in low for x in range(a,25,5) for n in range(b,100,20)
            if survives(x,n,8)]
    assert high==[(x,n) for x in range(0,25,5) for n in range(10,100,20)]
    print("five effective phases",low,"lifted to",len(high),"pairs",flush=True)
    ms = [m for m in range(6,25) if m%5 and weight(m)==1]
    assert ms==[6,7,8,9,12,14,18,24]
    totals = np.zeros(6,dtype=np.int64)
    for core in combinations(ms,3):
        t,s = added(core)
        a,u = -t%5,(10-t-s)%20
        pool = np.array([(x,y+110*(z<10),z)
                         for x in range(a,110,5) for z in range(120)
                         for y in range((u-x-z)%10,110,10)],dtype=np.int64)
        assert len(pool)==29040
        counts,left = filter_large(11,core,pool,220,3)
        small,tail = short(core)
        assert not tail and not left, (core,tail,left)
        print(core,(a,u),small,counts,flush=True)
        totals += np.array([small]+counts)
    assert totals.tolist()==[13043,1626240,219840,23937,2617,0]
    print("totals",totals.tolist())
    print("PASS")


if __name__=="__main__":
    main()

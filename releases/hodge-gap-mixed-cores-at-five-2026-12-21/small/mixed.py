"""Remaining mixed cores of total deletion weight three."""

from itertools import product
from math import gcd

import numpy as np

from scan import filter_large, short
from sieve import units, weight, check
from three import added


def q2(core):
    return sum(j*pow(m,-1,5) for m in core for j in range(1,(m-1)//5+1)
               if gcd(j,m)==1)%5


def large(core,p):
    t,s = added(core)
    a,u = (-t)%5,(10-t-s)%20
    if p==11:
        pool = np.array([(x,y+110*(z<10),z) for x in range(a,110,5)
                         for z in range(120) for y in range((u-x-z)%10,110,10)],
                        dtype=np.int64)
        counts,left = filter_large(11,core,pool,220,3)
        assert counts[0]==29040
    else:
        assert p==13
        counts,left = np.zeros(5,dtype=np.int64),[]
        for base in range(0,156,6):
            pool = np.array([(x,y+156*(z<10),z) for x in range(base,base+6)
                             for z in range(166) for y in range((u-x-z)%4,156,4)],
                            dtype=np.int64)
            nums,tail = filter_large(13,core,pool,312,4)
            counts[:len(nums)] += nums
            left.extend(tail)
        counts = counts.tolist()
        assert counts[0]==156*166*39
    return a,u,counts,left


def main():
    one = [m for m in range(6,125) if m%5 and weight(m)==1]
    two = [m for m in range(6,125) if m%5 and weight(m)==2]
    assert one==[6,7,8,9,12,14,18,24] and two==[11,13,16,22,42]
    cores = [(m,m,n) for m,n in product(one,repeat=2) if m!=n]+list(product(one,two))
    special = [c for c in cores if q2(c) and added(c)[1]==0]
    assert special==[(12,12,6)]
    for c in special:
        assert all(check(5,5,c,x,0,0) or check(11,10,c,x,0,0) for x in range(230))
        print("zero W",c,"230 trials passed",flush=True)
    kept = [c for c in cores if not q2(c)]
    assert len(cores)==96 and len(kept)==26
    assert [c for c in kept if any(m%11==0 for m in c)]==[(7,22),(8,11),(12,22),(18,11)]
    assert [c for c in cores if q2(c) and sum(len(units(m)) for m in c)<9]==[(6,6,8)]
    assert check(5,2,(6,6,8),0,0,0)==2
    print("q2=0",kept,flush=True)
    for c in sorted(kept,key=lambda c:any(m%11==0 for m in c)):
        p = 13 if any(m%11==0 for m in c) else 11
        small,tail = short(c,p)
        a,u,counts,left = large(c,p)
        print(c,p,(a,u),small,tail,counts,left,flush=True)
        assert not tail and not left and counts[-1]==0, c


if __name__=="__main__":
    main()

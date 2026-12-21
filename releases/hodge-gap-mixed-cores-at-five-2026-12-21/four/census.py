"""Finite census of mixed cores at weights four and five."""

from functools import cache
from math import gcd
from pathlib import Path
import sys

if not Path(__file__).with_name("sieve.py").exists():
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"small"))
from sieve import units, check


@cache
def deleted(m):
    out = []
    for j in range(1,(m-1)//5+1):
        if gcd(j,m)==1:
            out.append(j*pow(m,-1,25)%25)
            if len(out)==5:
                break
    return tuple(out)


def inventory():
    return [(m,len(deleted(m))) for m in range(6,3125) if m%5 and len(deleted(m))<5]


def mixed(a):
    M = inventory()
    def gen(t,core,k):
        if not t:
            if core[0]!=core[-1]:
                yield core
            return
        for i in range(k,len(M)):
            m,b = M[i]
            if b<=t:
                yield from gen(t-b,core+(m,),i)
    yield from gen(a,(),0)


def data(core):
    u = [(j*pow(m,-1,5))%5 for m in core for j in units(m)]
    roots = [v for m in core for v in deleted(m)]
    a = len(roots)
    assert u.count(0)==u.count(1)==a and u.count(2)==u.count(4)
    Q = [1]
    for v in roots:
        Q = [(x*v+y)%25 for x,y in zip(Q+[0],[0]+Q)]
    sup = [i for i in range(2,a) if Q[i]%5]
    h = -1 if 2 in sup or len(set(i%2 for i in sup))>1 else max(sup,default=0)
    return u.count(3),u.count(4),h,Q


if __name__=="__main__":
    print(inventory())

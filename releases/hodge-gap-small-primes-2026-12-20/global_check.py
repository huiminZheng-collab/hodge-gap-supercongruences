"""Large-prime digit tests for rational geometric gaps. Standard library."""
from functools import lru_cache
from math import gcd
from collections import Counter
import sys

def need(ok,*details):
    if not ok:raise ArithmeticError(details)
def inventory(n):
    t=list(range(2*n*n+1))
    for i in range(2,len(t)):
        if t[i]==i:
            for j in range(i,len(t),i):t[j]-=t[j]//i
    return [(i,t[i]) for i in range(2,len(t)) if t[i]<=n]
def cases(d,orb,start=0):
    if not d:
        yield ()
    for i in range(start,len(orb)):
        m,r=orb[i]
        if r<=d:
            for s in cases(d-r,orb,i):
                yield (m,)+s
def primes(lo):
    p=max(5,lo)
    while True:
        if all(p%a for a in range(2,int(p**0.5)+1)):yield p
        p+=1

def single(m,p):
    # Coefficients of D_m(X+b) through X^2 in F_p, for each b.
    vs=[(a*pow(m,-1,p)-1)%p for a in range(1,m) if gcd(a,m)==1]
    result=[]
    for b in range(p):
        x,y,z=1,0,0
        for v in vs:
            for j in range(1,v+1):
                u=pow(j,-1,p)
                a=(b+j)*u%p
                x,y,z=x*a%p,(y*a+x*u)%p,(z*a+y*u)%p
        result.append((x,y,z))
    return tuple(result)
single=lru_cache(None)(single)
def mult(v,t,p):
    return tuple(((x*a)%p,(x*b+y*a)%p,(x*c+y*b+z*a)%p)
                 for (x,y,z),(a,b,c) in zip(v,t))

@lru_cache(6500)
def jets(D,p):
    if not D:return ((1,0,0),)*p
    return mult(jets(D[:-1],p),single(D[-1],p),p)

def detect(D,d):
    half=D[-1]==2 and d%2==0
    target=(2 if d==3 else 3 if d==4 else 5 if d==6 and half else 2 if half else 1)
    if target>2 or d==3:return 0
    for p in primes(d):
        if p>131:return -1
        if any(m%p==0 for m in D):continue
        a=jets(D,p)
        if sum(t[0] for t in a)%p and sum(t[target] for t in a)%p:
            return p
    raise ValueError()

def run(n):
    orb=inventory(n)
    counts=Counter()
    for d in range(3,n+1):
        record=Counter()
        for D in cases(d,orb):
            p=detect(D,d)
            if p<0:print('unresolved',d,D,flush=True)
            record[p]+=1
        print('d',d,'cases',sum(record.values()),'auxiliary',sorted(record.items()),flush=True)
        counts.update(record)
    print('total',sum(counts.values()),'unresolved',counts[-1],'rank-two by geometry',counts[0],flush=True)
if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 30)

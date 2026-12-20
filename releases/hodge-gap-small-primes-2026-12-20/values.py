"""An independent check by exact short blocks at integer arguments.
No import of the translation program or of its enumeration.
"""
from math import gcd, prod
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter

def need(x,*a):
    if not x:raise ArithmeticError(a)

@lru_cache(None)
def orbit(m):
    return tuple(Q(a,m) for a in range(1,m) if gcd(a,m)==1)

@lru_cache(None)
def short(m,p):
    # b -> A_b, A_{p+b}/A_1 for one complete orbit, modulo p^2
    t=Q(1)
    vals=[]
    for j in range(2*p):
        x=t if j<p else t/prod(orbit(m))
        vals.append(x.numerator*pow(x.denominator,-1,p*p)%(p*p))
        t*=prod((j+a)/(j+1) for a in orbit(m))
    return tuple(v for b in range(p) for v in (vals[b],vals[p+b]))

def times(r,s,p):
    if not r:return s
    lim=min(len(r),len(s))
    a=tuple(r[i]*s[i]%(p*p) for i in range(lim))
    while lim>2 and not a[lim-1] and not a[lim-2]:lim-=2
    return a[:lim]

@lru_cache(16000)
def combined(D,p):
    if not D:return ()
    return times(combined(D[:-1],p),short(D[-1],p),p)

def test(D,d):
    if D[-1]==2:
        if d%2 or d<=6:return 0
        # Direct second difference of the half-datum digit sum.
        for p in (31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
            x=Q(1); c=[]
            for j in range(3*p):
                c.append(x)
                x*=Q(2*j+1,2*j+2)
            sums=[]
            for q in range(3):
                y=sum((c[p*q+b]/c[q])**d for b in range(p))
                sums.append(y.numerator*pow(y.denominator,-1,p**3)%p**3)
            a,b,h=sums
            need((a-2*b+h)%(p*p)==0)
            if a%p and (a-2*b+h)%p**3:return p
        raise ArithmeticError(D)
    for p in (31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
        if any(m%p==0 for m in D):continue
        v=combined(D,p)
        a=sum(v[::2])
        b=sum(v[1::2])
        need((a-b)%p==0)
        if a%p and (a-b)%(p*p):return p
    raise ArithmeticError(D)

def run(n):
    # Exact-weight buckets, including repetitions of the current orbit.
    table=[[] for i in range(n+1)]
    table[0].append(())
    for m in range(2,2*n*n+1):
        k=len(orbit(m))
        for j in range(k,n+1):
            table[j].extend(u+(m,) for u in table[j-k])
    tot=0
    for d in range(5,n+1):
        r=Counter(test(D,d) for D in table[d])
        tot+=len(table[d])-r[0]
        print('d',d,len(table[d]),'used',sorted(r.items()),flush=True)
    print('independent positive tests',tot)
if __name__=='__main__':run(30)

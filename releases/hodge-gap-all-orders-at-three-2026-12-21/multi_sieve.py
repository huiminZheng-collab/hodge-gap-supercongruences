"""Ternary multiple-deletion test. Python standard library only."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from math import gcd, prod
from functools import lru_cache
from itertools import chain

CAP = 51
MOD = 3**CAP

@lru_cache(None)
def nums(m):
    return tuple(i for i in range(1, m) if gcd(i,m)==1)

def cost(m):
    return sum(1 for i in nums(m) if i % 3 == 0)

def lists(a):
    rows=[[] for _ in range(a+1)]
    rows[0]=[()]
    for m in range(4,32*a*a+1):
        if m%3==0:
            continue
        w=cost(m)
        for i in range(w, a+1):
            rows[i].extend(row+(m,) for row in rows[i-w])
    return rows[a]

@lru_cache(None)
def targets(s,z):
    if s==0:
        return (z,)
    return tuple(chain.from_iterable((3*i, 3*i+1) for i in targets(s-1,z)))

units={}
vals={}
def extend(m,n):
    if m not in units:
        units[m]=[1]
        vals[m]=[0]
    u,v=units[m],vals[m]
    for k in range(len(u),n+1):
        x=prod(m*(k-1)+a for a in nums(m))
        y=(m*k)**len(nums(m))
        b=v[-1]
        while x%3==0:
            b+=1
            x//=3
        while y%3==0:
            b-=1
            y//=3
        u.append(u[-1]*(x%MOD)*pow(y,-1,MOD)%MOD)
        v.append(b)

@lru_cache(None)
def blocks(m,s,z):
    """Units and signed powers of 3 in A_(3^s z+i) / A_z with digits 0,1."""
    ix=targets(s,z)
    extend(m,ix[-1])
    u,v=units[m],vals[m]
    inv=pow(u[z],-1,MOD)
    return tuple((u[i]*inv%MOD,v[i]-v[z]) for i in ix)

def make(row,s,z,mod):
    h=blocks(2,s,z)
    assert not any(b for x,b in h)
    table=[]
    for i,col in enumerate(zip(*(blocks(m,s,z) for m in row))):
        v=sum(b for x,b in col)
        assert v>=0
        c=3**v*prod(x for x,b in col)%mod
        if c:
            table.append((c,h[i][0]%mod))
    return table

def step(row,s,W,k,precision):
    """Compute successive normalized differences and lift the z=1 test."""
    assert W<=CAP
    mod=3**W
    def diff(z):
        prev=make(row,s-1,z,mod)
        cur=make(row,s,z,mod)
        def total(tab,k):
            return sum(c*pow(h,k,mod) for c,h in tab)%mod
        return lambda k: (total(cur,k)*pow(total(a,k),-1,mod)-
                           total(prev,k)*pow(total(b,k),-1,mod))%mod
    a=make(row,s,0,mod)
    b=make(row,s-1,0,mod)
    one=diff(1)
    x=one(k)
    if x%3**(s+precision):
        return None
    for i in range(precision,W-s):
        digit=-(x//3**(s+i)) % 3
        if digit:
            k+=(digit if digit==2 else 4)*3**i
            x=one(k)
        assert x%3**(s+i+1)==0
    if x or any(diff(j)(k) for j in range(2,5)):
        return None
    return k,W-s

def probe(a,until=7):
    pool=[(row,1,0) for row in lists(a)]
    print('a',a,'lists',len(pool),flush=True)
    for s in range(1,until+1):
        R=min(a+s-1, a+2 if a==2 else a+3)
        W=R*s-(R-a)*(R-a+1)//2
        if W>CAP:
            break
        rem=[]
        for row,k,i in pool:
            new=step(row,s,W,k,i)
            if new:
                rem.append((row,*new))
        pool=rem
        print('layer',s,'precision',W,'surviving',len(pool),pool[:5] if len(pool)<12 else '',flush=True)
        if not pool:
            break
    return pool

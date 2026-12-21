"""Prime-field flag test for two distinct one-deletion orbits."""

from functools import cache
from math import comb, gcd


if not __debug__:
    raise RuntimeError("Enable assertions")


@cache
def units(m):
    return tuple(j for j in range(1,m) if gcd(j,m)==1)


def weight(m):
    return sum(5*j<m for j in units(m))


def mul(a,b,p):
    n = len(a)
    return tuple(sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(n))


@cache
def digit(p,n,m,b):
    assert m%p
    q = p
    while q < n:
        q *= p
    e = -len(units(m))*pow(2,-1,q)%q
    a = [(-1)**(i//(p-1))*comb(e,i//(p-1))%p if i%(p-1)==0 else 0
         for i in range(n)]
    for j in units(m):
        for i in range(1,(j*pow(m,-1,p)-1)%p+1):
            t = pow(i,-1,p)
            a = [((i+b)*v+u)*t%p for u,v in zip([0]+a,a)]
    return tuple(a)


@cache
def power(p,n,m,b,e):
    if not e:
        return (1,)+(0,)*(n-1)
    if e==1:
        return digit(p,n,m,b)
    f = power(p,n,m,b,e//2)
    a = mul(f,f,p)
    return mul(a,digit(p,n,m,b),p) if e%2 else a


@cache
def fixed(p,n,core,b):
    a = (1,)+(0,)*(n-1)
    for m in core:
        a = mul(a,digit(p,n,m,b),p)
    return a


def columns(p,n,core,x,y,z):
    arr = {}
    for b in range(p):
        a = fixed(p,n,core,b)
        for m,e in ((4,z),(3,y),(2,x)):
            if not any(a):
                break
            if e:
                a = mul(a,power(p,n,m,b,e),p)
        if any(a):
            arr[b] = a
    for j in range(n):
        yield [sum(row)%p for row in zip(*arr.values())]
        for b,a in arr.items():
            arr[b] = tuple((b*v+u)%p for u,v in zip((0,)+a,a))


def check(p,n,core,x,y,z):
    n = min(n,(x+2*y+2*z+sum(len(units(m)) for m in core)-1)//2)
    assert n>=2
    pivots = {}
    k = 0
    for c in columns(p,n,core,x,y,z):
        for i,v in pivots.items():
            t = c[i]
            if t:
                c = [(u-t*w)%p for u,w in zip(c,v)]
        if not any(c):
            break
        i = next(i for i,t in enumerate(c) if t)
        assert i not in pivots
        s = pow(c[i],-1,p)
        pivots[i] = [(s*t)%p for t in c]
        if max(pivots) < len(pivots):
            k = len(pivots)
    if k<2:
        return 0
    comp = list(range(k))
    for j,c in enumerate(list(pivots.values())[:k]):
        for i,t in enumerate(c[:k]):
            if t and comp[i]!=comp[j]:
                comp = [comp[j] if u==comp[i] else u for u in comp]
    return k if comp[0]==comp[1] else 0


def phase(core):
    """Forced (x mod 5, x+y+z mod 20) for a two-deletion core and w>=10."""
    r = [(j*pow(m,-1,5)-1)%5 for m in core for j in units(m)]
    assert r.count(0)==r.count(4)==2 and r.count(1)==r.count(3)
    t,s = r.count(2),r.count(1)
    return (-t)%5, (10-t-s)%20

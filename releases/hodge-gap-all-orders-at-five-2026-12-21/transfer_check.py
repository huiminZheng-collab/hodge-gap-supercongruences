"""Independent transfer on ordinary power series from exact rational digit weights."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import lru_cache
from math import comb, gcd, prod, factorial
from fractions import Fraction

def vp(n,p):
    assert n
    v=0
    while n%p==0:
        v+=1
        n//=p
    return v

def add(f,g,m):
    return tuple((x+y)%m for x,y in zip(f,g))

def mul(f,g,m):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%m for i in range(len(f)))

def power(f,e,m):
    r=(1,)+(0,)*(len(f)-1)
    while e:
        if e%2:
            r=mul(r,f,m)
        f=mul(f,f,m)
        e//=2
    return r

@lru_cache(None)
def digits(p,D,b):
    """Orbit denominator b. Recover weights of x=0,...,p-1 by finite differences."""
    m=p**D
    M=p**(D+vp(factorial(D-1),p))
    nums=[i for i in range(1,b) if gcd(i,b)==1]
    A=[Fraction(1)]
    for n in range(p*D-1):
        A.append(A[-1]*Fraction(prod(b*n+i for i in nums),(b*(n+1))**len(nums)))
    out=[]
    for x in range(p):
        vals=[]
        for n in range(D):
            v=A[p*n+x]/A[n]
            vals.append(v.numerator*pow(v.denominator,-1,M)%M)
        f=[0]*D
        falling=[1]
        for j in range(D):
            q,u=factorial(j),vals[0]
            pv=p**vp(q,p)
            assert u%(p**j*pv)==0
            coeff=(u//pv)*pow(q//pv,-1,m)%m
            for i,y in enumerate(falling):
                f[i]=(f[i]+coeff*y)%m
            vals=[(v-u)%M for u,v in zip(vals,vals[1:])]
            falling=[(y-j*x)%m for x,y in zip(falling+[0],[0]+falling)]
        assert all(y%p**j==0 for j,y in enumerate(f))
        out.append(tuple(f))
    return tuple(out)

def weights(p,D,row):
    m=p**D
    W=[(1,)+(0,)*(D-1)]*p
    for b,k in row:
        W=[mul(w,power(d,k,m),m) for w,d in zip(W,digits(p,D,b))]
    return W

@lru_cache(None)
def shift(p,D,x):
    return tuple(tuple((j,comb(j,i)*x**(j-i)*p**i) for j in range(i,D))
                 for i in range(D))

def iterate(p,D,W,last):
    m=p**D
    f=(1,)+(0,)*(D-1)
    seq=[]
    for _ in range(last):
        g=(0,)*D
        for x,w in enumerate(W):
            h=tuple(sum(f[j]*c for j,c in row)%m for row in shift(p,D,x))
            g=add(g,mul(w,h,m),m)
        scale=pow(g[0],-1,m)
        g=tuple(y*scale%m for y in g)
        seq.append(tuple((y-x)%m for x,y in zip(f,g)))
        f=g
    return seq

def value(f,z):
    return sum(x*z**i for i,x in enumerate(f))

"""Exact hypergeometric traces with Morita interpolation. Python standard library."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")

from functools import lru_cache
from math import gcd
from fractions import Fraction

@lru_cache(64)
def differences(p,n):
    # Truncate Morita at precision p^n via Newton expansions of Gamma_p(pz)
    m=p**n
    L=2*n
    G=[1]
    for i in range(L-1):
        b=-G[-1]
        for a in range(1,p):
            b=b*(p*i+a)%m
        G.append(b)
    c=[]
    fact=1
    for j in range(L):
        diff=G[0]
        G=[(b-a)%m for a,b in zip(G,G[1:])]
        if j: fact*=j
        assert diff%(p**((j+1)//2))==0
        if diff:
            # v_p(j!)<= floor(j/2)
            f,s=fact,1
            while f%p==0: f//=p; s*=p
            assert diff%s==0
            z=diff//s*pow(f,-1,m)%m
        else:
            z=0
        c.append(z)
    return tuple(c)

@lru_cache(1000000)
def gamma(p,n,r):
    m=p**n
    a=r%p
    z=(r-a)//p
    # For z modulo p^(n-1), use any lift. Horner in falling factorial basis.
    val=0
    c=differences(p,n)
    for j in range(len(c)-1,-1,-1):
        val=(c[j]+(z-j)*val)%m
    if a:
        if a%2: val=-val
        for i in range(1,a): val=val*(p*z+i)%m
    return val%m

@lru_cache(256)
def alpha(A):
    return tuple(sorted(Fraction(j,d) for d in A for j in range(1,d) if gcd(j,d)==1))

def trace(p,f,A,tau):
    al=alpha(A); d=len(al); q=p**f; N=q-1
    # integer reconstruction inside the Weil bound d*q^((d-1)/2)
    n=1
    while p**(2*n)<=4*d*d*q**(d-1):n+=1
    m=p**n
    invN=pow(N,-1,m)
    # a-x<0 iff x*den>N*num
    pars=[(a.numerator*N,a.denominator,a.numerator*pow(a.denominator,-1,m)%m) for a in al]
    c=1
    for _,_,r in pars:c=c*gamma(p,n,r)%m
    c=pow(c,-1,m)
    # Contribution of one rotation m/(q-1) -> p^j*m/(q-1).
    tab=[1]
    for x in range(1,N):
        h=sum(x*v>u for u,v,_ in pars)
        if h>=n:
            tab.append(0)
            continue
        y=x*invN%m
        b=(-1)**(d-h)*p**h*c*pow(gamma(p,n,(1-y)%m),-d,m)%m
        for u,v,r in pars:
            b=b*gamma(p,n,(r-y+(x*v>u))%m)%m
        tab.append(b)
    s=1
    for x in range(1,N):
        y=x; b=tau**(x%2)
        for _ in range(f):
            b=b*tab[y]%m
            if not b:break
            y=p*y%N
        s+=b
    s=-s*invN%m
    if 2*s>m:s-=m
    assert s*s<=d*d*q**(d-1),(s,p,f,A,tau)
    return s
if __name__=='__main__':
    for A,t in [((3,3,4),-1),((2,2,2,2,3),1),((2,2,2,2,2),1),((2,2,2,2,2),-1)]:
        for p in [5,7,13]:
            print(p,A,t,[trace(p,f,A,t) for f in (1,2,3)])
    print([trace(23,1,(2,i),-1) for i in [3,4,6]])

"""Exact checks of the small-progressions and logarithmic tests at 7."""
if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from fractions import Fraction
from functools import cache
from itertools import permutations
from math import comb, factorial, gcd, prod


def vp(x):
    assert x
    h=0
    while x%7==0:
        x//=7
        h+=1
    return h


@cache
def orbit(m,a):
    # Integer values suffice. One full digit at n uses indices 7n through 7n+3.
    if a==0:return Fraction(1)
    r=[j for j in range(1,m) if gcd(j,m)==1]
    return orbit(m,a-1)*Fraction(prod(m*(a-1)+i for i in r),(m*a)**len(r))


@cache
def basis(n):
    L=[]
    for i in range(n):
        f=[(-1)**(n-1-i)*comb(n-1,i)]
        for j in range(n):
            if i!=j:
                f=[x-j*y for x,y in zip([0]+f,f+[0])]
        L.append(f)
    return L


@cache
def digit(m,b,n):
    f=factorial(n-1)
    div=7**vp(f)
    M=7**n
    powers=[]
    for i in range(n):
        a=orbit(m,7*i+b)/orbit(m,i)
        powers.append(a.numerator*pow(a.denominator,-1,M*div)%(M*div))
    out=[]
    for j in range(n):
        x=sum(w[j]*v for w,v in zip(basis(n),powers))
        assert x%(div*7**j)==0
        out.append(x//div*pow(f//div,-1,M)%M)
    return tuple(out)


def mul(f,g,M):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%M for i in range(len(f)))


@cache
def power(f,k,M):
    if k==0:return (1,)+(0,)*(len(f)-1)
    if k==1:return f
    t=power(f,k//2,M)
    u=mul(t,t,M)
    return mul(u,f,M) if k%2 else u


def delta(k,other,n,s):
    M=7**n
    f=(1,)+(0,)*(n-1)
    W=[]
    for b in range(4):
        u=f
        for m,t in enumerate((k,)+other,2):
            if t:
                u=mul(u,power(digit(m,b,n),t,M),M)
        W.append(u)
    for _ in range(s):
        g=[0]*n
        for b,w in enumerate(W):
            h=tuple(7**i*sum(comb(j,i)*f[j]*b**(j-i) for j in range(i,n))%M for i in range(n))
            g=[(x+y)%M for x,y in zip(g,mul(h,w,M))]
        c=pow(g[0],-1,M)
        prev,f=f,tuple(x*c%M for x in g)
    return [(x-y)%M for x,y in zip(f,prev)]


def splits(x,y):
    for s in range(min(x,y)+1):
        for t in range(x-s+1):
            yield (y-s,x-s-t,s,t)


def layer(k,other,m,R,S):
    q=min(R,m+S)
    D=q*S-(q-m)*(q-m-1)//2
    n=(D-1)//2
    tab=[delta(k+42*t,other,D,S) for t in range(n+1)]
    polys=[]
    for values in zip(*tab):
        a=[]
        z=list(values)
        for j in range(n+1):
            a.append(z[0]%7**D)
            z=[y-x for x,y in zip(z,z[1:])]
        if any(a):polys.append(a)
    def rec(l,v):
        active=False
        for a in polys:
            z=[sum(c*comb(l+t*v,j) for j,c in enumerate(a))%7**D for t in range(n+1)]
            if not any(z):continue
            active=True
            h=min(vp(x) for x in z if x)
            if all((x-z[0])%7**(h+1)==0 for x in z):return []
        if not active:return [(l,v)]
        assert v<7**(D+vp(factorial(n)))
        return [result for q in range(7) for result in rec(l+q*v,v*7)]
    return rec(0,1)


def logs(m,b):
    # Unscaled variable, precision 7^3 before dividing the two dependent columns by 7.
    a=digit(m,b,8)
    mod=7**3
    u=(0,)+tuple(x//7**j*pow(a[0],-1,mod)%mod for j,x in enumerate(a[1:6],1))
    g=(1,0,0,0,0,0)
    L=(0,)*6
    for j in range(1,6):
        g=mul(g,u,mod)
        L=tuple((x+(-1)**(j-1)*pow(j,-1,mod)*y)%mod for x,y in zip(L,g))
    return L[1:]


def matrix(b):
    a,c,d,e,f=[logs(m,b) for m in range(2,7)]
    out=[]
    for x,y,z,u,v in zip(a,c,d,e,f):
        assert (u-y-z)%7==(v-z)%7==0
        out.append([x%49,y%49,z%49,(u-y-z)//7%49,(v-z)//7%49])
    return out


def determinant(A):
    n=len(A)
    return sum((-1)**sum(i>j for t,i in enumerate(s) for j in s[t+1:])*
               prod(A[i][v] for i,v in enumerate(s)) for s in permutations(range(n)))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def check_logs():
    A,B=matrix(0),matrix(1)
    print('Log matrices mod 49',A,B)
    assert [logs(m,2)[j]%7 for j in (1,2) for m in (2,3)]==[2,1,2,4]
    ds=[]
    for c in range(1,6):
        J=[[x+c*y for x,y in zip(a,b)] for a,b in zip(A,B)]
        ds.append(determinant(J)%49)
        if c==1:
            v=(1,-1,1,0,0)
            h=(1,2,1,6,4)
            assert all(dot(h,w)%7==0 for w in zip(*J))
            assert all(dot(w,v)%7==0 for w in J)
            assert determinant([w[1:] for w in J[:4]])%7
            assert dot(h,[dot(w,v) for w in J])%49==21
            a=(0,)+tuple(dot(w,v)%7 for w in A)
            assert a==(0,2,0,2,0,6) and dot(h,mul(a,a,7)[1:])%7==0
    print('Determinants mod 49',ds)
    assert ds==[42,8,39,17,15]

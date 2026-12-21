"""True digit matrix via unit parts of rising factorials and interpolation."""
if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from functools import cache
from math import factorial,prod
from audit_middle import orbit, det


def valuation(x):
    return 100 if not x else (0 if x%7 else 1+valuation(x//7))


def unit(x):
    return x//7**valuation(x)


N=14
M=7**N
L=M*7**valuation(factorial(N-1))


@cache
def table(m):
    a=[(1,0)]
    for n in range(7*N):
        x=prod(m*n+i for i in orbit(m))
        y=(m*(n+1))**len(orbit(m))
        h,v=a[-1]
        a.append((h*unit(x)*pow(unit(y),-1,L)%L,v+valuation(x)-valuation(y)))
    return a


@cache
def ratio(m,n,b):
    h,v=table(m)[n]
    w,r=table(m)[7*n+b]
    assert r>=v
    return w*pow(h,-1,L)*7**(r-v)%L


def interp(y):
    f=[0]*N
    basis=[1]
    for j in range(N):
        fac=factorial(j)
        p=7**valuation(fac)
        assert y[0]%p==0
        scale=y[0]//p*pow(fac//p,-1,M)%M
        for i,b in enumerate(basis):
            f[i]=(f[i]+scale*b)%M
        basis=[x-j*z for x,z in zip([0]+basis,basis+[0])]
        y=[(z-x)%L for x,z in zip(y,y[1:])]
    assert all(v%7**i==0 for i,v in enumerate(f))
    return f


def true_matrix(a,x):
    inputs=list(zip(range(2,7),x))+([(9,1),(15,2),(30,1)] if a==6 else [(18,1),(20,2)])
    r=[[prod(pow(ratio(m,n,b),k,L) for m,k in inputs)%L
        for b in range(7)] for n in range(N)]
    W=[interp([sum(q*(7*n+b)**j for b,q in enumerate(row))%L
               for n,row in enumerate(r)]) for j in range(N)]
    return W,[[w[i]//7**i for w in W] for i in range(N)]


def mid():
    for b in range(7):
        for c in range(7):
            y2=94
            y3=(339-49*b)%343
            y4=(148-49*(b+c))%343
            y5=1+49*b
            y6=44+49*c
            x0=(y2,y3,y4,y5,y6)
            # Enforce product phase by direct primitive units, not the residue formula.
            def phase(x):
                seq=list(zip(range(2,7),x))+[(18,1),(20,2)]
                return prod(pow(i*pow(m,-1,7),k,7)
                            for m,k in seq for i in orbit(m) if i%7)%7
            x=next((y2,y3,y4+343*j,y5,y6) for j in range(6)
                   if phase((y2,y3,y4+343*j,y5,y6))==6)
            W,D=true_matrix(3,x)
            g=[0]+[q//343 for q in W[0][1:]]
            assert (g[2]%2401,g[3]%49,g[4]%49)==(294,48,21)
            assert D[2][3]%2401==1813 and D[2][4]%343==245
            dot=lambda w,v:sum(z*q for z,q in zip(w,v))%M
            lam=[1]+[0]*(N-1)
            for _ in range(N):
                y=[dot(lam,w) for w in W]
                lam=[q*pow(y[0],-1,M)%M for q in y]
            gamma=dot(lam,W[0])
            assert all((dot(w,lam)-gamma*q)%M==0 for w,q in zip(W,lam))
            assert dot(g,lam)%343==0
            seven_b2=(dot(D[2],g)-D[2][0]*dot(g,lam))%2401
            assert seven_b2==1225
    print('middle: all 49 splits agree on g2,g3,g4,D23,D24 and 7b2=1225 mod 2401')


def many():
    for x in ((48,27,26,0,5),(342,27,26,0,5),(48,321,26,0,5),(48,27,320,0,5)):
        W,D=true_matrix(6,x)
        def minor(s):
            return det([[D[i][j]%49 for j in s] for i in s])%49
        v=[minor(list(range(7))),minor(list(range(8))),minor(list(range(7))+[8])]
        assert v==[7,28,35]
        print('six deletions',x,'minors',v,'order of degree 8',28+valuation((v[1]+7*v[2])%49))


if __name__=='__main__':
    mid()
    many()

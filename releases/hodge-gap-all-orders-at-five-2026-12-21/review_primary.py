"""Extra check of primary cells, using the normalized series for G-1."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from math import gcd,prod
from functools import lru_cache
from itertools import product

@lru_cache(None)
def orbit(m):
    return tuple(j * pow(m,-1,625)%625 for j in range(1,m) if gcd(m,j)==1)

def cost(m):
    return sum(z%5==0 for z in orbit(m))

denoms = [m for m in range(6,257) if m%5 and cost(m)<=4]

def multisets(a, start=0):
    if a == 0:
        yield ()
    for j in range(start,len(denoms)):
        m = denoms[j]
        if cost(m) <= a:
            for row in multisets(a-cost(m),j):
                yield (m,)+row

def mobius(m):
    ans = 1
    for j in range(2,m+1):
        if m%j==0:
            ans *= -1
            m //= j
            if m%j==0:
                return 0
    return ans

@lru_cache(None)
def add(m):
    c = l = 0
    for d in range(1,m+1):
        if m%d:continue
        z=(d**4-1)//5
        c += mobius(m//d)*d*(z-5*z*z*pow(2,-1,125)+25*z**3*pow(3,-1,125))
        l += mobius(m//d)*(d**3-d)
    return c%125,l%125

def mul(x,y):
    return tuple(sum(x[j]*y[i-j] for j in range(i+1))%125 for i in range(5))
one=(1,0,0,0,0)
den=(1,-1,1,-1,1)

def g1(row):
    a=one
    for m in row:
        for z in orbit(m):
            if z%5 not in (0,1):
                a=mul(mul(a,(z,1,0,0,0)),den)
            if z%5==0:
                a=mul(a,(1-z*z,2*z*z,-3*z*z,4*z*z,-5*z*z))
    return a

F={}
for m in (2,3,4):
    F[m,0]=one
    for j in range(1,125):
        F[m,j]=mul(F[m,j-1],g1((m,)))

def verify(row,a):
    par=[z for m in row for z in orbit(m)]
    k=sum(z%5==3 for z in par)
    t=sum(z%5==4 for z in par)
    Z=one
    for z in par:
        if z%5==0:
            Z=mul(Z,(z//5,1,0,0,0))
    if (Z[2]+(-5*a+25*Z[a-1])*Z[1]+25*a*(a+1)//2*Z[0])%5**(a-1):
        return None
    g=g1(row)
    c=sum(add(m)[0] for m in row)
    l=sum(add(m)[1] for m in row)
    base,final=set(),set()
    for u in range((-k)%5,25,5):
        for v in range(25):
            for w in range((-t-v)%5,25,5):
                T=t+v+w
                K=k+u
                free=(u,v,w)
                C=c+sum(add(m)[0]*n for n,m in zip(free,(2,3,4)))
                L=l+sum(add(m)[1]*n for n,m in zip(free,(2,3,4)))
                if C%25 or (a==4 and L%5):
                    continue
                G=mul(mul(mul(g,F[2,u]),F[3,v]),F[4,w])
                if G[1]%25 or G[2]%25:
                    continue
                phase = pow(3,25*((2-T-K)%4),125)
                assert T%25==K%25==0 and G[0]*phase%25==24 and G[3]%25==G[4]%25==0
                base.add((u,v%5,(v+w)%25))
                for i,j,q in product(range(5),repeat=3):
                    U,V,W=u+25*i,v+25*j,w+25*q
                    CC=c+sum(add(m)[0]*n for n,m in zip((U,V,W),(2,3,4)))
                    if (CC+(25*Z[1] if a==3 else 0))%125:
                        continue
                    H=mul(mul(mul(g,F[2,U]),F[3,V]),F[4,W])
                    if any(H[1:4]):
                        continue
                    phase=pow(3,25*((2-k-t-U-V-W)%4),125)
                    final.add((row,U,V%25,(V+W)%125,(1+H[0]*phase)%125))
    return len(base),final

for a in (3,4):
    total=early=0
    result=set()
    for row in multisets(a):
        total += 1
        s=verify(row,a)
        if s:
            early += 1
            assert s[0]==1
            result.update(s[1])
    print(a,total,early,result)
    if a==3:
        assert (total,early,result)==(170,8,{((9,14,18),98,7,20,50)})
    if a==4:
        assert (total,early,result)==(613,5,set())

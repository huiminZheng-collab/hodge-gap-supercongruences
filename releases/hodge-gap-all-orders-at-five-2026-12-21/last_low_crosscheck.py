"""Direct prefix checks at the representative and nearby allowed phase changes."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from math import gcd, comb, prod, factorial
from itertools import combinations, permutations
from fractions import Fraction as F
from functools import cache


def vp(n):
    if not n:return 999
    e=0
    while n%5==0:
        n//=5
        e+=1
    return e


D=14
M=5**D


@cache
def raw(m):
    terms=[i for i in range(1,m) if gcd(m,i)==1]
    a=[F(1)]
    for j in range(5*D):
        a.append(a[-1]*F(prod(m*j+i for i in terms),(m*(j+1))**len(terms)))
    return a


def full(x):
    row=[(2,x[0]),(3,x[1]),(4,x[2]),(9,1),(14,1),(18,1)]
    L=M*5**vp(factorial(D-1))
    table=[]
    for n in range(D):
        v=[]
        for b in range(5):
            y=1
            for m,k in row:
                f=raw(m)[5*n+b]/raw(m)[n]
                y=y*pow(f.numerator*pow(f.denominator,-1,L),k,L)%L
            v.append(y)
        table.append(v)
    matrix=[]
    for i in range(D):
        d=[sum(v[b]*(5*n+b)**i for b in range(5))%L for n,v in enumerate(table)]
        basis=[1]
        z=[0]*D
        for j in range(D):
            pp=5**vp(factorial(j))
            assert d[0]%pp==0
            scale=d[0]//pp*pow(factorial(j)//pp,-1,M)%M
            for h,v in enumerate(basis):
                z[h]=(z[h]+scale*v)%M
            d=[(y-x)%L for x,y in zip(d,d[1:])]
            basis=[(u-j*v)%M for u,v in zip([0]+basis,basis+[0])]
        assert all(y%5**j==0 for j,y in enumerate(z))
        matrix.append([y//5**j for j,y in enumerate(z)])
    return list(zip(*matrix))


def minor(A,idx):
    return sum((-1)**sum(a>b for a,b in combinations(y,2))*prod(A[i][j] for i,j in zip(idx,y))
               for y in permutations(idx))


def check(x):
    A=full(x)
    pi=[1]
    for m in (9,14,18):
        nu=5*pow(m,-1,M)%M
        pi=[(v*nu+u)%M for v,u in zip(pi+[0],[0]+pi)]
    z=[sum(y*c for y,c in zip(r,pi)) for r in A]
    assert z[3]%125==50 and z[4]%125==0 and z[5]%25==0
    assert A[4][4]%25==0 and A[4][5]%5==3 and A[5][4]%5==0
    assert A[3][0]%5==4 and A[4][0]%5==3 and A[5][0]%5==4
    assert A[2][0]%625==500
    sets=[(0,1,2,3),(0,1,2,4),(0,1,2,5),(0,1,3,4)]
    terms=[(5**(sum(idx)-6)*minor(A,idx))%125 for idx in sets]
    assert terms==[50,0,0,0]
    g=[0]*D
    g[3],g[4],g[5]=[A[j][0]*5**(j-3) for j in (3,4,5)]
    g[1],g[2]=[g[3]*pi[i] for i in (1,2)]
    b=[0]*D
    b[3],b[4]=[sum(v*y for v,y in zip(g,A[i]))*5**(i-3) for i in (3,4)]
    assert b[3]%25==10 and b[4]%625==250
    b[1],b[2]=[b[3]*pi[i] for i in (1,2)]
    h=sum(v*y for v,y in zip(b,A[3]))%625
    assert h==250
    print('free',x,'initial and shifted minors',terms,'conditional third coefficient',h)


for x in ((223,7,13),(98,132,13),(98,32,113),(98,57,88),(98,82,63),(98,107,38)):
    check(x)

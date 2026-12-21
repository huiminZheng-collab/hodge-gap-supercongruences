"""Exact rational samples at the original digits and exhaustive cut test."""
from math import comb,gcd,factorial
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache

if not __debug__:raise RuntimeError("enable assertions")


def mod(x,M):
    return x.numerator*pow(x.denominator,-1,M)%M


@lru_cache(None)
def A(m,n):
    out=Q(1)
    for a in range(1,m):
        if gcd(a,m)==1:
            for i in range(n):
                out*=Q(a+m*i,m*(i+1))
    return out


def digit(m,b,n):
    return A(m,5*n+b)/A(m,n)


def interpolate(f):
    # Seven samples modulo 5^7 recover the coefficients modulo 5^6.
    M=5**6
    diff=[mod(f(i),5*M) for i in range(7)]
    falling=[1]
    result=[0]*7
    for j in range(7):
        z=mod(Q(diff[0],factorial(j)),M)
        for i,x in enumerate(falling):
            result[i]=(result[i]+z*x)%M
        diff=[b-a for a,b in zip(diff,diff[1:])]
        falling=[y-j*x for x,y in zip(falling+[0],[0]+falling)]
    assert all(x%5**i==0 for i,x in enumerate(result))
    return result


def log4(coeff):
    M=5**6
    assert coeff[0]==1
    # f'=f (log f)'.
    a=[0]
    for i in range(1,5):
        u=coeff[i]-pow(i,-1,M)*sum(j*a[j]*coeff[i-j] for j in range(1,i))
        a.append(u%M)
    return a


def logs():
    table={}
    for b in (0,1):
        d={m:log4(interpolate(lambda n:digit(m,b,n)/digit(m,b,0))) for m in (2,3,4)}
        for k in range(1,5):
            x=d[2][k];w=d[4][k];y=d[3][k]-w
            p=5**k
            assert x%p==w%p==y%(5*p)==0
            table[b,k]=(x//p%5,w//p%5,y//(5*p)%5)
    return table


def mul(x,y,k):
    return [sum(a*y[i-t] for t,a in enumerate(x) if t<=i and i-t<len(y))%5 for i in range(k)]


def shift(b,j):
    return [comb(j,t)*b**(j-t)%5 for t in range(j+1)]


def column(A,x):
    n=len(A)
    B=[[t%5 for t in row]+[s%5] for row,s in zip(A,x)]
    for i in range(n):
        j=next(t for t in range(i,n) if B[t][i])
        B[i],B[j]=B[j],B[i]
        B[i]=[t*pow(B[i][i],-1,5)%5 for t in B[i]]
        for j in range(n):
            if j!=i:
                B[j]=[(x-B[j][i]*y)%5 for x,y in zip(B[j],B[i])]
    return [u[-1] for u in B]


def main():
    L=logs()
    d=[]
    assert L[1,2][0]==L[1,2][1]
    for k in (1,2,3):
        a,b,_=L[0,k]
        d.append((b-a+(-1)**(k-1)*4**k*pow(k,-1,5))%5)
    assert d==[2,2,1]
    print("tail log",d)
    assert L[0,2][0]==L[0,2][1]
    for w in range(1,5):
        k=5 if w==2 else 4
        G=[]
        for b in range(2):
            v=interpolate(lambda j:digit(4,b,j)/digit(2,b,j))
            c=[x//5**i%5 for i,x in enumerate(v[:k])]
            assert c==[1,3*(-1)**b%5,2,0,3][:k]
            H=[1]
            for _ in range(w):H=mul(H,c,k)
            G.append(H)
        A=[[0]*k for _ in range(k)]
        E=[[[0,0] for _ in range(k)] for _ in range(k)]
        for j in range(k):
            for b in (0,1):
                z=mul(G[b],shift(b-3,j),k)
                for i,u in enumerate(z):
                    A[i][j]=(A[i][j]+u)%5
                    for idx,target in enumerate((0,2)):
                        val=sum(z[i-t]*L[b,t][target] for t in range(1,i+1))
                        if target==2:
                            val+=z[i]*3*b
                        E[i][j][idx]=(E[i][j][idx]+val)%5
        assert all(A[i][j]==0 for i in range(k) for j in range(k) if (i-j)%2)
        v=column(A,mul(G[0],shift(-1,w),k))
        v=[(-1)**w*x%5 for x in v]
        assert v==[[0,1,2,4],[3,4,2,2,2],[2,0,4,2],[4,2,1,3]][w-1]
        rows=[E[1][0],E[3][0]]
        if w==2:
            rows[-1]=[(x-3*A[2][0]*y)%5 for x,y in zip(E[2][1],E[0][1])]
        assert (rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0])%5!=0
        print("w",w,"A",A,"tail",v,"tests",rows)
    print("PASS")


if __name__=="__main__":main()

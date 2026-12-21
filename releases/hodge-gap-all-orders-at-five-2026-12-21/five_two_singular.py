"""Quinary singular block with two deletions. Standard-library exact arithmetic."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from transfer_check import digits, power, mul, iterate
from math import gcd,comb
from functools import lru_cache
from itertools import combinations,product
from collections import Counter


def fixed_rows():
    def cost(m):
        return sum(gcd(j,m)==1 for j in range(5,m,5))
    idx=[m for m in range(6,126) if m%5]
    one=[m for m in idx if cost(m)==1]
    two=[m for m in idx if cost(m)==2]
    assert one==[6,7,8,9,12,14,18,24]
    assert two==[11,13,16,22,42]
    return [(m,n) for m in one for n in one if m<=n]+[(m,) for m in two]


def residues(row):
    vals=[j*pow(m,-1,5)%5 for m in row for j in range(1,m) if gcd(j,m)==1]
    assert vals.count(0)==2
    return vals.count(3),vals.count(4)


def classes(row):
    k,t=residues(row)
    for a,b,u in product(range(5),repeat=3):
        x=(-k)%5+5*a
        v=(-t-u)%5+5*b
        v+=25*((2-k-t-x-u-v)%4)
        yield x,u,v


def lift(x,u,v):
    for a,b,c in product(range(5),repeat=3):
        yield x+25*a,u+5*b,(v-25*a+100*c-5*b)%500


@lru_cache(None)
def powers(N,m,i,n):
    return power(digits(5,N,m)[i],n,5**N)


def weights(row,y,N):
    W=[]
    for i in (0,1):
        g=(1,)+(0,)*(N-1)
        for m,n in [(m,1) for m in row]+list(zip((2,3,4),y)):
            if n:g=mul(g,powers(N,m,i,n),5**N)
        W.append(g)
    return W


def matrix(W,N):
    A,B=[[x//5**i for i,x in enumerate(w)] for w in W]
    assert B[0]%25==0
    lam=B[0]%125
    return {(i,j):((A[i-j] if i>=j else 0)+
                    sum(B[i-a]*comb(j,a) for a in range(min(i,j)+1))-
                    lam*(A[i]+B[i]))%5**(N-i)
            for i in range(1,N) for j in range(1,N)}


def det(A,M):
    if len(A)==1:return A[0][0]%M
    k=next((i for i,r in enumerate(A) if r[0]%5),None)
    if k is None:
        if M==5:return 0
        return 5*det([[r[0]//5]+r[1:] for r in A],M//5)
    x=A[k]
    c=x[0]
    u=pow(c,-1,M)
    return (-1)**k*c*det([[(v-r[0]*u*w)%M for v,w in zip(r[1:],x[1:])]
                        for i,r in enumerate(A) if i!=k],M)%M


@lru_cache(None)
def choices(j,l):
    h=j*(j+1)//2
    return [(ids,5**(sum(ids)-h)) for ids in combinations(range(1,j+l),j)
            if sum(ids)<h+l]


def char(D,j,l):
    return sum(p*det([[D[i,k] for k in ids] for i in ids],5**l//p)
               for ids,p in choices(j,l))%5**l


def base():
    counts=Counter()
    keep=[]
    for row in fixed_rows():
        K,T=residues(row)
        for x,u,v in classes(row):
            y=(x,u,v)
            counts['initial']+=1
            W=weights(row,y,7)
            if (W[0][1]+W[1][1])%125:continue
            counts['first']+=1
            D=matrix(W,7)
            if char(D,3,2) or char(D,4,2):continue
            counts['middle']+=1
            if char(D,5,2):continue
            counts['fifth']+=1
            assert (x+K)%25==(u+v+T)%25==0
            keep.append((row,y))
    print('base',counts)
    print('remaining',keep)
    assert counts==dict(initial=5125,first=1025,middle=41,fifth=7)
    return keep


def final(keep):
    counts=Counter()
    outcome=[]
    for row,y in keep:
        for a in lift(*y):
            counts['initial']+=1
            W=weights(row,a,8)
            D=matrix(W,8)
            if char(D,4,3):continue
            counts['fourth']+=1
            if char(D,5,3):continue
            counts['fifth']+=1
            g=iterate(5,8,W,2)[1]
            if any(x%5**5 for x in g):continue
            outcome.append((row,a))
    print('lifts',counts)
    print('surviving',outcome)
    assert counts==dict(initial=875,fourth=175,fifth=35)
    assert not outcome


if __name__=='__main__':
    final(base())

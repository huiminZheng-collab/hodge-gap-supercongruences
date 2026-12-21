"""Mod-five low-row obstruction for small deletion counts."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from math import comb
from functools import cache
from collections import Counter


def inv(c):
    return pow(c,-1,5)


def mul(f,g):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%5 for i in range(len(f)))


def power(f,n):
    t=(1,)+(0,)*(len(f)-1)
    while n:
        if n%2:
            t=mul(t,f)
        f=mul(f,f)
        n//=2
    return t


@cache
def block(r,b,i,e):
    return power(((1+b*inv(i))%5,inv(i))+(0,)*(r-1),e)


def rows(a,t,k,r):
    d=2*a+2*t+k
    # r<8, so precision through X^r needs only the first correction.
    corr=(1,0,0,0,(d*inv(2))%5)+(0,)*max(0,r-4)
    corr=corr[:r+1]
    ans=[[0]*(r+1) for _ in range(r+1)]
    for b in range(5):
        g=corr
        for i,e in enumerate((a+2*t+k,a+t+k,a+t,a),1):
            g=mul(g,block(r,b,i,e))
        for j in range(r+1):
            for i,z in enumerate(g):
                ans[i][j]=(ans[i][j]+z)%5
            g=tuple((b*x+y)%5 for x,y in zip(g,(0,)+g))
    return ans


def rank(M):
    K={}
    for u in M:
        for i,y in enumerate(u):
            c=u[i]
            if c:
                if i in K:
                    u=[(z-c*x)%5 for z,x in zip(u,K[i])]
                else:
                    K[i]=[x*inv(c)%5 for x in u]
                    break
    return len(K)


def minor(C,n):
    return rank([u[1:n+1] for u in C[1:n+1]])==n


def classify(a,t,k,r):
    C=rows(a,t,k,r)
    if any(C[i][0] for i in range(1,a)):
        return 'moment'
    for i in range(a,r):
        if minor(C,i) and any(C[j][0] for j in range(a,i+1)):
            return 'seed'
    if minor(C,r):
        if any(C[r][j] for j in range(a,r)):
            return 'W'
        return 'ordinary'
    return 'remaining'


def screen(a):
    r=a+2
    remaining=[]
    for t in range(1,23):
        for k in range(23):
            C=rows(a,t,k,r)
            if any(C[i][0] for i in range(1,a)):
                continue
            if any(minor(C,j) and any(C[i][0] for i in range(a,min(4,j)+1))
                   for j in range(a,r+1)):
                continue
            remaining.append((t,k))
    return remaining


if __name__=='__main__':
    primary=[(5,5),(10,0),(10,20),(15,15),(20,10)]
    secondary=[(4,8),(9,3),(14,18),(19,13)]
    for a in (2,3,4):
        out=screen(a)
        print('a',a,'residues',out)
        assert out==sorted(primary+(secondary if a==3 else []))
    assert all(minor(rows(3,t,k,6),6) for t,k in secondary)

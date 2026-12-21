"""A single O_6 with three arbitrary low multiplicities. Standard library."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import gcd, comb

if not __debug__:
    raise RuntimeError("Enable assertions")


def convolution(a,b,p):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(len(a)))


@cache
def weight(p,n,m,b,e):
    one=(1,)+(0,)*(n-1)
    if e==0:
        return one
    if e==1:
        a=one
        for u in range(1,m):
            if gcd(m,u)!=1:continue
            for i in range(1,(u*pow(m,-1,p)-1)%p+1):
                v=pow(i,-1,p)
                a=tuple(((i+b)*s+t)*v%p for s,t in zip(a,(0,)+a))
        return a
    h=weight(p,n,m,b,e//2)
    v=convolution(h,h,p)
    return convolution(v,weight(p,n,m,b,1),p) if e%2 else v


@cache
def factor(p,n,b,m,e):
    return convolution(weight(p,n,6,b,1),weight(p,n,m,b,e),p)


def matrix(p,n,x,y,z):
    d=x+2*(y+z)+2
    assert 2<=n<=(d-1)//2
    power=p
    while power<n:power*=p
    e=(-d*pow(2,-1,power))%power
    H=[[0]*n for _ in range(n)]
    for b in range(p):
        # A missing shift costs at least its exponent, with full precision at n.
        if any(t>=n and not weight(p,n,m,b,1)[0] for m,t in ((2,x),(3,y),(4,z))):
            continue
        v=factor(p,n,b,2,x)
        if y:v=convolution(v,weight(p,n,3,b,y),p)
        if z:v=convolution(v,weight(p,n,4,b,z),p)
        for j in range(n):
            for row,t in zip(H,v):row[j]+=t
            v=tuple((b*s+t)%p for s,t in zip(v,(0,)+v))
    for i in reversed(range(n)):
        for t in range(1,i//(p-1)+1):
            u=comb(e,t)*(-1)**t
            H[i]=[a+u*b for a,b in zip(H[i],H[i-t*(p-1)])]
        H[i]=[t%p for t in H[i]]
    return H


def invertible(H,k,p):
    A=[r[:k] for r in H[:k]]
    for j in range(k):
        pivot=next((l for l in range(j,k) if A[l][j]),None)
        if pivot is None:return False
        A[j],A[pivot]=A[pivot],A[j]
        s=pow(A[j][j],-1,p)
        for l in range(j+1,k):
            u=A[l][j]*s%p
            if u:A[l]=[(a-u*b)%p for a,b in zip(A[l],A[j])]
    return True


def exclude(p,x,y,z,n):
    n=min(n,(x+2*y+2*z+1)//2)
    H=matrix(p,n,x,y,z)
    start=n+1
    if H[1][0] or (not H[0][0] and H[0][1]):start=2
    else:
        ratio=None
        for i,row in enumerate(H):
            if row[0]:
                a=row[1]*pow(row[0],-1,p)%p
                if ratio is not None and ratio!=a:
                    start=max(i+1,2)
                    break
                ratio=a
    for k in range(start,n+1):
        if invertible(H,k,p):return k
    return 0


def large():
    pairs=[(x,s) for x in range(5) for s in range(20)
           if not exclude(5,x,20+s-x,0,5)]
    print("q5 x,N for w>=10",pairs,flush=True)
    assert pairs==[(0,10),(3,10)]
    for a,b in [(0,10),(10,120)]:
        hist=Counter()
        for x5,s in pairs:
            for x in range(x5,110,5):
                for z in range(a,b):
                    for y in range((s-x-z)%10,110,10):
                        k=exclude(11,x,y+110*(z<10),z,10)
                        assert k,(x,y,z)
                        hist[k]+=1
        print("q11 z in",a,b,"trials",sum(hist.values()),"witnesses",sorted(hist.items()),flush=True)
        assert sum(hist.values())==2*22*11*(b-a)


def sample(x):
    def f(j):
        c=Q(comb(2*j,j),4**j)**x
        for i in range(j):c*=Q((6*i+1)*(6*i+5),36*(i+1)**2)
        return c
    vals=[f(j) for j in range(10)]
    diff=sum(vals[5:])/vals[1]-sum(vals[:5])
    return diff.numerator*pow(diff.denominator,-1,125)%125


def small():
    rem=[]
    cnt=Counter()
    for x in range(230):
        for w in range(10):
            if x+2*w<3:continue
            for y in range(w+1):
                z=w-y
                if exclude(5,x,y,z,5):cnt[5]+=1
                elif exclude(11,x,y,z,10):cnt[11]+=1
                else:rem.append((x,y,z))
    print("w<10",sum(cnt.values())+len(rem),sorted(cnt.items()),"remaining",rem,flush=True)
    assert rem==[(1,0,1),(222,0,0)]
    assert exclude(7,1,0,1,2)==2
    print("q7 witness for (1,0,1)",matrix(7,2,1,0,1))
    final=[]
    for x in range(102,202,20):
        k=exclude(5,x,0,0,10)
        H=matrix(5,10,x,0,0)
        print("x mod 100",x%100,"witness",k,"H10,H20",H[1][0],H[2][0],"diff",sample(x))
        if not k:
            assert invertible(H,2,5) and H[1][0]==H[2][0]==0
            final.append((x%100,sample(x)))
    assert final==[(22,25)]


if __name__=="__main__":
    small()
    large()
    print("PASS")

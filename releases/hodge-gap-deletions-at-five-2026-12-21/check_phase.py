"""Low unit squares via individual translates and Gaussian elimination."""
if not __debug__:raise RuntimeError('enable assertions')
from collections import Counter

from math import gcd
def pmul(a,b,n,p):
    t=[0]*n
    for i,x in enumerate(a[:n]):
        for j,y in enumerate(b[:n-i]):
            t[i+j]=(t[i+j]+x*y)%p
    return t
from functools import lru_cache
@lru_cache(None)
def power(p,n,b,m,k):
    if k==0:return [1]+[0]*(n-1)
    f=power(p,n,b,m,k-1)
    for u in range(1,m):
        if gcd(u,m)==1:
            for j in range(1,u*pow(m,-1,p)%p):f=pmul(f,[1+b*pow(j,-1,p),pow(j,-1,p)],n,p)
    return f
def digit(x,y,z,p,n):
    Z=[[0]*n for _ in range(n)]
    for b in range(p):
        f=power(p,n,b,2,x)
        f=pmul(f,power(p,n,b,3,y),n,p)
        f=pmul(f,power(p,n,b,4,z),n,p)
        for i in range(n):
            for k,a in enumerate(f):Z[k][i]=(Z[k][i]+a)%p
            f=pmul(f,[b,1],n,p)
    return Z
def det(z,p):
    Z=[x[:] for x in z]
    a=1
    for i in range(len(Z)):
        t=next((j for j in range(i,len(Z)) if Z[j][i]),None)
        if t is None:return 0
        if t!=i:Z[t],Z[i]=Z[i],Z[t];a=-a
        a=a*Z[i][i]%p
        for j in range(i+1,len(Z)):
            b=Z[j][i]*pow(Z[i][i],-1,p)
            Z[j]=[(x-b*y)%p for x,y in zip(Z[j],Z[i])]
    return a
def survives(x,y,z,p,n):
    H=digit(x,y,z,p,n)
    for k in range(n,1,-1):
        if det([r[:k] for r in H[:k]],p):
            if H[1][0] or (not H[0][0] and H[0][1]):return False
            return len({a[1]*pow(a[0],-1,p)%p for a in H[:k] if a[0]})<=1
    return True

def main():
    tally=Counter()
    for x in range(24):
        for w in range(1,24):
            if (x+w)%4!=2 or (x%5==0 and w%5==0):continue
            H=digit(x,0,w,5,4)
            assert (H[0][0],H[0][1])==(0,4)
            k=next((k for k in range(2,min(4,(x+2*w-1)//2)+1) if det([r[:k] for r in H[:k]],5)),0)
            assert (k==0)==((x,w) in ((0,2),(1,1))),(x,w)
            tally[k]+=1
    print('five, first unit square',sorted(tally.items()))
    hs=set()
    r=5
    while r not in hs:
        hs.add(r)
        r=5*r%110
    print('powers of five modulo 110',sorted(hs))
    for X,W in [(0,2),(1,1)]:
        count=0
        for h in hs:
            x=0 if not X else 6+(h-6)%110
            for y in range(116):
                for z in range(116):
                    if (y+z-h*W)%110:continue
                    if y<6 and z<6:continue
                    assert not survives(x,y,z,11,6),(h,x,y,z)
                    count+=1
        for y in range(5*W+1):
            assert not survives(5*X,y,5*W-y,11,6)
        print('first power tested',5*W+1)
        print('eleven',X,W,'tested',count,'remaining 0')
    print('PASS')
if __name__=='__main__':main()

"""Test RRV r=1 using irreducibility on inverse pairs, in d=4 through a selected bound."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")

import sys
from math import gcd,comb
from trace import trace
from direct13 import modmul,pgcd

def prime(n):
    return n>=2 and all(n%i for i in range(2,int(n**.5)+1))

def irreducible(f,p):
    n=len(f)-1
    f=[x%p for x in f]
    x=[0,1]+[0]*(n-2)
    y=x
    for _ in range(n//2):
        z=[1]+[0]*(n-1)
        a=p
        while a:
            if a%2:z=modmul(z,y,f,p)
            a//=2
            if a:y=modmul(y,y,f,p)
        y=z
        if pgcd(f,[(u-v)%p for u,v in zip(y,x)],p):return False
    return True

def cases(d):
    sizes=[(m,sum(gcd(j,m)==1 for j in range(1,m))) for m in range(2,2*d*d+1)]
    def rec(k,low):
        if k==0:
            yield ()
            return
        for m,l in sizes:
            if l<=k and m>=low:
                for more in rec(k-l,m): yield (m,)+more
    yield from rec(d,2)

def newton(T):
    a=[1]
    for j in range(1,len(T)+1):
        c=-sum(t*a[j-i] for i,t in enumerate(T[:j],1))
        assert c%j==0
        a.append(c//j)
    return a

def polynomial(d,A,t,b):
    w=d-1; W=b**w
    rank=(d if t==-1 else d-2+d%2)
    h=rank//2
    remove=(d%2==0 and t==1) or rank%2
    # remove one weight d-2 line (d even, t=1) or forced central root (odd rank)
    T=[trace(b,i,A,t) for i in range(1,h+1+int(remove))]
    if remove:
        ok=[]
        for eig in (b**(w//2),-b**(w//2)):
            a=newton([v-eig**i for i,v in enumerate(T,1)])
            if a[h+1]==W*a[h-1]:ok.append((a[:h+1],eig))
        if len(ok)!=1:return None
        a,eig=ok[0]
    else:
        a=newton(T);eig=0
        if d%2==1 and a[h]==0:return None # determinant sign not certified
    # Pair polynomial R(T) = T^h Q(T^-1 + W T)
    Q=[]
    for j in range(h+1):
        Q.append(a[j]-sum(Q[i]*comb(h-i,(j-i)//2)*W**((j-i)//2) for i in range(j-2,-1,-2)))
    R=a+[W**k*a[h-k] for k in range(1,h+1)]
    if rank%2:R=[v-eig*u for u,v in zip([0]+R,R+[0])]
    return T,eig,R,Q[::-1]

def check(d,A,t):
    for b in (3,5,7,11,13,17,19,23):
        if any(a%b==0 for a in A):continue
        if b**(d//2+(d%2==1 and t==-1))>150000:continue
        y=polynomial(d,A,t,b)
        if not y:continue
        T,eig,R,Q=y
        for l in range(3,300):
            if l!=b and prime(l) and irreducible(Q,l):
                return (b,l,T,eig,R,Q)
    return None

if __name__=='__main__':
    low,high=map(int,sys.argv[1:3])
    for d in range(low,high+1):
        for A in cases(d):
            for t in (-1,1):
                if d==4 and t==1:continue
                if A==(2,)*d and t==(-1)**d:continue
                z=check(d,A,t)
                print((d,A,t,z),flush=True)

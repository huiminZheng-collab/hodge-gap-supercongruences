"""Residue test at 7. Jets in F7[X]/X^7."""
if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from itertools import product
from math import comb
from functools import cache
from collections import Counter
from middle import lists, catalog, polynomial, gcd
one=(1,0,0,0,0,0,0)

def mul(f,g):
    return tuple(sum(f[i]*g[j-i] for i in range(j+1))%7 for j in range(7))
def lin(x):
    return (x,1,0,0,0,0,0)
def inv(x):
    return tuple((-1)**i*pow(x,-i-1,7)%7 for i in range(7))
def power(x,n):
    w=one
    while n:
        if n%2:w=mul(w,x)
        x=mul(x,x)
        n//=2
    return w
@cache
def orbit(x,b,n):
    f=one
    for y in ([x,8-x] if x!=4 else [x]):
        if b==0:
            for h in range(1,y):f=mul(f,mul(lin(h),(pow(h,-1,7),0,0,0,0,0,0)))
            f=mul(f,one[:6]+(4,))
        else:
            for i in range(b):
                f=mul(mul(f,lin(y+i)),inv(i+1))
    return power(f,n)

def det(A,n):
    z=1
    B=[r[:n] for r in A[:n]]
    for j in range(n):
        k=next((i for i in range(j,n) if B[i][j]),None)
        if k==None:return 0
        if k!=j:
            B[j],B[k]=B[k],B[j]
            z=-z
        z=z*B[j][j]%7
        h=pow(B[j][j],-1,7)
        for i in range(j+1,n):B[i]=[(s-B[i][j]*h*t)%7 for s,t in zip(B[i],B[j])]
    return z

def check(a,t,u,k):
    def w(b):return mul(orbit(2,b,t),mul(orbit(3,b,u),orbit(4,b,k)))
    f=w(0)
    if any(f[1:a]):return
    C=[[int(i==j) for j in range(7)] for i in range(7)]
    seed=[0]*7
    for b in range(1,7):
        h=w(b)
        if not any(h):continue
        seed=[(x+y)%7 for x,y in zip(seed,mul(mul(f,h),power(inv(b),a)))]
        for i in range(7):
            for j,r in enumerate(h):C[j][i]=(C[j][i]+r)%7
            h=mul(h,lin(b))
    q=[(seed[j]+f[a+j])%7 if a+j<=6 else (seed[j] if a+j==8 and a>=4 else None) for j in range(7)]
    d=[det(C,i) for i in range(1,8)]
    for j,y in enumerate(d[:6]):
        if not y:continue
        if any(q[:min(j+1,3)]):return
        # at j>=3 recover all r from a+3 through a+j, then r>=a+j+1 forces all seed entries
        if j>=3 and any(q[:j+1]):return
    return q,d

def run(a):
    c=Counter()
    cases=[]
    for t,u,k in product(range(0,49),repeat=3):
        if not t and u<a:continue
        if (2*t+3*u+3*k)%7:continue
        if t and t%7==u%7==k%7==0:continue
        z=check(a,t,u,k)
        if z:
            key=(min(t,7),min(u,7) if t<7 else -1)
            c[key]+=1
            cases.append(((t,u,k),z))
    print('a',a,len(cases),c.most_common(15))
    if cases:print(*cases[:4],sep='\n')
    return cases

if __name__=='__main__':
    for a in (3,4,5):run(a)

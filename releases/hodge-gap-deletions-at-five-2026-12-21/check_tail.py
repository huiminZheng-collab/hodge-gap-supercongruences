"""Exact direct samples of the full transfer and compressed matrix."""
from math import comb,gcd,factorial
from fractions import Fraction as Q
from functools import lru_cache
from check_yzero import A,mod,digit

if not __debug__:raise RuntimeError("enable assertions")


def mm(A,B,M):
    return [[sum(x*y for x,y in zip(a,b))%M for b in zip(*B)] for a in A]


def add(A,B,M,sign=1):
    return [[(x+sign*y)%M for x,y in zip(a,b)] for a,b in zip(A,B)]


def inverse(B,M):
    n=len(B)
    a=[r+[int(i==j) for j in range(n)] for i,r in enumerate(B)]
    for j in range(n):
        i=next(t for t in range(j,n) if a[t][j]%5)
        a[i],a[j]=a[j],a[i]
        u=pow(a[j][j],-1,M)
        a[j]=[x*u%M for x in a[j]]
        for i in range(n):
            if i!=j:a[i]=[(x-a[i][j]*z)%M for x,z in zip(a[i],a[j])]
    return [r[n:] for r in a]


@lru_cache(None)
def model_digits(b,n,k):
    M=5**(2*k)
    return mod(digit(2,b,n),M),mod(digit(4,b,n),M)


def direct(x,w,k):
    M=5**(2*k)
    samples=[]
    assert x>=k and (x+2*w-1)//2>=k
    for n in range(2*k):
        sums=[0]*k
        for b in [0,1,2]:
            a,d=model_digits(b,n,k)
            weight=pow(a,x,M)*pow(d,w,M)%M
            for j in range(k):
                sums[j]=(sums[j]+weight)%M
                weight=weight*(5*n+b)%M
        samples.append(sums)
    P=5**k
    B=[[0]*k for _ in range(k)]
    falling=[1]
    for i in range(2*k):
        block=[mod(Q(x,factorial(i)),P) for x in samples[0]]
        for l,q in enumerate(falling[:k]):
            B[l]=[(x+y*q)%P for x,y in zip(B[l],block)]
        samples=[[(x-y)%M for x,y in zip(r,s)] for r,s in zip(samples[1:],samples)]
        falling=[y-i*x for x,y in zip(falling+[0],[0]+falling)]
    return B


def compress(B,m):
    k=len(B)
    M=5**k
    def divide(A):
        assert all(x%5**i==0 for i,r in enumerate(A) for x in r)
        return [[x//5**i for x in r] for i,r in enumerate(A)]
    B11=[r[:m] for r in B[:m]]
    B12=[r[m:] for r in B[:m]]
    B21=[r[:m] for r in B[m:]]
    B22=[r[m:] for r in B[m:]]
    U=M//5**(m-1)
    J=inverse(divide(B11),U)
    H=[[0]*(k-m) for _ in range(m)]
    for _ in range(k+1):
        D=add(B22,mm(B21,H,M),M,-1)
        new=mm(J,divide(add(B12,mm(H,D,M),M)),U)
        if H==new:break
        H=new
    else:raise ArithmeticError("contraction did not stabilize")
    S=add(B11,mm(H,B21,M),M)
    P=[[comb(j,i)*pow(8,i-j,M)%M if j>=i else 0 for j in range(m)] for i in range(m)]
    return mm(inverse(P,M),mm(S,P,M),M)


def run(w):
    t=0
    while w%5**(t+1)==0:t+=1
    m=5 if w%5==2 else 4
    k=w+t+1
    e=w+t-1 if t else w-m+2
    x=4*5**e-w
    B=direct(x,w,k)
    unit=pow(4,w,5)
    def check(i,j,m,d):
        z=compress(B,m)[i][j]
        assert z==d%5*5**(k-1),(w,i,j,z,d%5*5**(k-1))
        return z//5**(k-1)
    if t:
        c=unit*(w//5**t)
        digits=[check(1,0,2,c+16),check(2,1,3,4*c),check(3,0,4,3*c)]
    else:
        d={1:4,2:2,3:2,4:3}[w%5]
        # Use the opposite-parity column where the symmetric model vanishes.
        digits=[check(m-1,m-4,m,d*unit*(4 if m==5 else 1))]
    print("w",w,"exponent",e,"test digits",digits)


if __name__=="__main__":
    for w in [5,6,7,8,9,10,15,25]:run(w)
    print("PASS")
